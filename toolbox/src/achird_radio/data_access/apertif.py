"""Apertif data releases through the ASTRON VO: imaging DR1 and DR2, time-domain DR1 and DR2.

Table and column names were read from the live service in December 2026. Facts that matter for the analysis:

* The continuum images are **not** corrected for the primary beam. Download the beam image for the same compound beam and use
  :func:`achird_radio.imaging.primary_beam.correct_with_beam_image`. ASTRON advises against the old WSRT beam model.
* Each compound beam has four HI cubes of 1218 channels (2 GB each) that overlap a little in frequency; :func:`hi_cube` finds the right one.
  ``cube_qual`` is G (good), O (okay) or B (bad).
* The rows of a table are not all of good quality: check ``valid``. In December 2026, imaging DR2 held one observation, with 5 of 36 images marked valid.
* The time-domain releases hold 1-bit Stokes I PSRFITS files with 384 channels of 0.8 MHz and 2.048 ms sampling, one per compound beam (CB) and tied-array beam
  (TAB). Pointings with an FRB can be downloaded directly; the others are on tape and are staged by the ASTRON help desk.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Row, Table

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError
from achird_radio.data_access import astron_vo, vo
from achird_radio.data_access.retrieve import BulkResult, fetch_all
from achird_radio.data_access.tap import TapClient, adql_string, cone, select

KINDS = {  # name of the table, and of its columns for the position and the compound beam
    "continuum": ("continuum_images", "centeralpha", "centerdelta", "beam_number"),
    "polarisation": ("pol_cubes", "centeralpha", "centerdelta", "beam_number"),
    "hi_cubes": ("spectral_cubes", "centeralpha", "centerdelta", "beam_number"),
    "hi_beam_cubes": ("beam_cubes", "centeralpha", "centerdelta", "beam_number"),
    "calibrated_visibilities": ("calibrated_visibilities", "ra", "dec", "beam"),
    "raw_visibilities": ("raw_visibilities", "ra", "dec", "beam"),
    "flux_calibrators": ("flux_cal_visibilities", "ra", "dec", "beam"),
    "polarisation_calibrators": ("pol_cal_visibilities", "ra", "dec", "beam"),
}
RELEASES = {"dr1": "apertif_dr1", "dr2": "apertif_dr2"}
TIME_DOMAIN = {"dr1": "arts_dr1", "dr2": "arts_dr2"}
CENTRAL_FREQ_HZ = 1361.25e6
N_BEAMS = 40
N_TIED_ARRAY_BEAMS = 12


def _schema(release: str, known: dict[str, str]) -> str:
    if release not in known:
        raise InvalidDataError(f"Unknown release {release!r}; available: {sorted(known)}.")
    return known[release]


def _beam(beam: int) -> int:
    if not 0 <= int(beam) < N_BEAMS:
        raise InvalidDataError(f"Apertif has compound beams 0 to {N_BEAMS - 1}.")
    return int(beam)


def products(kind: str, *, target: Any = None, radius_deg: float = 0.5, obsid: str | None = None, beam: int | None = None, release: str = "dr1",
             valid_only: bool = False, tap: TapClient | None = None, top: int | None = None, **kw: Any) -> Table:
    """Products by position (centre of the compound beam), observation or compound beam. ``accref`` is the download address; visibilities are staged on request instead."""
    schema = _schema(release, RELEASES)
    if kind not in KINDS:
        raise InvalidDataError(f"Unknown product {kind!r}; available: {sorted(KINDS)}.")
    table, ra, dec, beam_col = KINDS[kind]
    where = []
    if obsid is not None:
        where.append(f"obsid = {adql_string(str(obsid))}")
    if beam is not None:
        where.append(f"{beam_col} = {_beam(beam)}")
    if target is not None:
        p = vo.resolve_target(target)
        where.append(cone(p.ra.deg, p.dec.deg, radius_deg, ra, dec))
    if not where:
        raise InvalidDataError("Give a target, an obsid or a beam; the whole table is large.")
    t = (tap or astron_vo.client()).query(select(f"{schema}.{table}", None, where, top), **kw)
    if valid_only:
        if "valid" not in t.colnames:
            raise InvalidDataError(f"The table of {kind} has no column 'valid'.")
        t = t[np.array([str(v).lower() in ("true", "1") for v in t["valid"]], bool)]
    return t


def hi_cube(target: Any, velocity_km_s: float, *, radius_deg: float = 0.5, release: str = "dr1", tap: TapClient | None = None, **kw: Any) -> Row:
    """The HI cube to use for an object at ``velocity_km_s`` (optical convention, cz).

    Takes the pointing whose beam centre is nearest, and from its cubes the one in which the line is farthest from the edges of the band. When a pointing was
    observed several times, a better quality flag comes first.
    """
    pos = vo.resolve_target(target)
    t = products("hi_cubes", target=pos, radius_deg=radius_deg, release=release, tap=tap, **kw)
    if len(t) == 0:
        raise InvalidDataError(f"Apertif {release.upper()} has no HI cube with a beam centre within {radius_deg:g}° of this position.")
    nu = U.HI_REST_HZ / (1 + velocity_km_s * 1e3 / U.C) / 1e6
    margin = np.minimum(nu - np.asarray(t["freqmin"], float), np.asarray(t["freqmax"], float) - nu)
    if not np.any(margin > 0):
        raise InvalidDataError(f"No cube covers {nu:.2f} MHz ({velocity_km_s:g} km/s). The band is {np.min(t['freqmin']):g} to {np.max(t['freqmax']):g} MHz.")
    t, margin = t[margin > 0], margin[margin > 0]
    sep = SkyCoord(np.asarray(t["centeralpha"], float), np.asarray(t["centerdelta"], float), unit="deg").separation(pos).arcmin
    quality = np.array([{"G": 0, "O": 1}.get(str(q), 2) for q in t["cube_qual"]])
    near = np.flatnonzero(sep < sep.min() + 1.0)
    return t[int(near[np.lexsort((-margin[near], quality[near]))[0]])]


def calibrators_for(obsid: str, beam: int, release: str = "dr1", tap: TapClient | None = None) -> Table:
    """Flux-calibrator visibilities used for one beam of an observation."""
    s = _schema(release, RELEASES)
    q = (f"SELECT cal.* FROM {s}.continuum_images AS img JOIN {s}.flux_cal_visibilities AS cal "
         f"ON img.obsid = cal.used_for AND img.beam_number = cal.beam WHERE img.obsid = {adql_string(str(obsid))} AND img.beam_number = {_beam(beam)}")
    return (tap or astron_vo.client()).query(q)


def frb_files(frb: str | None = None, *, release: str = "dr1", beam: int | None = None, tied_array_beam: int | None = None, tap: TapClient | None = None,
              maxrec: int = 50000, **kw: Any) -> Table:
    """Filterbank files of the pointings in which Apertif detected an FRB, for example ``frb_files("20190709A")``.

    One pointing has 40 compound beams with 12 tied-array beams each. The table does not say which beam holds the burst; the release papers do.
    ``filesize`` is in kB. ``frb`` in the result is the plain name.
    """
    where = []
    if frb is not None:
        name = str(frb).upper().removeprefix("FRB").strip()
        where.append(f"frb LIKE {adql_string('%/' + name)}")
    if beam is not None:
        where.append(f"compound_beam = {_beam(beam)}")
    if tied_array_beam is not None:
        if not 0 <= int(tied_array_beam) < N_TIED_ARRAY_BEAMS:
            raise InvalidDataError(f"Apertif has tied-array beams 0 to {N_TIED_ARRAY_BEAMS - 1}.")
        where.append(f"tied_array_beam = {int(tied_array_beam)}")
    t = (tap or astron_vo.client()).query(select(f"{_schema(release, TIME_DOMAIN)}.frb_det", None, where, None), maxrec=maxrec, **kw)
    if "frb" in t.colnames:
        t["frb"] = [str(x).rsplit("/", 1)[-1] for x in t["frb"]]
    return t


def download(table: Table, dest: str | Path, **kw: Any) -> BulkResult:
    """Download the files of a table made by :func:`products` or :func:`frb_files`. Visibilities have no download address: they are on tape, and the ASTRON help desk stages them."""
    urls = [str(x) for x in table["accref"]] if "accref" in table.colnames else []
    direct = [u for u in urls if u.startswith("https://")]
    if not direct or len(direct) < len(urls):
        raise InvalidDataError(f"{len(table) - len(direct)} of {len(table)} rows have no download address. Visibilities are on tape: ask the ASTRON help desk to stage them.")
    return fetch_all(direct, dest, archive="apertif", **kw)
