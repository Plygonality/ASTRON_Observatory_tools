"""Apertif data releases: imaging DR1 and time-domain DR1/DR2, through the ASTRON VO.

Facts from ASTRON's documentation that matter for the analysis:

* The continuum images are **not** corrected for the primary beam. Download the beam image for the same compound beam and use
  :func:`apdt.imaging.primary_beam.correct_with_beam_image`. ASTRON advises against the old WSRT beam model.
* The usable band is 1292.5-1430 MHz, centred at 1361.25 MHz. The papers quote 1355 MHz.
* The time-domain releases hold 1-bit Stokes I PSRFITS files with 384 channels of 0.8 MHz and 2.048 ms sampling. Pointings
  with an FRB can be downloaded directly; the others are on tape and are staged by the ASTRON help desk.
"""

from __future__ import annotations

from typing import Any

from astropy.table import Table

from apdt.core.errors import InvalidDataError
from apdt.data_access import astron_vo, vo
from apdt.data_access.tap import TapClient, adql_string, cone, select

TABLES = {  # documented names in vo.astron.nl
    "continuum": "apertif_dr1.continuum_images",
    "polarisation": "apertif_dr1.pol_cubes",
    "hi_cubes": "apertif_dr1.spectral_cubes",
    "hi_beam_cubes": "apertif_dr1.beam_cubes",
    "flux_calibrators": "apertif_dr1.flux_cal_visibilities",
}
TIME_DOMAIN_PAGES = {
    "dr1": "https://science.astron.nl/telescopes/wsrt-apertif/apertif-data-access/data-releases/apertif-time-domain-dr1/",
    "dr2": "https://science.astron.nl/sdc/astron-data-explorer/data-releases/apertif-time-domain-dr2/",
}
CENTRAL_FREQ_HZ = 1361.25e6
N_BEAMS = 40


def products(kind: str, *, target: Any = None, radius_deg: float = 0.5, obsid: str | None = None, beam: int | None = None, tap: TapClient | None = None,
             top: int | None = None, **kw: Any) -> Table:
    """Processed products by position, observation or compound beam. ``accref`` is the download address."""
    if kind not in TABLES:
        raise InvalidDataError(f"Unknown product {kind!r}; available: {sorted(TABLES)}.")
    if beam is not None and not 0 <= int(beam) < N_BEAMS:
        raise InvalidDataError(f"Apertif has compound beams 0 to {N_BEAMS - 1}.")
    tap = tap or astron_vo.client()
    where = []
    if obsid is not None:
        where.append(f"obsid = {adql_string(obsid)}")
    if beam is not None:
        where.append(f"beam_number = {int(beam)}")
    if target is not None:
        p = vo.resolve_target(target)
        cols = {str(c).lower() for c in tap.columns(TABLES[kind])["column_name"]}
        r, d = ("centeralpha", "centerdelta") if "centeralpha" in cols else ("ra", "dec")
        where.append(cone(p.ra.deg, p.dec.deg, radius_deg, r, d))
    if not where:
        raise InvalidDataError("Give a target, an obsid or a beam; the whole table is large.")
    return tap.query(select(TABLES[kind], None, where, top), **kw)


def calibrators_for(obsid: str, beam: int, tap: TapClient | None = None) -> Table:
    """Flux-calibrator visibilities used for one beam of an observation."""
    q = ("SELECT cal.* FROM apertif_dr1.continuum_images AS img JOIN apertif_dr1.flux_cal_visibilities AS cal "
         f"ON img.obsid = cal.used_for AND img.beam_number = cal.beam WHERE img.obsid = {adql_string(obsid)} AND img.beam_number = {int(beam)}")
    return (tap or astron_vo.client()).query(q)


def time_domain_tables(tap: TapClient | None = None) -> Table:
    """Time-domain tables. Their names are not in ASTRON's indexed pages, so the service is asked."""
    return astron_vo.find_tables("time", tap)

