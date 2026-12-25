"""Collections in the ASTRON VO (https://vo.astron.nl), a GAVO DaCHS data centre.

Table names that ASTRON documents are listed in :data:`COLLECTIONS`. For the others, :func:`find_tables` asks the service itself,
so a renamed table gives a clear error with the names that do exist. Column names are looked up as well: catalogues are returned
in the toolbox's standard schema, with units taken from the service.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
from astropy import units as u
from astropy.table import Table

from achird_radio.core.contracts import SOURCE_SCHEMA
from achird_radio.core.errors import ArchiveError, InvalidDataError
from achird_radio.data_access import vo
from achird_radio.data_access.tap import TapClient, adql_name

BASE = "https://vo.astron.nl"


@dataclass(frozen=True)
class Collection:
    key: str
    title: str
    freq_mhz: float
    beam_arcsec: float
    sources: str | None = None  # TAP table of the source catalogue
    gaussians: str | None = None
    images: str | None = None
    note: str = ""
    ra_col: str = "ra"
    dec_col: str = "dec"
    standard: bool = True  # whether the catalogue fits the standard source schema
    wrong_units: dict[str, tuple[str, str]] = field(default_factory=dict)


# Units that the service states wrongly: column -> (stated, real). Seen in December 2026. In the Apertif catalogues, position errors and sizes "in degrees" have
# medians of 1.6 and 5 to 9, for a beam of 12 arcsec: they are arcsec. In two mosaics the noise "in mJy/beam" would put every source at a signal-to-noise ratio of 0.01, and is a
# factor 1000 above the errors of the peaks: it is µJy/beam. A correction applies only while the service states the wrong unit.
_ARCSEC = {c: ("deg", "arcsec") for c in ("e_ra", "e_dec", "dc_maj", "e_dc_maj", "dc_min", "e_dc_min")}
_ARCSEC_UJY = {**_ARCSEC, "isl_rms": ("mJy / beam", "uJy / beam")}

COLLECTIONS: dict[str, Collection] = {c.key: c for c in (
    Collection("lotss_dr3", "LoTSS DR3", 144.0, 6.0, "lotss_dr3.main_sources", "lotss_dr3.main_gausses", "lotss_dr3.mosaics", note="Covers 88 % of the northern sky; 13.7 million sources"),
    Collection("lotss_dr2", "LoTSS DR2", 144.0, 6.0, "lotss_dr2.main_sources", "lotss_dr2.main_gausses", "lotss_dr2.mosaics"),
    Collection("lotss_dr1", "LoTSS DR1 raw radio catalogue (HETDEX field)", 144.0, 6.0, "hetdex.main", images="hetdex.hetdex_images"),
    Collection("lotss_dr1_xmatch", "LoTSS DR1 with optical identifications", 144.0, 6.0, "hetdex.main_merged", images="hetdex.hetdex_images"),
    Collection("lolss", "LoLSS preliminary release (HETDEX field)", 54.0, 47.0, "lolss.source_catalog", images="lolss.mosaic"),
    Collection("tgssadr", "TGSS ADR", 147.5, 25.0, "tgssadr.main", images="tgssadr.img_main"),
    Collection("msss", "MSSS images", 135.0, 120.0, images="msss.img_main", note="LBA and HBA images; the beam differs per image"),
    Collection("msss_mvf", "MSSS Verification Field", 135.0, 108.0, "mvf.main", images="mvf.msssvf_img_main", standard=False,
               note="100 square degrees at 15h +69°. One row has fluxes in 16 bands, so there is no standard form: use standard=False"),
    Collection("lbcs", "LBCS long-baseline calibrators", 144.0, 1.0, "lbcs.main", ra_col="raj2000", dec_col="decj2000", standard=False, note="Quality per baseline, no fluxes: use standard=False"),
    Collection("apertif_dr1", "Apertif imaging DR1", 1355.0, 12.0, "apertif_dr1.source_catalog", images="apertif_dr1.continuum_images", wrong_units=_ARCSEC,
               note="Continuum images are not corrected for the primary beam; see achird_radio.data_access.apertif"),
    Collection("apertif_dr2", "Apertif imaging DR2", 1355.0, 12.0, images="apertif_dr2.continuum_images", note="In December 2026 it held one observation"),
    Collection("apertif_bootes", "Apertif mosaic of the Boötes field", 1400.0, 23.0, "apertif_dr_bootes.source_catalog", images="apertif_dr_bootes.images", wrong_units=_ARCSEC, note="Beam 23 by 11 arcsec"),
    Collection("apertif_elais", "Apertif mosaic of the ELAIS-N1 field", 1400.0, 18.0, "apertif_elais.source_catalog", images="apertif_elais.images", wrong_units=_ARCSEC_UJY, note="Beam 18 by 11 arcsec"),
    Collection("apertif_lockman", "Apertif mosaic of the Lockman Hole", 1400.0, 15.0, "apertif_lockman.source_catalog", images="apertif_lockman.images", wrong_units=_ARCSEC_UJY, note="Beam 15 by 13 arcsec"),
    Collection("sauron", "SAURON WSRT HI survey, integrated HI", 1420.4, 30.0, images="sauron.mom0", note="Historical WSRT data; the table sauron.main has the velocity fields"),
)}

# Column names in the PyBDSF-based catalogues, by standard name. The first one present is used.
_ALIASES = {
    "source_id": ("source_name", "source_id", "name", "id", "source"), "ra": ("ra", "raj2000", "ra_j2000"), "dec": ("dec", "dej2000", "de", "decj2000", "dec_j2000"),
    "e_ra": ("e_ra", "e_ra_tot", "era"), "e_dec": ("e_dec", "e_de", "e_dec_tot", "edec"), "peak_flux": ("peak_flux", "speak", "spk", "sp", "peak"),
    "e_peak_flux": ("e_peak_flux", "e_speak", "e_spk", "e_peak"), "total_flux": ("total_flux", "tot_flux", "sint", "st", "stotal", "int_flux"),
    "e_total_flux": ("e_total_flux", "e_tot_flux", "e_sint", "e_stotal", "e_int_flux"), "maj": ("majax", "maj", "major", "maj_axis", "bmaj"), "min": ("minax", "min", "minor", "min_axis", "bmin"), "pa": ("pa", "bpa"),
    "e_maj": ("e_maj", "e_majax"), "e_min": ("e_min", "e_minax"), "e_pa": ("e_pa",), "dc_maj": ("dc_maj",), "dc_min": ("dc_min",), "dc_pa": ("dc_pa",),
    "rms": ("isl_rms", "island_rms", "rms", "rmsnoise", "noise"),
}
_PEAK = {"Jy": "Jy / beam", "mJy": "mJy / beam", "uJy": "uJy / beam"}


def client(**kw: Any) -> TapClient:
    return TapClient("astron_vo", **kw)


def get(key: str) -> Collection:
    if key not in COLLECTIONS:
        raise InvalidDataError(f"Unknown collection {key!r}; available: {sorted(COLLECTIONS)}.")
    return COLLECTIONS[key]


def find_tables(pattern: str, tap: TapClient | None = None) -> Table:
    """Tables at vo.astron.nl whose name or description contains ``pattern``."""
    return (tap or client()).tables(pattern)


def catalog(collection: str, target: Any, radius_deg: float, *, kind: str = "sources", where: list[str] | None = None, standard: bool = True,
            tap: TapClient | None = None, **kw: Any) -> Table:
    """Catalogue entries around a target, in the standard source schema unless ``standard=False``."""
    c = get(collection)
    pos = vo.resolve_target(target)
    ra, dec = float(pos.ra.deg), float(pos.dec.deg)
    table = {"sources": c.sources, "gaussians": c.gaussians}.get(kind)
    if table:
        if standard and not c.standard:
            raise InvalidDataError(f"{c.title}: {c.note}.")
        t = (tap or client()).cone(table, ra, dec, radius_deg, ra_col=c.ra_col, dec_col=c.dec_col, where=where, **kw)
    else:
        raise ArchiveError(f"{c.title} has no {kind} catalogue here. find_tables({c.key.split('_')[0]!r}) lists what the service has.")
    return to_standard(t, c) if standard else t


def to_standard(t: Table, c: Collection) -> Table:
    """Rename and convert a PyBDSF-style catalogue to :data:`~achird_radio.core.contracts.SOURCE_SCHEMA`.

    The Apertif catalogues have no fitted sizes (``maj``, ``min``, ``pa``). Those columns are then NaN, and ``meta["not_in_catalogue"]`` lists them.
    ``meta["corrected_units"]`` lists columns whose stated unit is known to be wrong.
    """
    low = {n.lower(): n for n in t.colnames}
    out = Table()
    units = {x.name: x.unit for x in SOURCE_SCHEMA.columns}
    missing, absent, corrected = [], [], {}
    for std, names in _ALIASES.items():
        src = next((low[n] for n in names if n in low), None)
        if src is None:
            if std in ("maj", "min", "pa"):
                absent.append(std)
                out[std] = np.full(len(t), np.nan)
                out[std].unit = units[std]
            elif SOURCE_SCHEMA[std].required:
                missing.append(std)
            continue
        if units[std] is None:
            out[std] = np.asarray(t[src]).astype(str)
            continue
        if t[src].unit is None:
            raise ArchiveError(f"{c.title}: the service gives no unit for column {src}, so it cannot be converted safely. Use standard=False.")
        unit = u.Unit(str(t[src].unit))
        stated, real = c.wrong_units.get(src.lower(), (None, None))
        if stated is not None and unit == u.Unit(stated):
            corrected[std] = f"{stated} -> {real}"
            unit = u.Unit(real)
        if std in ("peak_flux", "e_peak_flux", "rms") and str(unit) in _PEAK:
            unit = u.Unit(_PEAK[str(unit)])  # some catalogues leave out "per beam"
        out[std] = np.ma.filled(np.ma.asarray(t[src], float), np.nan)
        out[std].unit = unit
    if missing:
        raise ArchiveError(f"{c.title}: no column found for {missing}. The service returned {t.colnames}. Use standard=False.")
    out["freq"] = np.full(len(t), c.freq_mhz)
    out["freq"].unit = u.MHz
    out.meta.update({k: v for k, v in t.meta.items() if k in ("query", "service", "cache")}, collection=c.key, beam_arcsec=c.beam_arcsec)
    if absent:
        out.meta["not_in_catalogue"] = absent
    if corrected:
        out.meta["corrected_units"] = corrected
    out = SOURCE_SCHEMA.validate(out)
    if len(out) and (np.nanmedian(out["peak_flux"] / out["rms"]) < 1 or np.nanmedian(out["e_ra"]) > 10 * c.beam_arcsec):
        raise ArchiveError(f"{c.title}: the values are impossible (sources far below the noise, or position errors much larger than the beam). The units that the service states "
                           "are probably wrong. Use standard=False and check them.")
    return out


def images(collection: str, target: Any, radius_deg: float, tap: TapClient | None = None, **kw: Any) -> Table:
    """Image products that cover or lie near a target. ``accref`` is the download address."""
    c = get(collection)
    pos = vo.resolve_target(target)
    ra, dec = float(pos.ra.deg), float(pos.dec.deg)
    if not c.images:
        raise ArchiveError(f"{c.title} has no image table listed. {c.note}")
    tap = tap or client()
    names = {str(n).lower(): str(n) for n in tap.columns(c.images)["column_name"]}
    r = next((names[n] for n in ("centeralpha", "ra", "s_ra") if n in names), None)
    d = next((names[n] for n in ("centerdelta", "dec", "s_dec") if n in names), None)
    if r is None or d is None:
        raise ArchiveError(f"{c.images} has no position columns among {sorted(names)}.")
    return tap.cone(adql_name(c.images), ra, dec, radius_deg, ra_col=r, dec_col=d, **kw)
