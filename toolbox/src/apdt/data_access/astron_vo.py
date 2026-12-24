"""Collections in the ASTRON VO (https://vo.astron.nl), a GAVO DaCHS data centre.

Table names that ASTRON documents are listed in :data:`COLLECTIONS`. For the others, :func:`find_tables` asks the service itself,
so a renamed table gives a clear error with the names that do exist. Column names are looked up as well: catalogues are returned
in the toolbox's standard schema, with units taken from the service.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from astropy import units as u
from astropy.table import Table

from apdt.core.contracts import SOURCE_SCHEMA
from apdt.core.errors import ArchiveError, InvalidDataError
from apdt.data_access import vo
from apdt.data_access.tap import TapClient, adql_name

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
    cone_path: str | None = None  # DaCHS service path, used when the TAP table is not documented
    image_path: str | None = None
    note: str = ""


COLLECTIONS: dict[str, Collection] = {c.key: c for c in (
    Collection("lotss_dr3", "LoTSS DR3", 144.0, 6.0, "lotss_dr3.main_sources", "lotss_dr3.main_gausses", "lotss_dr3.mosaics", "lotss_dr3/q/src_cone",
               note="Covers 88 % of the northern sky; 13.7 million sources"),
    Collection("lotss_dr2", "LoTSS DR2", 144.0, 6.0, "lotss_dr2.main_sources", "lotss_dr2.main_gausses", "lotss_dr2.mosaics", "lotss_dr2/q/src_cone"),
    Collection("lotss_dr1", "LoTSS DR1 raw radio catalogue (HETDEX field)", 144.0, 6.0, "hetdex.main", images="hetdex.hetdex_images", cone_path="hetdex/lotss-dr1-raw/cone"),
    Collection("lotss_dr1_xmatch", "LoTSS DR1 with optical identifications", 144.0, 6.0, cone_path="hetdex/lotss-dr1/cone"),
    Collection("lolss", "LoLSS", 54.0, 47.0, cone_path="lolss/q/cone", image_path="lolss/q/cutout"),
    Collection("tgssadr", "TGSS ADR", 147.5, 25.0, images="tgssadr.img_main", cone_path="tgssadr/q/cone", image_path="tgssadr/q_fits/imgs"),
    Collection("msss_mvf", "MSSS Verification Field", 135.0, 108.0, image_path="mvf/qimg/imgs", note="LBA and HBA images of 100 square degrees at 15h +69°"),
    Collection("lbcs", "LBCS long-baseline calibrators", 144.0, 1.0, cone_path="lbcs/lobos/cone"),
    Collection("apertif_dr1", "Apertif imaging DR1", 1355.0, 12.0, images="apertif_dr1.continuum_images", cone_path="apertif_dr1/q/apertif_dr1_catalogue",
               note="Continuum images are not corrected for the primary beam; see apdt.data_access.apertif"),
    Collection("sauron", "SAURON WSRT HI survey", 1420.4, 30.0, note="Historical WSRT images and velocity fields; use find_tables('sauron')"),
)}

# Column names in the PyBDSF-based catalogues, by standard name. The first one present is used.
_ALIASES = {
    "source_id": ("source_name", "source_id", "name", "id"), "ra": ("ra", "raj2000", "ra_j2000"), "dec": ("dec", "dej2000", "de", "decj2000", "dec_j2000"),
    "e_ra": ("e_ra", "e_ra_tot", "era"), "e_dec": ("e_dec", "e_de", "e_dec_tot", "edec"), "peak_flux": ("peak_flux", "speak", "sp", "peak"),
    "e_peak_flux": ("e_peak_flux", "e_speak", "e_peak"), "total_flux": ("total_flux", "sint", "st", "stotal", "int_flux"),
    "e_total_flux": ("e_total_flux", "e_sint", "e_stotal", "e_int_flux"), "maj": ("majax", "maj", "bmaj"), "min": ("minax", "min", "bmin"), "pa": ("pa", "bpa"),
    "e_maj": ("e_maj", "e_majax"), "e_min": ("e_min", "e_minax"), "e_pa": ("e_pa",), "dc_maj": ("dc_maj",), "dc_min": ("dc_min",), "dc_pa": ("dc_pa",),
    "rms": ("isl_rms", "rms", "rmsnoise", "noise"),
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
        t = (tap or client()).cone(table, ra, dec, radius_deg, where=where, **kw)
    elif kind == "sources" and c.cone_path:
        if where:
            raise InvalidDataError(f"{c.title} is read through a cone search, which takes no extra conditions. Filter the result instead.")
        t = vo.cone_search(f"{BASE}/{c.cone_path}/scs.xml?", ra, dec, radius_deg, verbosity=3)
    else:
        raise ArchiveError(f"{c.title} has no {kind} catalogue here. find_tables({c.key.split('_')[0]!r}) lists what the service has.")
    return to_standard(t, c) if standard else t


def to_standard(t: Table, c: Collection) -> Table:
    """Rename and convert a PyBDSF-style catalogue to :data:`~apdt.core.contracts.SOURCE_SCHEMA`."""
    low = {n.lower(): n for n in t.colnames}
    out = Table()
    units = {x.name: x.unit for x in SOURCE_SCHEMA.columns}
    missing = []
    for std, names in _ALIASES.items():
        src = next((low[n] for n in names if n in low), None)
        if src is None:
            if SOURCE_SCHEMA[std].required:
                missing.append(std)
            continue
        if units[std] is None:
            out[std] = np.asarray(t[src]).astype(str)
            continue
        if t[src].unit is None:
            raise ArchiveError(f"{c.title}: the service gives no unit for column {src}, so it cannot be converted safely. Use standard=False.")
        unit = u.Unit(str(t[src].unit))
        if std in ("peak_flux", "e_peak_flux", "rms") and str(unit) in _PEAK:
            unit = u.Unit(_PEAK[str(unit)])  # some catalogues leave out "per beam"
        out[std] = np.ma.filled(np.ma.asarray(t[src], float), np.nan)
        out[std].unit = unit
    if missing:
        raise ArchiveError(f"{c.title}: no column found for {missing}. The service returned {t.colnames}. Use standard=False.")
    out["freq"] = np.full(len(t), c.freq_mhz)
    out["freq"].unit = u.MHz
    out.meta.update({k: v for k, v in t.meta.items() if k in ("query", "service", "cache")}, collection=c.key, beam_arcsec=c.beam_arcsec)
    return SOURCE_SCHEMA.validate(out)


def images(collection: str, target: Any, radius_deg: float, tap: TapClient | None = None, **kw: Any) -> Table:
    """Image products that cover or lie near a target. ``accref`` is the download address."""
    c = get(collection)
    pos = vo.resolve_target(target)
    ra, dec = float(pos.ra.deg), float(pos.dec.deg)
    if c.image_path:
        return vo.image_search(f"{BASE}/{c.image_path}/siap.xml?", ra, dec, 2 * radius_deg)
    if not c.images:
        raise ArchiveError(f"{c.title} has no image table listed. {c.note}")
    tap = tap or client()
    names = {str(n).lower(): str(n) for n in tap.columns(c.images)["column_name"]}
    r = next((names[n] for n in ("centeralpha", "ra", "s_ra") if n in names), None)
    d = next((names[n] for n in ("centerdelta", "dec", "s_dec") if n in names), None)
    if r is None or d is None:
        raise ArchiveError(f"{c.images} has no position columns among {sorted(names)}.")
    return tap.cone(adql_name(c.images), ra, dec, radius_deg, ra_col=r, dec_col=d, **kw)
