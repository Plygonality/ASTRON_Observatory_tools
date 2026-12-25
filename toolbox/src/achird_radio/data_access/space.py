"""NASA, ESA and ESO archives. MAST goes through the sibling ``achird`` package, the others through TAP."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.data_access import registry, vo
from achird_radio.data_access.retrieve import BulkResult, Item, fetch_all
from achird_radio.data_access.tap import TapClient, obscore_query

MISSIONS = ("HST", "JWST", "Roman", "TESS", "Kepler", "K2", "GALEX", "PS1")
HEASARC_TABLES = {"chandra": "chanmaster", "xmm": "xmmmaster", "swift": "swiftmastr", "nustar": "numaster", "rosat": "rosmaster", "xmm_catalogue": "xmmssc"}


def mast_search(target: Any, radius_arcmin: float = 2.0, missions: tuple[str, ...] = ("HST", "JWST"), product_type: str | None = "image", *, observations: Any = None, **kw: Any) -> Table:
    """Observations of HST, JWST, Roman, TESS, Kepler, K2, GALEX or PS1."""
    from achird.acquisition import mast_search as search

    bad = [m for m in missions if m.lower() not in {x.lower() for x in MISSIONS} | {"hubble"}]
    if bad:
        raise InvalidDataError(f"Unknown mission(s) {bad}; available: {MISSIONS}.")
    p = vo.resolve_target(target)
    return Table.from_pandas(search(float(p.ra.deg), float(p.dec.deg), radius_arcmin, missions, product_type, observations=observations, **kw))


def mast_products(table: Table, *, observations: Any = None, **kw: Any) -> Table:
    from achird.acquisition import mast_products as products

    return Table.from_pandas(products([str(x) for x in table["obsid"]], observations=observations, **kw))


def mast_download(products: Table, dest: str | Path, **kw: Any) -> BulkResult:
    """Download MAST products. Proprietary files are left out unless ``MAST_API_TOKEN`` is set."""
    import os

    pub = np.asarray(products["public"], bool) if "public" in products.colnames else np.ones(len(products), bool)
    sel = products if os.environ.get("MAST_API_TOKEN") else products[pub]
    items = [Item(str(r["download_url"]), str(r["productFilename"]), int(r["size"]) if "size" in sel.colnames else None, subdir=str(r["obs_id"])) for r in sel]
    return fetch_all(items, dest, archive="mast", **kw)


def eso_search(target: Any, radius_deg: float = 0.1, *, product: str | None = None, instrument: str | None = None, tap: TapClient | None = None, top: int = 5000, **kw: Any) -> Table:
    """Reduced ESO products (Phase 3), such as MUSE cubes and X-shooter spectra."""
    p = vo.resolve_target(target)
    q = obscore_query(registry.get("eso"), p.ra.deg, p.dec.deg, radius_deg, product=product, instrument=instrument, top=top)
    return (tap or TapClient("eso")).query(q, allow_truncated=True, **kw)


def heasarc_search(mission: str, target: Any, radius_deg: float = 0.25, *, tap: TapClient | None = None, **kw: Any) -> Table:
    """Observations of one high-energy mission. ``mission`` is a key of HEASARC_TABLES or a HEASARC table name."""
    p = vo.resolve_target(target)
    return (tap or TapClient("heasarc")).cone(HEASARC_TABLES.get(mission, mission), p.ra.deg, p.dec.deg, radius_deg, **kw)


def gaia_search(target: Any, radius_deg: float = 0.1, *, columns: list[str] | None = None, g_max: float | None = None, table: str = "gaiadr3.gaia_source",
                tap: TapClient | None = None, **kw: Any) -> Table:
    """Gaia sources. Positions are at epoch J2016.0, so propagate the proper motions before matching to data from another epoch."""
    p = vo.resolve_target(target)
    cols = columns or ["source_id", "ra", "dec", "ra_error", "dec_error", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "ruwe"]
    t = (tap or TapClient("gaia")).cone(table, p.ra.deg, p.dec.deg, radius_deg, columns=cols,
                                        where=[f"phot_g_mean_mag < {float(g_max)!r}"] if g_max is not None else None, **kw)
    t.meta["epoch"] = 2016.0
    return t


def esa_search(archive: str, target: Any, radius_deg: float = 0.1, *, tap: TapClient | None = None, top: int = 5000, **kw: Any) -> Table:
    """ObsCore search in the ESA Hubble (``esa_hst``) or JWST (``esa_jwst``) archive, or in the Chandra archive (``chandra``)."""
    p = vo.resolve_target(target)
    return (tap or TapClient(archive)).query(obscore_query(registry.get(archive), p.ra.deg, p.dec.deg, radius_deg, top=top), allow_truncated=True, **kw)
