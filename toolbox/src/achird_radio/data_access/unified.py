"""One search over many archives, and a check of which services answer."""

from __future__ import annotations

import time
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import Any

import numpy as np
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.data_access import registry, space, vo
from achird_radio.data_access.tap import TapClient, obscore_query

COLUMNS = {"archive": "U16", "collection": "U64", "instrument": "U64", "obs_id": "U128", "target": "U128", "product_type": "U32", "ra": "f8", "dec": "f8",
           "freq_min_hz": "f8", "freq_max_hz": "f8", "resolution_arcsec": "f8", "t_exp_s": "f8", "calib_level": "i4", "access_url": "U1024", "rights": "U32"}
_C = 299792458.0


def _column(t: Table, name: str, default: Any = "") -> np.ndarray:
    if name not in t.colnames:
        return np.full(len(t), default)
    c = t[name]
    if isinstance(default, float):
        return np.ma.filled(np.ma.asarray(c).astype(float), np.nan)
    return np.array(["" if v is None or v is np.ma.masked else str(v) for v in c]) if len(c) else np.array([], "U1")


def from_obscore(t: Table, archive: str) -> Table:
    out = Table({k: np.empty(len(t), v) for k, v in COLUMNS.items()})
    if len(t) == 0:
        return out
    out["archive"] = archive
    for dst, src in (("collection", "obs_collection"), ("instrument", "instrument_name"), ("obs_id", "obs_id"), ("target", "target_name"),
                     ("product_type", "dataproduct_type"), ("access_url", "access_url"), ("rights", "data_rights")):
        out[dst] = _column(t, src).astype(COLUMNS[dst])
    for dst, src in (("ra", "s_ra"), ("dec", "s_dec"), ("resolution_arcsec", "s_resolution"), ("t_exp_s", "t_exptime")):
        out[dst] = _column(t, src, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        out["freq_min_hz"], out["freq_max_hz"] = _C / _column(t, "em_max", np.nan), _C / _column(t, "em_min", np.nan)
    lev = _column(t, "calib_level", np.nan)
    out["calib_level"] = np.where(np.isfinite(lev), lev, -1).astype(int)
    return out


def from_mast(t: Table) -> Table:
    out = Table({k: np.empty(len(t), v) for k, v in COLUMNS.items()})
    if len(t) == 0:
        return out
    out["archive"] = "mast"
    for dst, src in (("collection", "obs_collection"), ("instrument", "instrument_name"), ("obs_id", "obs_id"), ("target", "target_name"),
                     ("product_type", "dataproduct_type"), ("rights", "dataRights")):
        out[dst] = _column(t, src).astype(COLUMNS[dst])
    out["ra"], out["dec"], out["t_exp_s"] = _column(t, "s_ra", np.nan), _column(t, "s_dec", np.nan), _column(t, "t_exptime", np.nan)
    out["freq_min_hz"] = out["freq_max_hz"] = out["resolution_arcsec"] = np.nan
    lev = _column(t, "calib_level", np.nan)
    out["calib_level"] = np.where(np.isfinite(lev), lev, -1).astype(int)
    out["access_url"] = ""
    return out


def search(target: Any, radius_deg: float = 0.05, archives: Sequence[str] | None = None, *, product: str | None = None, freq_range_hz: tuple[float, float] | None = None,
           top: int = 1000, clients: dict[str, Any] | None = None) -> Table:
    """Search many archives at once and return one table with the columns in :data:`COLUMNS`.

    Archives that fail do not stop the others. They are listed with the reason in ``table.meta["failed"]``; an empty result from an archive
    that answered is listed in ``table.meta["searched"]`` with 0 rows. Check both before concluding that no data exist.
    """
    names = list(archives) if archives else [*registry.obscore_archives(), "mast"]
    for n in names:
        registry.get(n)
        if n != "mast" and n not in registry.obscore_archives():
            raise InvalidDataError(f"{n} cannot be searched by position here. {registry.get(n).note} See achird_radio.data_access.{registry.get(n).client}.")
    p = vo.resolve_target(target)
    clients = clients or {}

    def one(name: str):
        try:
            if name == "mast":
                return name, from_mast(space.mast_search(p, radius_deg * 60, product_type=product, observations=clients.get("mast"), max_results=top)), None
            a = registry.get(name)
            q = obscore_query(a, p.ra.deg, p.dec.deg, radius_deg, product=product, freq_range_hz=freq_range_hz, top=top)
            return name, from_obscore((clients.get(name) or TapClient(name)).query(q, allow_truncated=True), name), None
        except Exception as exc:  # noqa: BLE001 - reported per archive
            return name, None, f"{type(exc).__name__}: {str(exc).splitlines()[0]}"

    with ThreadPoolExecutor(max_workers=8) as pool:
        res = list(pool.map(one, names))
    parts = [t for _, t, e in res if e is None]
    out = Table({k: np.concatenate([np.asarray(t[k]) for t in parts]) if parts else np.empty(0, v) for k, v in COLUMNS.items()})
    for c, unit in (("ra", "deg"), ("dec", "deg"), ("freq_min_hz", "Hz"), ("freq_max_hz", "Hz"), ("resolution_arcsec", "arcsec"), ("t_exp_s", "s")):
        out[c].unit = unit
    out.meta.update(target=(float(p.ra.deg), float(p.dec.deg)), radius_deg=radius_deg, searched={n: len(t) for n, t, e in res if e is None},
                    failed={n: e for n, _, e in res if e is not None}, row_limit=top)
    return out


def check(archives: Sequence[str] | None = None, timeout: float = 20.0, get: Callable[..., Any] | None = None) -> Table:
    """Contact each service once and report whether it answers. TAP services must return a capabilities document."""
    if get is None:
        import requests

        get = requests.get
    rows = []

    def one(key: str):
        a = registry.get(key)
        url = f"{a.tap}/capabilities" if a.tap else a.portal
        t0 = time.perf_counter()
        try:
            r = get(url, timeout=timeout, stream=True)
            body = next(r.iter_content(65536), b"")
            ok = r.status_code < 400 and (not a.tap or b"capabilit" in body.lower())
            detail = f"HTTP {r.status_code}" + ("" if ok else ", no capabilities document" if r.status_code < 400 else "")
        except Exception as exc:  # noqa: BLE001
            ok, detail = False, type(exc).__name__
        return key, "TAP" if a.tap else "portal", ok, detail, round(time.perf_counter() - t0, 2), a.evidence, url

    with ThreadPoolExecutor(max_workers=8) as pool:
        rows = list(pool.map(one, archives or list(registry.ARCHIVES)))
    return Table(rows=rows, names=("archive", "kind", "ok", "detail", "seconds", "evidence", "url"))
