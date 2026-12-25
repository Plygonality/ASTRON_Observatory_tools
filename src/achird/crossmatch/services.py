"""Catalogue queries (VizieR, SIMBAD) with caching, rate limiting and provenance.

Only candidate coordinates and a search radius are sent to the services; no
image data leaves the machine. Results are cached under
``$ACHIRD_CACHE_DIR`` (default ``~/.achird/cache/catalogs``) as ECSV files with
a JSON sidecar recording the service, catalogue ID, query time, row count and
astroquery version. Cached results are reused; ``refresh=True`` re-queries.

Network access is never required by the tests: every function accepts a
``fetcher`` callable ``(spec, ra_deg, dec_deg, radius_arcsec) -> table``
that replaces the live query.
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from achird.core.errors import ArchiveError, OptionalDependencyError
from achird.core.provenance import package_version, utc_now
from achird.crossmatch.catalogs import DEFAULT_CATALOGS, CatalogSpec, get_spec
from achird.crossmatch.engine import MatchSettings, crossmatch_frame

logger = logging.getLogger(__name__)
Fetcher = Callable[[CatalogSpec, float, float, float], Any]
VIZIER_ROW_LIMIT = 5000
_LAST_CALL: dict[str, float] = {}


def cache_dir() -> Path:
    base = os.environ.get("ACHIRD_CACHE_DIR") or os.environ.get("ASTRON_CACHE_DIR")  # the second is its name before the software was renamed
    root = Path(base) if base else Path.home() / ".achird" / "cache"
    path = root / "catalogs"
    path.mkdir(parents=True, exist_ok=True)
    return path


def _throttle(service: str, min_interval_s: float = 0.5) -> None:
    last = _LAST_CALL.get(service, 0.0)
    wait = min_interval_s - (time.monotonic() - last)
    if wait > 0:
        time.sleep(wait)
    _LAST_CALL[service] = time.monotonic()


def _vizier_fetch(spec: CatalogSpec, ra: float, dec: float, radius_arcsec: float):
    try:
        from astropy import units as u
        from astropy.coordinates import SkyCoord
        from astroquery.vizier import Vizier
    except ImportError as exc:
        raise OptionalDependencyError("astroquery", "archives", "catalogue cross-matching") from exc
    _throttle("vizier")
    viz = Vizier(columns=["**"], row_limit=VIZIER_ROW_LIMIT)
    result = viz.query_region(SkyCoord(ra, dec, unit="deg", frame="icrs"), radius=radius_arcsec * u.arcsec,
                              catalog=spec.catalog_id)
    if len(result) == 0:
        return None  # empty field
    table = result[0]
    if len(table) >= VIZIER_ROW_LIMIT:
        logger.warning("%s: row limit %d reached; field truncated.", spec.name, VIZIER_ROW_LIMIT)
    return table


def _simbad_fetch(spec: CatalogSpec, ra: float, dec: float, radius_arcsec: float):
    try:
        from astropy import units as u
        from astropy.coordinates import SkyCoord
        from astroquery.simbad import Simbad
    except ImportError as exc:
        raise OptionalDependencyError("astroquery", "archives", "SIMBAD queries") from exc
    _throttle("simbad", 1.0)
    sim = Simbad()
    try:
        sim.add_votable_fields("otype")
    except Exception:  # noqa: BLE001 - field naming differs between astroquery versions
        pass
    return sim.query_region(SkyCoord(ra, dec, unit="deg", frame="icrs"), radius=radius_arcsec * u.arcsec)


def live_fetch(spec: CatalogSpec, ra: float, dec: float, radius_arcsec: float):
    if spec.service == "vizier":
        return _vizier_fetch(spec, ra, dec, radius_arcsec)
    if spec.service == "simbad":
        return _simbad_fetch(spec, ra, dec, radius_arcsec)
    raise ArchiveError(f"{spec.name}: service {spec.service!r} cannot be queried live; pass a local table.")


def _cache_key(spec: CatalogSpec, ra: float, dec: float, radius: float) -> str:
    text = f"{spec.service}|{spec.catalog_id}|{ra:.6f}|{dec:.6f}|{radius:.2f}"
    return hashlib.sha256(text.encode()).hexdigest()[:24]


def cached_fetch(spec: CatalogSpec, ra: float, dec: float, radius_arcsec: float,
                 fetcher: Fetcher | None = None, use_cache: bool = True, refresh: bool = False):
    """Return (table or None, provenance dict). Raises on query failure."""
    key = _cache_key(spec, ra, dec, radius_arcsec)
    path = cache_dir() / f"{spec.key}_{key}.ecsv" if use_cache and fetcher is None else None
    meta_path = path.with_suffix(".json") if path else None
    if path and not refresh and meta_path.exists():
        meta = json.loads(meta_path.read_text())
        if meta.get("rows", 0) == 0:
            return None, {**meta, "from_cache": True}
        if path.exists():
            from astropy.table import Table

            return Table.read(path, format="ascii.ecsv"), {**meta, "from_cache": True}
    table = (fetcher or live_fetch)(spec, ra, dec, radius_arcsec)
    rows = 0 if table is None else len(table)
    meta = {"catalog": spec.key, "service": spec.service if fetcher is None else "injected_fetcher",
            "catalog_id": spec.catalog_id, "ra": ra, "dec": dec, "radius_arcsec": radius_arcsec,
            "rows": rows, "utc": utc_now(), "astroquery": package_version("astroquery"), "from_cache": False}
    if path:
        if rows:
            from astropy.table import Table

            t = table if isinstance(table, Table) else Table.from_pandas(pd.DataFrame(table))
            try:
                t.write(path, format="ascii.ecsv", overwrite=True)
            except Exception as exc:  # noqa: BLE001 - cache is optional
                logger.debug("Could not cache %s: %s", spec.key, exc)
        meta_path.write_text(json.dumps(meta, indent=2))
    return table, meta


def crossmatch(candidates: pd.DataFrame, catalogs=DEFAULT_CATALOGS, *, obs_epoch: float | None = None,
               settings: MatchSettings | None = None, field_radius_arcsec: float = 60.0,
               fetcher: Fetcher | None = None, local_tables: dict[str, Any] | None = None,
               use_cache: bool = True, refresh: bool = False, max_candidates: int = 200
               ) -> dict[str, Any]:
    """Cross-match candidates (``ra``, ``dec``, ``pos_err_arcsec`` columns) against catalogues.

    One cone of ``field_radius_arcsec`` is queried per candidate per catalogue
    (the field also provides the local density for the chance-coincidence
    probability). Returns ``{"summary", "counterparts", "queries", "settings"}``.
    """
    settings = settings or MatchSettings()
    local_tables = local_tables or {}
    if len(candidates) > max_candidates:
        raise ArchiveError(f"{len(candidates)} candidates exceed max_candidates={max_candidates}; "
                           "select candidates first or raise the limit deliberately (rate limits apply).")
    summaries, cps, queries = [], [], []
    for item in catalogs:
        spec = item if isinstance(item, CatalogSpec) else get_spec(item)
        if spec.key in local_tables:
            s, c = crossmatch_frame(candidates, local_tables[spec.key], spec, obs_epoch, settings)
            queries.append({"catalog": spec.key, "service": "local", "rows": len(local_tables[spec.key])})
        else:
            tables, errors = {}, {}
            for idx, cand in candidates.iterrows():
                ra, dec = float(cand.get("ra", np.nan)), float(cand.get("dec", np.nan))
                if not (np.isfinite(ra) and np.isfinite(dec)) or spec.covers(dec) == "OUTSIDE_FOOTPRINT":
                    tables[idx] = []
                    continue
                try:
                    t, meta = cached_fetch(spec, ra, dec, field_radius_arcsec, fetcher, use_cache, refresh)
                    tables[idx] = [] if t is None else t
                    queries.append(meta)
                except OptionalDependencyError:
                    raise
                except Exception as exc:  # noqa: BLE001 - recorded as QUERY_FAILED, never as NO_MATCH
                    errors[idx] = f"{type(exc).__name__}: {exc}"
                    queries.append({"catalog": spec.key, "ra": ra, "dec": dec, "error": errors[idx], "utc": utc_now()})
            s, c = crossmatch_frame(candidates, tables, spec, obs_epoch, settings, field_radius_arcsec, errors)
        summaries.append(s)
        if len(c):
            cps.append(c)
    summary = pd.concat(summaries, ignore_index=True) if summaries else pd.DataFrame()
    return {
        "summary": summary,
        "counterparts": pd.concat(cps, ignore_index=True) if cps else pd.DataFrame(),
        "queries": queries,
        "settings": {**settings.__dict__, "field_radius_arcsec": field_radius_arcsec, "obs_epoch": obs_epoch,
                     "catalogs": [c if isinstance(c, str) else c.key for c in catalogs]},
        "interpretation": ("MATCHED/AMBIGUOUS are positional associations within the stated uncertainty; "
                           "NO_MATCH is not evidence of novelty; NOT_COVERED and QUERY_FAILED make no statement."),
    }


def per_candidate_status(summary: pd.DataFrame) -> pd.DataFrame:
    """Wide table: one row per candidate, one status column per catalogue."""
    if summary.empty:
        return summary
    return summary.pivot_table(index="candidate_index", columns="catalog", values="status", aggfunc="first")
