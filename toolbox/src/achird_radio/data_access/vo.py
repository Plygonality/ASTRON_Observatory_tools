"""Simple VO protocols: cone search (SCS), image access (SIAP 1 and 2), spectra (SSAP) and DataLink."""

from __future__ import annotations

from typing import Any

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from achird_radio.core.cache import TableCache, key_for
from achird_radio.core.errors import ArchiveError, InvalidDataError, need


def _call(kind: str, url: str, func, use_cache: bool, **params: Any) -> Table:
    def make() -> Table:
        try:
            r = func()
        except Exception as exc:  # noqa: BLE001 - pyvo raises many types
            raise ArchiveError(f"The {kind} request to {url} failed: {type(exc).__name__}: {exc}") from exc
        t = r.to_table()
        for c in t.colnames:
            if t[c].dtype == object:
                t[c] = ["" if v is None else str(v) for v in t[c]]
        return t

    if not use_cache:
        return make()
    return TableCache(f"vo/{kind}").fetch(key_for(url=url, **params), make, url=url, **params)


def cone_search(url: str, ra: float, dec: float, radius_deg: float, verbosity: int = 2, use_cache: bool = True) -> Table:
    dal = need("pyvo", purpose="VO queries").dal
    return _call("scs", url, lambda: dal.conesearch(url, pos=(ra, dec), radius=radius_deg, verbosity=verbosity), use_cache, ra=ra, dec=dec, sr=radius_deg, v=verbosity)


def image_search(url: str, ra: float, dec: float, size_deg: float, version: int = 1, fmt: str | None = "image/fits", use_cache: bool = True) -> Table:
    dal = need("pyvo", purpose="VO queries").dal
    if version == 1:
        def go():
            return dal.imagesearch(url, pos=(ra, dec), size=size_deg, format=fmt or "all")
    elif version == 2:
        def go():
            return dal.sia2.search(url, pos=(ra * u.deg, dec * u.deg, size_deg / 2 * u.deg))
    else:
        raise InvalidDataError("version must be 1 or 2.")
    return _call(f"sia{version}", url, go, use_cache, ra=ra, dec=dec, size=size_deg, fmt=fmt)


def spectrum_search(url: str, ra: float, dec: float, diameter_deg: float, use_cache: bool = True) -> Table:
    dal = need("pyvo", purpose="VO queries").dal
    return _call("ssa", url, lambda: dal.spectrumsearch(url, pos=(ra, dec), diameter=diameter_deg), use_cache, ra=ra, dec=dec, d=diameter_deg)


def datalink(url: str, semantics: str | None = "#this") -> Table:
    """Resolve a DataLink document into its links. ``semantics=None`` returns all of them."""
    mod = need("pyvo.dal.adhoc", purpose="DataLink")
    try:
        res = mod.DatalinkResults.from_result_url(url)
    except Exception as exc:  # noqa: BLE001
        raise ArchiveError(f"Could not read the DataLink document {url}: {exc}") from exc
    rows = [(str(r.get("access_url") or ""), str(r.get("semantics") or ""), str(r.get("content_type") or ""), _int(r.get("content_length")),
             str(r.get("description") or ""), str(r.get("error_message") or "")) for r in res]
    t = Table(rows=rows or None, names=("access_url", "semantics", "content_type", "content_length", "description", "error_message"),
              dtype=("U1024", "U64", "U128", "i8", "U1024", "U256"))
    return t if semantics is None else t[t["semantics"] == semantics]


def _int(v: Any) -> int:
    try:
        return -1 if v is None or v is np.ma.masked else int(v)
    except (TypeError, ValueError):
        return -1


def resolve_target(target: str | SkyCoord | tuple[float, float]) -> SkyCoord:
    """Turn a name, a coordinate string, a ``(ra, dec)`` pair in degrees or a SkyCoord into ICRS coordinates.

    Names are looked up with CDS Sesame, which needs network access; coordinates never leave the machine.
    """
    if isinstance(target, SkyCoord):
        return target.icrs
    if isinstance(target, str):
        for kw in ({"unit": (u.hourangle, u.deg)} if ":" in target or "h" in target.lower() else {"unit": "deg"}, {}):
            try:
                return SkyCoord(target, **kw).icrs
            except Exception:  # noqa: BLE001 - not a coordinate string; try the next form
                continue
        try:
            return SkyCoord.from_name(target).icrs
        except Exception as exc:  # noqa: BLE001
            raise ArchiveError(f"{target!r} is not a coordinate and could not be resolved as a name: {exc}") from exc
    ra, dec = target
    return SkyCoord(float(ra), float(dec), unit="deg", frame="icrs")
