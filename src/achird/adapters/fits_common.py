"""Helpers shared by every FITS-based adapter."""

from __future__ import annotations

import warnings
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning

from achird.core.provenance import sha256_file, verify_unchanged
from achird.models.observation import MISSING, SourcedValue

PLACEHOLDERS = {"", "?", "N/A", "NA", "NONE", "NULL", "UNKNOWN", "NAN", "-999", "-999.0"}


@contextmanager
def open_fits(path: Path) -> Iterator[tuple[fits.HDUList, str, int]]:
    """Open read-only, yield ``(hdul, sha256, nbytes)``, verify unchanged on exit."""
    sha, nbytes = sha256_file(path)
    # Memory-map large images; astropy cannot memory-map scaled integer planes
    # (BZERO/BSCALE/BLANK, e.g. uint32 DQ), so those files are read normally.
    with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=False) as probe:
        scaled = any(
            getattr(hdu, "is_image", False) and any(k in hdu.header for k in ("BZERO", "BSCALE", "BLANK"))
            for hdu in probe
        )
    with fits.open(path, mode="readonly", memmap=not scaled, lazy_load_hdus=False) as hdul:
        yield hdul, sha, nbytes
    verify_unchanged(path, sha, nbytes)


def is_fits(path: Path) -> bool:
    try:
        with Path(path).open("rb") as handle:
            return handle.read(9) == b"SIMPLE  ="
    except OSError:
        return False


def primary_header(path: Path) -> fits.Header | None:
    """Primary header only, for cheap ``identify`` checks. Never raises."""
    if not is_fits(path):
        return None
    try:
        return fits.getheader(path, 0)
    except Exception:
        return None


def clean(value: Any) -> Any:
    """Return ``None`` for header placeholders; strip strings."""
    if value is None:
        return None
    if isinstance(value, str):
        text = value.strip()
        return None if text.upper() in PLACEHOLDERS else text
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def first(header_list: list[fits.Header | None], *keys: str) -> Any:
    for header in header_list:
        if header is None:
            continue
        for key in keys:
            if key in header:
                value = clean(header[key])
                if value is not None:
                    return value
    return None


def find_hdu(hdul: fits.HDUList, extname: str, extver: int | None = None):
    for hdu in hdul:
        name = str(hdu.header.get("EXTNAME", "")).strip().upper()
        if name != extname.upper():
            continue
        if extver is not None and int(hdu.header.get("EXTVER", 1)) != int(extver):
            continue
        return hdu
    return None


def first_image_hdu(hdul: fits.HDUList, ndim: int = 2):
    for hdu in hdul:
        if hdu.data is not None and getattr(hdu, "is_image", False) and np.ndim(hdu.data) == ndim:
            return hdu
    return None


def celestial_wcs(header: fits.Header) -> tuple[WCS | None, str]:
    """Celestial FITS WCS from a header, or ``(None, 'NONE')``."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        try:
            wcs = WCS(header)
        except Exception:
            return None, "NONE"
    if not wcs.has_celestial:
        return None, "NONE"
    celestial = wcs.celestial
    return celestial, "FITS"


def pixel_scale_from_wcs(wcs: Any, shape: tuple[int, int] | None = None) -> SourcedValue:
    """Geometric-mean pixel scale in arcsec from a FITS WCS or a GWCS."""
    if wcs is None:
        return MISSING
    try:
        from astropy.wcs.utils import proj_plane_pixel_scales

        if isinstance(wcs, WCS):
            scales = proj_plane_pixel_scales(wcs) * 3600.0
            return SourcedValue(float(np.sqrt(scales[0] * scales[1])), "WCS (projection-plane scale)")
    except Exception:
        pass
    if shape is not None:
        try:
            return SourcedValue(_numerical_scale(wcs, shape), "WCS (numerical derivative at image centre)")
        except Exception:
            return MISSING
    return MISSING


def _numerical_scale(wcs: Any, shape: tuple[int, int]) -> float:
    cy, cx = (shape[0] - 1) / 2.0, (shape[1] - 1) / 2.0
    points = wcs.pixel_to_world([cx, cx + 1, cx], [cy, cy, cy + 1])
    points = points[0] if isinstance(points, (list, tuple)) else points
    dx = points[0].separation(points[1]).arcsec
    dy = points[0].separation(points[2]).arcsec
    return float(np.sqrt(dx * dy))


def observation_date(headers: list[fits.Header | None]) -> str | None:
    """ISO-8601 UTC-ish date from common keywords. ``None`` if none present."""
    date = first(headers, "DATE-BEG", "DATE-OBS", "DATE_OBS")
    time = first(headers, "TIME-OBS", "TIME_OBS")
    if date:
        text = str(date)
        if time and "T" not in text:
            text = f"{text}T{time}"
        return text
    for key in ("EXPSTART", "MJD-OBS", "MJD-BEG", "MJD_OBS", "TSTART_MJD"):
        mjd = first(headers, key)
        if mjd is not None:
            try:
                return Time(float(mjd), format="mjd").isot
            except (TypeError, ValueError):
                continue
    return None


def as_float(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if np.isfinite(number) else None


def header_subset(header: fits.Header | None, limit: int = 400) -> dict[str, Any]:
    """Copy scalar header cards (not COMMENT/HISTORY) for the metadata record."""
    if header is None:
        return {}
    out: dict[str, Any] = {}
    for card in header.cards[:limit]:
        key = card.keyword
        if not key or key in {"COMMENT", "HISTORY", ""}:
            continue
        value = card.value
        if isinstance(value, (str, int, float, bool)):
            out[key] = value
    return out


def float_copy(data: Any) -> np.ndarray:
    """Copy a FITS array into native-endian float32/64 (keeps float32 to save memory)."""
    array = np.asarray(data)
    dtype = np.float32 if array.dtype.itemsize <= 4 and array.dtype.kind in "fiu" else np.float64
    return np.array(array, dtype=dtype, copy=True)


def int_copy(data: Any) -> np.ndarray:
    array = np.asarray(data)
    if array.dtype.kind not in "ui":
        raise ValueError("DQ array is not integer-typed.")
    return np.array(array, dtype=array.dtype.newbyteorder("="), copy=True)
