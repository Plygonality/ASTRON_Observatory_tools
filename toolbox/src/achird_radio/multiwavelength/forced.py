"""Photometry at given positions, with upper limits for non-detections."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import RadioImage


def forced_peak(img: RadioImage, ra: Sequence[float], dec: Sequence[float], rms: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Brightness (Jy/beam) and noise at positions in a radio image, by cubic interpolation. For an unresolved source this is its flux density.

    The noise in a radio image is correlated like the beam, and then the value at the position is already the best estimate for a point source; fitting a beam to the surrounding pixels adds noise. A position error of a tenth of the
    beam FWHM lowers the flux by 3 %. Pixels outside the image or next to blanks give NaN. Negative values are real measurements and must be kept in averages.
    """
    from scipy.ndimage import map_coordinates

    from achird_radio.source_finding.background import rms_map

    if img.is_cube:
        raise InvalidDataError("forced_peak works on one plane.")
    d = np.asarray(img.data, float)
    if rms is None:
        box = int(np.clip(30 * np.sqrt(img.pixels_per_beam), 16, max(16, min(d.shape) // 3)))
        rms = rms_map(d, box)[1]
    x, y = img.wcs.world_to_pixel_values(np.asarray(ra, float), np.asarray(dec, float))
    x, y = np.atleast_1d(x), np.atleast_1d(y)
    bad = ~np.isfinite(d)
    f = map_coordinates(np.where(bad, 0, d), [y, x], order=3, mode="constant", cval=np.nan)
    f[map_coordinates(bad.astype(float), [y, x], order=1, mode="constant", cval=1.0) > 0] = np.nan
    f[(x < 0) | (y < 0) | (x > d.shape[1] - 1) | (y > d.shape[0] - 1)] = np.nan
    e = map_coordinates(np.nan_to_num(rms), [y, x], order=1, mode="nearest")
    return f, np.where(np.isfinite(f) & (e > 0), e, np.nan)


def aperture(data: np.ndarray, wcs: Any, ra: Sequence[float], dec: Sequence[float], radius_arcsec: float, annulus_arcsec: tuple[float, float] | None = None, error: np.ndarray | None = None,
             aperture_correction: float = 1.0) -> Table:
    """Aperture photometry in an optical, infrared or X-ray image, in the units of the data times pixels.

    For HST and JWST images in MJy/sr multiply by the pixel area in steradians. The aperture correction depends on instrument, filter and radius, and is not looked up: the default of 1 means none was applied. Without ``error`` the uncertainty comes
    from the scatter in the background annulus, which underestimates it for drizzled images with correlated pixels.
    """
    from photutils.aperture import ApertureStats, CircularAnnulus, CircularAperture, aperture_photometry

    x, y = wcs.world_to_pixel_values(np.asarray(ra, float), np.asarray(dec, float))
    scale = np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix))) * 3600
    pos = np.c_[np.atleast_1d(x), np.atleast_1d(y)]
    d = np.asarray(data, float)
    bad = ~np.isfinite(d)
    ap = CircularAperture(pos, radius_arcsec / scale)
    phot = aperture_photometry(np.where(bad, 0, d), ap, error=error, mask=bad)
    area = ap.area_overlap(d, mask=bad)
    inside = area > 0.99 * ap.area
    f = np.asarray(phot["aperture_sum"], float)
    var = np.asarray(phot["aperture_sum_err"], float) ** 2 if error is not None else np.zeros(len(f))
    if annulus_arcsec:
        st = ApertureStats(d, CircularAnnulus(pos, *(a / scale for a in annulus_arcsec)), mask=bad)
        bg, sg = np.atleast_1d(st.median).astype(float), np.atleast_1d(st.mad_std).astype(float)
        f = f - bg * area
        if error is None:
            var = sg**2 * area
        var = var + (1.2533 * sg * area) ** 2 / np.maximum(np.atleast_1d(st.sum_aper_area.value).astype(float), 1)
    elif error is None:
        raise InvalidDataError("Give an error map or a background annulus; otherwise the uncertainty is unknown.")
    return Table({"flux": np.where(inside, f, np.nan) * aperture_correction, "e_flux": np.where(inside, np.sqrt(var), np.nan) * aperture_correction, "complete": inside},
                 meta={"radius_arcsec": radius_arcsec, "aperture_correction": aperture_correction})


def detections_and_limits(flux: np.ndarray, err: np.ndarray, detect_sigma: float = 3.0, limit_sigma: float = 3.0) -> Table:
    """Split measurements into detections and upper limits. The limit is ``max(flux, 0) + limit_sigma × err``. For fits use the fluxes and errors themselves: they hold more information than a limit."""
    f, e = np.asarray(flux, float), np.asarray(err, float)
    with np.errstate(invalid="ignore"):
        det = f > detect_sigma * e
    return Table({"flux": f, "e_flux": e, "detected": det, "limit": np.where(det, np.nan, np.maximum(f, 0) + limit_sigma * e)})
