"""Primary-beam models and correction.

Which images are already corrected differs between public products, and correcting twice or not at all changes fluxes by
factors at the edge of the field:

* LoTSS mosaics are corrected.
* **Apertif DR1 continuum images are not corrected.** ASTRON provides a measured beam image for each compound beam; use
  :func:`correct_with_beam_image`. ASTRON advises against the old WSRT cos⁶ model for Apertif.
* Old WSRT and VLA images: check the header and the paper.

For LOFAR visibilities use WSClean with ``primary_beam=True`` (EveryBeam). The analytic models here are approximations.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.special import j1

from achird_radio.core import units as U
from achird_radio.core.contracts import require_positive
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import RadioImage, read_image


def gaussian(radius_deg, fwhm_deg: float):
    return np.exp(-4 * np.log(2) * (np.asarray(radius_deg) / fwhm_deg) ** 2)


def airy(radius_deg, freq_hz: float, diameter_m: float, blockage_m: float = 0.0):
    """Power pattern of a uniformly illuminated dish, optionally with a central blockage."""
    x = np.pi * diameter_m * freq_hz / U.C * np.sin(np.radians(np.asarray(radius_deg, float)))
    e = blockage_m / diameter_m
    f = lambda y: np.where(np.abs(y) < 1e-8, 1.0, 2 * j1(y) / np.where(y == 0, 1, y))  # noqa: E731
    return ((f(x) - e**2 * f(e * x)) / (1 - e**2)) ** 2


def wsrt_cos6(radius_deg, freq_hz: float, c: float = 68.0):
    """Classic WSRT 25 m beam before Apertif, ``cos⁶(c ν r)`` with ν in GHz and r in degrees inside the cosine."""
    arg = c * freq_hz / 1e9 * np.asarray(radius_deg, float)
    return np.where(np.abs(arg) < 90, np.cos(np.radians(np.minimum(np.abs(arg), 90))) ** 6, 0.0)


def radius_map(img: RadioImage, ra: float | None = None, dec: float | None = None) -> np.ndarray:
    """Angular distance in degrees of each pixel from the pointing centre, by default the reference position."""
    ra0, dec0 = (img.wcs.wcs.crval if ra is None else (ra, dec))
    y, x = np.indices(img.data.shape[-2:])
    lon, lat = img.wcs.wcs_pix2world(x.ravel(), y.ravel(), 0)
    d, d0, a = np.radians(lat), np.radians(dec0), np.radians(lon - ra0)
    s = np.sin((d - d0) / 2) ** 2 + np.cos(d) * np.cos(d0) * np.sin(a / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))).reshape(y.shape)


def correct(img: RadioImage, response: np.ndarray, cutoff: float = 0.2) -> tuple[RadioImage, np.ndarray]:
    """Divide by the beam and blank where the response is below ``cutoff``. Returns the image and the noise scaling ``1/response``."""
    require_positive(cutoff=cutoff)
    if response.shape != img.data.shape[-2:]:
        raise InvalidDataError(f"The beam has shape {response.shape}; the image has {img.data.shape[-2:]}.")
    if img.header.get("PBCOR"):
        raise InvalidDataError("This image is already corrected for the primary beam (PBCOR is set).")
    scale = np.where(response >= cutoff, 1 / np.where(response > 0, response, np.inf), np.nan)
    out = img.replace(data=np.asarray(img.data, float) * scale, header=img.header.copy())
    out.header["PBCOR"] = (True, "corrected for the primary beam")
    out.meta = {**img.meta, "pb_cutoff": cutoff}
    return out, scale


def correct_with_beam_image(image: str | Path | RadioImage, beam: str | Path | RadioImage, cutoff: float = 0.1) -> tuple[RadioImage, np.ndarray]:
    """Correct with a beam given as a FITS image, regridded to the image. This is the procedure for Apertif DR1."""
    from reproject import reproject_interp

    img = image if isinstance(image, RadioImage) else read_image(image)
    pb = beam if isinstance(beam, RadioImage) else read_image(beam)
    if pb.is_cube:
        raise InvalidDataError("The beam file is a cube; choose the plane that matches the image frequency first.")
    r, foot = reproject_interp((np.asarray(pb.data, float), pb.wcs), img.wcs, shape_out=img.data.shape[-2:], order="bilinear")
    return correct(img, np.where(foot > 0, np.nan_to_num(r), 0.0), cutoff)
