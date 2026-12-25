"""Synthetic images and cubes with beam-correlated noise, for tests, examples and the synthetic mode of the workflows. Everything made here is marked as synthetic."""

from __future__ import annotations

import numpy as np
from astropy.io import fits

from achird_radio.core.image import Beam, RadioImage, gaussian_kernel, make_wcs


def noise_image(ra: float, dec: float, npix: int, cell_arcsec: float, beam: Beam, sigma: float, freq_hz: float | np.ndarray = 144e6, seed: int = 0, projection: str = "SIN") -> RadioImage:
    """Gaussian noise with rms ``sigma`` (Jy/beam) and the correlation of the beam. A frequency array gives a cube with independent channels."""
    from scipy.signal import fftconvolve

    freq = np.atleast_1d(np.asarray(freq_hz, float))
    w = make_wcs(ra, dec, npix, cell_arcsec, projection)
    k = gaussian_kernel(beam.covariance() / 2, w)  # noise of an ideal map: the kernel's autocorrelation is the beam
    k = k / np.sqrt((k**2).sum()) * sigma
    pad = k.shape[0] // 2
    rng = np.random.default_rng(seed)
    out = np.empty((len(freq), npix, npix), np.float32)
    for i in range(len(freq)):
        out[i] = fftconvolve(rng.normal(size=(npix + 2 * pad, npix + 2 * pad)), k, mode="same")[pad:pad + npix, pad:pad + npix]
    h = fits.Header()
    h["SYNTHET"] = (True, "synthetic data, not an observation")
    return RadioImage(out if np.ndim(freq_hz) else out[0], w, h, beam, freq, "Jy/beam")


def convolve(model_jy_pixel: np.ndarray, img: RadioImage) -> np.ndarray:
    """Convolve a model in Jy/pixel (2-D or channel by channel) with the beam of an image; the result is in Jy/beam."""
    from scipy.signal import fftconvolve

    k = gaussian_kernel(img.require_beam().covariance(), img.wcs)
    k = k / k.max()
    m = np.asarray(model_jy_pixel, float)
    return fftconvolve(m, k if m.ndim == 2 else k[None], mode="same", axes=(-2, -1))


def rotating_disc(img: RadioImage, velocity_kms: np.ndarray, flux_jy_kms: float, scale_arcsec: float, v_rot: float, v_sys: float, inclination_deg: float, pa_deg: float, dispersion_kms: float = 10.0, turnover_arcsec: float = 10.0) -> np.ndarray:
    """Line cube (Jy/beam) of a thin exponential disc with a rotation curve ``v_rot·(2/π)·atan(r/turnover)``. ``pa_deg`` is the position angle of the receding side."""
    ny, nx = img.data.shape[-2:]
    cell = img.pixel_scale[0]
    y, x = (np.mgrid[:ny, :nx] - np.array([(ny - 1) / 2, (nx - 1) / 2])[:, None, None]) * cell
    east, north = -x, y
    p, i = np.radians(pa_deg), np.radians(inclination_deg)
    major, minor = east * np.sin(p) + north * np.cos(p), (east * np.cos(p) - north * np.sin(p)) / np.cos(i)
    r = np.hypot(major, minor)
    v = v_sys + v_rot * 2 / np.pi * np.arctan(r / turnover_arcsec) * np.divide(major, r, out=np.zeros_like(r), where=r > 0) * np.sin(i)
    s = np.exp(-r / scale_arcsec)
    s *= flux_jy_kms / s.sum()
    prof = np.exp(-0.5 * ((np.asarray(velocity_kms)[:, None, None] - v) / dispersion_kms) ** 2) / (dispersion_kms * np.sqrt(2 * np.pi))
    return convolve(s * prof, img)
