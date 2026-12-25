"""Linear mosaics with inverse-variance weights."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, RadioImage, common_beam, convolve_to_beam


def robust_rms(a: np.ndarray, n_iter: int = 5) -> float:
    """Noise from clipped median absolute deviations, insensitive to sources."""
    x = np.asarray(a, float)
    x = x[np.isfinite(x)]
    for _ in range(n_iter):
        med = np.median(x)
        s = 1.4826 * np.median(np.abs(x - med))
        keep = np.abs(x - med) < 4 * s
        if keep.all() or s == 0:
            break
        x = x[keep]
    return float(s)


def mosaic(images: Sequence[RadioImage], responses: Sequence[np.ndarray | None] | None = None, rms: Sequence[float] | None = None,
           beam: Beam | None = None, wcs=None, shape: tuple[int, int] | None = None) -> tuple[RadioImage, RadioImage]:
    """Combine primary-beam corrected images. Returns the mosaic and its noise map.

    ``responses`` are the primary-beam responses the images were divided by. The noise of image k at a pixel is ``rms_k / response_k``
    and the weight is its inverse square, which gives the lowest noise in the mosaic (Sault, Staveley-Smith & Brouw 1996).
    ``rms`` is the noise *before* the correction; by default it is measured on ``image × response``.
    """
    from reproject import reproject_interp
    from reproject.mosaicking import find_optimal_celestial_wcs

    if not images:
        raise InvalidDataError("No images to combine.")
    if any(i.is_cube for i in images):
        raise InvalidDataError("Mosaic cubes one channel at a time.")
    resp = [np.ones(i.data.shape) if r is None else r for i, r in zip(images, responses or [None] * len(images))]
    target = beam or common_beam([i.require_beam() for i in images])
    flat = [convolve_to_beam(i, target) for i in images]
    sig = list(rms) if rms is not None else [robust_rms(i.data * r) for i, r in zip(flat, resp)]
    if wcs is None:
        wcs, shape = find_optimal_celestial_wcs([(i.data.shape, i.wcs) for i in flat])
    if shape is None:
        raise InvalidDataError("Pass shape together with wcs.")
    num, den = np.zeros(shape), np.zeros(shape)
    for i, r, s in zip(flat, resp, sig):
        d, f = reproject_interp((np.asarray(i.data, float), i.wcs), wcs, shape_out=shape, order="bicubic")
        g, _ = reproject_interp((np.nan_to_num(r), i.wcs), wcs, shape_out=shape, order="bilinear")
        w = np.where((f > 0) & np.isfinite(d) & np.isfinite(g) & (g > 0), (g / s) ** 2, 0.0)
        num += w * np.nan_to_num(d)
        den += w
    with np.errstate(divide="ignore", invalid="ignore"):
        data, noise = np.where(den > 0, num / den, np.nan), np.where(den > 0, den**-0.5, np.nan)
    head = images[0].header.copy()
    head["PBCOR"] = True
    freq = None if any(i.freq is None for i in images) else np.array([np.mean([i.require_freq() for i in images])])
    out = RadioImage(data, wcs, head, target, freq, images[0].unit)
    return out, out.replace(data=noise)
