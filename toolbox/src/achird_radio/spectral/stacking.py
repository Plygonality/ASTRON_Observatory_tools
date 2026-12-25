"""Stacking of spectra and images to detect a population below the noise of a single source."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import RadioImage


@dataclass
class Stack:
    x: np.ndarray | None  # velocity axis for spectra
    mean: np.ndarray
    error: np.ndarray  # from bootstrapping the sample: includes the spread between sources
    noise: np.ndarray  # expected from the noise alone
    control: np.ndarray  # stack at random velocities or positions; must agree with zero
    n: int


def _boot(d: np.ndarray, w: np.ndarray, n_boot: int, rng: np.random.Generator) -> np.ndarray:
    n = len(d)
    out = []
    for _ in range(n_boot):
        k = np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
        ww = w * k.reshape(-1, *[1] * (d.ndim - 1))
        with np.errstate(invalid="ignore", divide="ignore"):
            out.append((ww * d).sum(0) / ww.sum(0))
    return np.nanstd(out, axis=0, ddof=1)


def stack_spectra(velocity: Sequence[np.ndarray], flux: Sequence[np.ndarray], rms: Sequence[float], v_sys: Sequence[float], half_width: float = 1000.0, dv: float | None = None,
                  weights: Sequence[float] | None = None, n_boot: int = 500, seed: int = 0) -> Stack:
    """Weighted mean of spectra after shifting each by its systemic velocity (km/s).

    The default weights are ``1/rms²``. To stack luminosities or HI masses, scale ``flux`` and ``rms`` by the distance squared first. Redshift errors smear the line; compare the width of the stack with them. Each spectrum is
    averaged into the new channels, never interpolated to finer ones, so the noise stays as independent as it was.
    """
    n = len(flux)
    if not (len(velocity) == len(rms) == len(v_sys) == n) or n < 2:
        raise InvalidDataError("Stacking needs two or more spectra with matching velocities, noise values and systemic velocities.")
    native = max(float(np.median(np.abs(np.diff(v)))) for v in velocity)
    dv = dv or native
    if dv < 0.999 * native:
        raise InvalidDataError(f"The channel width of the stack ({dv:g} km/s) is smaller than that of a spectrum ({native:g} km/s).")
    m = int(half_width // dv)
    x = np.arange(-m, m + 1) * dv
    w0 = 1 / np.asarray(rms, float) ** 2 if weights is None else np.asarray(weights, float)
    rng = np.random.default_rng(seed)

    def shift(offset: np.ndarray):
        d, w, s2 = np.zeros((n, len(x))), np.zeros((n, len(x))), np.zeros((n, len(x)))
        for i in range(n):
            k = np.round((np.asarray(velocity[i], float) - v_sys[i] - offset[i]) / dv).astype(int) + m
            f = np.asarray(flux[i], float)
            ok = (k >= 0) & (k < len(x)) & np.isfinite(f)
            cnt = np.bincount(k[ok], minlength=len(x))
            tot = np.bincount(k[ok], f[ok], minlength=len(x))
            has = cnt > 0
            d[i, has] = tot[has] / cnt[has]
            w[i, has] = w0[i] * cnt[has]
            s2[i, has] = float(rms[i]) ** 2 / cnt[has]
        return d, w, s2

    d, w, s2 = shift(np.zeros(n))
    with np.errstate(invalid="ignore", divide="ignore"):
        mean, noise = (w * d).sum(0) / w.sum(0), np.sqrt((w**2 * s2).sum(0)) / w.sum(0)
        # the control uses offsets of at least a quarter of the window, so the real line is moved away from zero
        off = rng.uniform(0.25, 0.75, n) * 2 * half_width * rng.choice([-1, 1], n)
        dc, wc, _ = shift(off)
        control = (wc * dc).sum(0) / wc.sum(0)
    return Stack(x, mean, _boot(d, w, n_boot, rng), noise, control, n)


def stack_images(img: RadioImage, ra: Sequence[float], dec: Sequence[float], half_size: int = 15, method: str = "median", rms: np.ndarray | None = None, n_boot: int = 200, seed: int = 0) -> Stack:
    """Stack cutouts at given positions, with bootstrap errors and a control stack at positions shifted by a few cutout widths.

    The median resists bright neighbours. For sources below the noise it approaches the mean of the population, not its median (White et al. 2007). Cutouts are centred to the
    nearest pixel, which lowers the peak by up to a few per cent when the beam covers only a few pixels.
    """
    if method not in ("median", "mean"):
        raise InvalidDataError("method must be median or mean.")
    if img.is_cube:
        raise InvalidDataError("Stack one plane at a time.")
    rng = np.random.default_rng(seed)
    x, y = (np.round(np.asarray(v, float)).astype(int) for v in img.wcs.world_to_pixel_values(np.asarray(ra, float), np.asarray(dec, float)))
    data = np.asarray(img.data, float)
    ny, nx = data.shape
    h = half_size

    def cut(xx: np.ndarray, yy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        ok = (xx >= h) & (yy >= h) & (xx < nx - h) & (yy < ny - h)
        c = np.array([data[j - h:j + h + 1, i - h:i + h + 1] for i, j in zip(xx[ok], yy[ok])]).reshape(-1, 2 * h + 1, 2 * h + 1)
        w = np.ones(len(c)) if rms is None else 1 / rms[yy[ok], xx[ok]] ** 2
        good = np.isfinite(c).all((1, 2)) & np.isfinite(w)
        return c[good], w[good]

    def combine(c: np.ndarray, w: np.ndarray) -> np.ndarray:
        return np.median(c, 0) if method == "median" else np.average(c, 0, w)

    c, w = cut(x, y)
    if len(c) < 2:
        raise InvalidDataError("Fewer than two cutouts lie completely inside the image.")
    boot = []
    for _ in range(n_boot):
        k = rng.integers(0, len(c), len(c))
        boot.append(combine(c[k], w[k]))
    ang, dist = rng.uniform(0, 2 * np.pi, len(x)), rng.uniform(3, 6, len(x)) * h
    cc, wc = cut(x + np.round(dist * np.cos(ang)).astype(int), y + np.round(dist * np.sin(ang)).astype(int))
    control = combine(cc, wc) if len(cc) > 1 else np.full(c.shape[1:], np.nan)
    from achird_radio.imaging.mosaic import robust_rms

    noise = np.full(c.shape[1:], robust_rms(data) * (np.sqrt(np.pi / 2) if method == "median" else 1) / np.sqrt(len(c)))
    return Stack(None, combine(c, w), np.std(boot, 0, ddof=1), noise, control, len(c))
