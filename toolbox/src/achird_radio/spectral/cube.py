"""Operations on spectral cubes that may be larger than memory.

A cube is a :class:`~achird_radio.core.image.RadioImage` with shape (channel, y, x), memory-mapped from its file. Functions work on blocks of rows, so
memory use is set by the block size and not by the cube. For interactive work, :func:`to_spectral_cube` and :func:`to_dask` open the same file in
those packages.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError, need
from achird_radio.core.image import Beam, RadioImage, common_beam, convolve_to_beam, read_image, write_planes
from achird_radio.core.parallel import plan_chunks, pmap
from achird_radio.imaging.mosaic import robust_rms


def _cube(c: RadioImage) -> RadioImage:
    if not c.is_cube:
        raise InvalidDataError("This needs a cube with at least two channels.")
    return c


def velocity(cube: RadioImage, rest_hz: float = U.HI_REST_HZ, convention: str = "radio") -> np.ndarray:
    """Channel velocities in km/s, in the spectral frame of the file (header SPECSYS). No frame conversion is done."""
    if cube.freq is None:
        raise InvalidDataError("The cube has no spectral axis.")
    return U.freq_to_velocity(cube.freq, rest_hz, convention) / 1e3


def channel_widths(x: np.ndarray) -> np.ndarray:
    """Positive width of each channel of an axis that need not be evenly spaced."""
    if len(x) < 2:
        raise InvalidDataError("The channel width needs at least two channels.")
    return np.abs(np.gradient(np.asarray(x, float)))


def channel_rms(cube: RadioImage, workers: int | None = None) -> np.ndarray:
    """Noise per channel, insensitive to emission that fills less than about a third of the field. NaN for blank channels."""
    c = _cube(cube)

    def one(i: int) -> float:
        d = np.asarray(c.data[i], float)
        return robust_rms(d) if np.isfinite(d).sum() > 10 else np.nan

    return np.array(pmap(one, range(c.data.shape[0]), workers=workers))


@dataclass(frozen=True)
class NoiseModel:
    """Noise of a cube as the product of a level per channel and a pattern on the sky.

    A cube that was corrected for the primary beam is several times noisier at its edge than in the middle. With one noise value per channel, that noise looks like emission.
    """

    channel: np.ndarray  # level per channel, in the unit of the cube
    pattern: np.ndarray | None = None  # (y, x), median 1; NaN where the cube has too few valid channels. None: the same everywhere

    def at(self, channels: slice = slice(None), rows: slice = slice(None)) -> np.ndarray:
        """Noise for a block of the cube, in a shape that broadcasts to (channels, rows, x)."""
        n = self.channel[channels][:, None, None]
        return n if self.pattern is None else n * self.pattern[rows][None]


def noise_model(cube: RadioImage, smooth_beams: float | None = None, min_channels: int = 20, max_bytes: float | None = None) -> NoiseModel:
    """Measure the noise of a cube.

    The pattern comes from the differences between neighbouring channels, in which emission mostly cancels, smoothed over ``smooth_beams`` beams. By default this
    width is just large enough to measure the pattern to about 2 %, and at least one beam. Pixels that are blank in more than half
    of the channels are left out. The level per channel is the robust rms of the cube divided by the pattern. With fewer than ``min_channels`` channels the pattern cannot be measured and
    is taken as uniform.
    """
    from scipy.ndimage import gaussian_filter

    c = _cube(cube)
    nc, ny, nx = c.data.shape
    if nc < min_channels:
        return NoiseModel(channel_rms(c))
    raw = np.full((ny, nx), np.nan)

    def one(sl: slice) -> None:
        d = np.asarray(c.data[:, sl], np.float32)
        good = np.isfinite(d).mean(0) > 0.5
        x = np.abs(np.diff(d, axis=0))
        if good.any():
            raw[sl][good] = np.nanmedian(x[:, good], axis=0) if np.isnan(x[:, good]).any() else np.median(x[:, good], axis=0)

    pmap(one, plan_chunks(ny, 16 * nc * nx, max_bytes=max_bytes, workers=4), workers=4)
    ok = np.isfinite(raw) & (raw > 0)
    if ok.sum() < 10:
        return NoiseModel(channel_rms(c))
    beams = max(1.0, 35 / np.sqrt(nc)) if smooth_beams is None else smooth_beams  # scatter of the pattern: 0.7 / (beams × √channels)
    width = beams * c.require_beam().maj * U.FWHM_TO_SIGMA / np.sqrt(c.pixel_area)
    with np.errstate(divide="ignore", invalid="ignore"):
        # The logarithm, because the noise after correction for a Gaussian primary beam is exp(r^2): smoothing the noise itself would raise it most at the edge
        logs, weight = np.log(np.where(ok, raw, 1.0)), gaussian_filter(ok.astype(float), width)
        fit = _trend(logs, ok, 4 if ok.sum() > 30 * c.pixels_per_beam else 2)  # without it the smoothing flattens the steep rise at the edge, by 7 to 11 % in a small ALMA field
        for _ in range(3):  # smoothing the residuals again removes the bias at the edge, where the kernel sees only the quieter side
            fit += np.where(ok, gaussian_filter(np.where(ok, logs - fit, 0.0), width) / weight, 0.0)
        pattern = np.where(ok, np.exp(fit), np.nan)
    pattern /= np.nanmedian(pattern)

    def level(i: int) -> float:
        d = np.asarray(c.data[i], float) / pattern
        return robust_rms(d) if np.isfinite(d).sum() > 10 else np.nan

    return NoiseModel(np.array(pmap(level, range(nc))), pattern)


def _trend(z: np.ndarray, ok: np.ndarray, degree: int) -> np.ndarray:
    """Polynomial surface through the valid pixels."""
    yy, xx = np.indices(z.shape)
    x, y = (2 * a / max(1, a.max()) - 1 for a in (xx.astype(float), yy.astype(float)))
    terms = [(i, j) for i in range(degree + 1) for j in range(degree + 1 - i)]
    k = np.nonzero(ok.ravel())[0]
    k = k[:: max(1, len(k) // 200_000)]
    A = np.stack([x.ravel()[k] ** i * y.ravel()[k] ** j for i, j in terms], 1)
    g = np.linalg.lstsq(A, z.ravel()[k], rcond=None)[0]
    out = np.zeros(z.shape)
    for (i, j), v in zip(terms, g):
        out += v * x**i * y**j
    return np.where(ok, out, 0.0)


def noise_balance(cube: RadioImage, noise: NoiseModel, channels: np.ndarray | None = None) -> float:
    """Noise in the outer third of the field over that in the inner third, both in units of ``noise``. It is 1 when the noise model is right.

    Only negative values are used. Emission is positive, so this also works when a mask is wrong. ``channels`` selects channels without emission: artefacts around strong emission are negative as well.
    """
    c = _cube(cube)
    seen = np.zeros(c.data.shape[1:], bool)
    square, count = np.zeros(seen.shape), np.zeros(seen.shape)
    for k in range(c.data.shape[0]) if channels is None else np.nonzero(channels)[0]:
        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.asarray(c.data[k], float) / noise.at(slice(k, k + 1))[0]
        seen |= np.isfinite(z)
        neg = np.isfinite(z) & (z < 0)
        square[neg] += z[neg] ** 2
        count += neg
    if not seen.any():
        raise InvalidDataError("The cube has no valid values.")
    yy, xx = np.nonzero(seen)
    r = np.full(seen.shape, np.nan)
    r[seen] = np.hypot(yy - yy.mean(), xx - xx.mean())
    lo, hi = np.nanpercentile(r, [100 / 3, 200 / 3])
    inner, outer = (np.sqrt(square[k].sum() / max(1, count[k].sum())) for k in (r <= lo, r >= hi))
    return float(outer / inner) if inner > 0 else float("nan")


def _noise(cube: RadioImage, rms: np.ndarray | NoiseModel | None, max_bytes: float | None = None) -> NoiseModel:
    if rms is None:
        return noise_model(cube, max_bytes=max_bytes)
    return rms if isinstance(rms, NoiseModel) else NoiseModel(np.asarray(rms, float))


def to_common_beam(cube: RadioImage, target: Beam | None = None, workers: int | None = None) -> RadioImage:
    """Convolve all channels to one beam. Fluxes and moments of a cube whose beam changes with frequency are wrong without this."""
    c = _cube(cube)
    n = c.data.shape[0]
    beams = c.beams or [c.require_beam()] * n
    if len(beams) != n:
        raise InvalidDataError(f"The cube has {n} channels but {len(beams)} beams.")
    ok = [b for b in beams if b is not None]
    if not ok:
        raise InvalidDataError("No channel has a beam.")
    t = target or common_beam(ok)
    head = c.header

    def one(i: int) -> np.ndarray:
        if beams[i] is None:
            return np.full(c.data.shape[1:], np.nan, np.float32)
        return np.asarray(convolve_to_beam(RadioImage(c.data[i], c.wcs, head, beams[i], None, c.unit), t).data, np.float32)

    return c.replace(data=np.stack(pmap(one, range(n), workers=workers)), beam=t, beams=None)


def contsub(cube: RadioImage, line_channels: np.ndarray | slice | None = None, order: int = 1, max_bytes: float | None = None, line_mask: np.ndarray | None = None,
            path: str | Path | None = None) -> tuple[RadioImage, RadioImage]:
    """Fit a polynomial to the line-free channels of every spectrum and subtract it. Returns the line cube and the continuum at the band centre.

    ``line_channels`` marks channels with line emission or absorption, which are left out of the fit; leaving them in removes part of the line. ``line_mask`` does the same per voxel, so that a
    pixel of a rotating galaxy loses only its own line channels; :func:`contsub_auto` makes such a mask. Subtraction in the
    visibilities (CASA ``uvcontsub``) is better for bright off-axis continuum, which the image-plane fit cannot follow. Blank channels are skipped per pixel.

    With ``path`` the line cube goes to that FITS file while it is computed, so that cubes larger than memory work; without it the result is held in memory.
    """
    c = _cube(cube)
    nc = c.data.shape[0]
    line = np.zeros(nc, bool)
    if line_channels is not None:
        line[line_channels] = True
    if (~line).sum() <= order + 1:
        raise InvalidDataError(f"Only {(~line).sum()} line-free channels are left, too few for a fit of order {order}.")
    x = np.linspace(-1, 1, nc)
    A = np.polynomial.legendre.legvander(x, order)
    mid = np.polynomial.legendre.legvander([0.0], order)[0]
    cont, hdul = np.empty(c.data.shape[1:], np.float32), None
    if path is None:
        out = np.empty(c.data.shape, np.float32)
    else:
        if c.path is not None and Path(path).exists() and Path(path).samefile(c.path):
            raise InvalidDataError("The output would overwrite the input cube.")
        write_planes(path, c, (np.zeros(c.data.shape[1:], np.float32) for _ in range(nc)), "continuum subtracted in the image plane")
        hdul = fits.open(path, mode="update", memmap=True)
        out = hdul[0].data.reshape(c.data.shape)

    def one(s: slice) -> None:
        d = np.asarray(c.data[:, s], float)
        shape = d.shape
        d = d.reshape(nc, -1)
        w = np.isfinite(d) & ~line[:, None]
        if line_mask is not None:
            w &= ~np.asarray(line_mask[:, s], bool).reshape(nc, -1)
        z = np.where(np.isfinite(d), d, 0.0)
        pat = w.all(axis=1) | ~w.any(axis=1)
        if pat.all():  # the same channels for every pixel: one projection does all
            g = w.any(axis=1)
            coef = np.linalg.lstsq(A[g], z[g], rcond=None)[0] if g.sum() > order else np.full((order + 1, d.shape[1]), np.nan)
        else:
            M = np.einsum("cp,ci,cj->pij", w.astype(float), A, A)
            bad = w.sum(0) <= order + 1
            M[bad] = np.eye(order + 1)
            coef = np.linalg.solve(M, np.einsum("ci,cp,cp->pi", A, w.astype(float), z)[..., None])[..., 0].T
            coef[:, bad] = np.nan
        out[:, s] = (d - A @ coef).reshape(shape)
        cont[s] = (mid @ coef).reshape(shape[1:])

    pmap(one, plan_chunks(c.data.shape[1], 8 * 6 * nc * c.data.shape[2], max_bytes=max_bytes, workers=4), workers=4)
    if hdul is not None:
        del out
        hdul.close()
    return c.replace(data=out) if path is None else read_image(path), c.replace(data=cont, freq=np.array([np.mean(c.freq)]) if c.freq is not None else None, beams=None)


def contsub_auto(cube: RadioImage, order: int = 1, threshold: float = 5.0, n_iter: int = 4, sample: int = 2_000_000) -> tuple[RadioImage, RadioImage, np.ndarray]:
    """Continuum subtraction that finds the line itself. Returns the line cube, the continuum and the voxels that were left out of the fit.

    Starts from the median of every spectrum, which a line in less than half of the channels hardly moves, then alternates between :func:`source_mask` and a fit without the masked voxels, until the mask changes by less
    than 1 %. The mask is widened by two channels and half a beam, because faint line wings in the fit would lower the line. Growing the mask
    down to 2.5σ instead would remove positive noise from the fit, which lowers the continuum, which makes the mask larger again: in a test the line flux rose to 1.14 times the truth that way. Works in memory.
    """
    from scipy.ndimage import binary_dilation

    c = _cube(cube)
    first = np.empty(c.data.shape, np.float32)

    def subtract_median(k: slice) -> None:
        d = np.asarray(c.data[:, k], np.float32)
        with np.errstate(invalid="ignore"):
            first[:, k] = d - (np.median(d, 0) if np.isfinite(d).all() else np.nanmedian(d, 0))

    pmap(subtract_median, plan_chunks(c.data.shape[1], 12 * c.data.shape[0] * c.data.shape[2], max_bytes=256e6, workers=4), workers=4)
    line = c.replace(data=first)
    r = max(1, int(round(0.5 * c.require_beam().maj / np.sqrt(c.pixel_area))))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disc = (np.hypot(yy, xx) <= r)[None]
    old, cont = None, None
    for _ in range(n_iter):
        m = source_mask(line, threshold, reliability=1.5, grow=0.8 * threshold, sample=sample)[1]
        m = binary_dilation(binary_dilation(m, disc), np.ones((5, 1, 1), bool)) if m.any() else m
        line, cont = contsub(c, None, order, line_mask=m)
        if old is not None and np.logical_xor(m, old).sum() <= 0.01 * max(1, m.sum()):
            break
        old = m
    # Bright emission has negative artefacts around it that no mask catches. In the fit they shift the continuum, so leave out whole channels when enough others remain on both sides
    line_channels = m.any((1, 2))
    k = np.nonzero(~line_channels)[0]
    if line_channels.any() and len(k) >= 0.5 * len(m) and min((k < np.argmax(line_channels)).sum(), (k > len(m) - 1 - np.argmax(line_channels[::-1])).sum()) >= 0.1 * len(m):
        m = np.broadcast_to(line_channels[:, None, None], m.shape).copy()
        line, cont = contsub(c, None, order, line_mask=m)
    return line, cont, m


def source_mask(cube: RadioImage, threshold: float = 4.0, spatial: tuple[float, ...] = (0.0, 1.0, 2.0), spectral: tuple[int, ...] = (1, 3, 7), rms: np.ndarray | NoiseModel | None = None,
                min_voxels: int | None = None, grow: float = 2.5, reliability: float = 0.0, sample: int = 2_000_000) -> tuple[np.ndarray, np.ndarray]:
    """Mask emission by smoothing at several scales and clipping, the approach of SoFiA (Serra et al. 2015).

    ``spatial`` holds Gaussian kernels in units of the beam and ``spectral`` boxcar widths in channels. Regions above ``threshold`` σ at any scale are kept, grown down to
    ``grow`` σ, and dropped when smaller than ``min_voxels`` (default: one beam area times two channels). With ``reliability`` above zero, regions whose peak S/N does not exceed that
    of the strongest region found in the negative cube, scaled by this factor, are dropped as well. Returns the labels (0 = no source) and a
    mask that can be used for moments. ``rms`` is a :class:`NoiseModel` or one value per channel; by default :func:`noise_model` measures it. ``sample`` is the number of voxels that set the noise at each scale. Works in memory; cut out sub-cubes first when the cube is large.
    """
    from scipy.ndimage import gaussian_filter, label, uniform_filter1d

    c = _cube(cube)
    beam, ppb = c.require_beam(), c.pixels_per_beam
    noise = _noise(c, rms)
    nc, ny, nx = c.data.shape
    z = np.empty((nc, ny, nx), np.float32)
    channels = plan_chunks(nc, 8 * ny * nx, max_bytes=256e6, workers=4)
    rows = plan_chunks(ny, 12 * nc * nx, max_bytes=256e6, workers=4)

    def scale(out: np.ndarray, k: slice) -> None:
        with np.errstate(divide="ignore", invalid="ignore"):
            out[k] = np.nan_to_num(np.asarray(c.data[k], np.float32) / noise.at(k).astype(np.float32), posinf=0.0, neginf=0.0)

    pmap(partial(scale, z), channels, workers=4)
    sig = beam.maj * U.FWHM_TO_SIGMA / np.sqrt(c.pixel_area)
    # The noise at each scale comes from about ``sample`` voxels: two million give 0.1 %, 300 000 give 0.2 %
    step = max(1, int(np.sqrt(z.size / sample)))
    sub = (slice(None), slice(step // 2, None, step), slice(step // 2, None, step))
    valid = z[sub] != 0  # blank voxels are zero here; counting them would make the noise level too low
    best = np.full(z.shape, -np.inf, np.float32)
    worst = np.full(z.shape, np.inf, np.float32) if reliability > 0 else None

    def smooth(x: np.ndarray, width: int) -> np.ndarray:
        return uniform_filter1d(x, width, axis=0, mode="constant") if width > 1 else x

    def update(a: np.ndarray, high: np.ndarray, low: np.ndarray | None, width: int, level: np.float32, k: slice) -> None:
        x = smooth(a[:, k], width) / level
        np.maximum(high[:, k], x, out=high[:, k])
        if low is not None:
            np.minimum(low[:, k], x, out=low[:, k])

    def blur(x: np.ndarray, out: np.ndarray, width: float, k: slice) -> None:
        gaussian_filter(x[k], (0, width, width), output=out[k])

    for sp in spatial:
        a = np.empty_like(z) if sp > 0 else z
        if sp > 0:
            pmap(partial(blur, z, a, sp * sig), channels, workers=4)
        for sv in spectral:
            level = np.float32(robust_rms(smooth(a[sub], sv)[valid]))
            if level > 0:
                pmap(partial(update, a, best, worst, sv, level), rows, workers=4)
        del a
    del z
    st = np.ones((3, 3, 3))
    size = min_voxels or int(max(3, 2 * ppb))

    def regions(v: np.ndarray, reach: float) -> tuple[np.ndarray, np.ndarray]:
        """Connected regions above ``grow`` that reach ``reach`` and are large enough, with their peaks."""
        lab, n = label(v > min(grow, reach), st, output=np.int32)
        inside = lab > 0
        index, peak = lab[inside], np.full(n + 1, -np.inf, np.float32)
        np.maximum.at(peak, index, v[inside])
        keep = (peak > reach) & (np.bincount(index, minlength=n + 1) >= size)
        return np.where(keep, np.cumsum(keep), 0).astype(np.int32)[lab], peak[keep]

    lab, peak = regions(best, threshold)
    del best
    if worst is not None and len(peak):
        neg = regions(np.negative(worst, out=worst), min(grow, threshold))[1]  # also below the threshold, or a cube without strong negative peaks would not be filtered
        if len(neg):
            keep = np.r_[False, peak > reliability * neg.max()]
            lab = np.where(keep, np.cumsum(keep), 0).astype(np.int32)[lab]
    return lab, lab > 0


@dataclass
class Moments:
    m0: RadioImage  # integrated intensity, <unit> km/s
    m1: RadioImage  # mean velocity, km/s
    m2: RadioImage  # velocity dispersion (1 sigma), km/s
    e0: np.ndarray
    e1: np.ndarray
    e2: np.ndarray
    n_channels: np.ndarray

    def write(self, prefix: str | Path) -> list[Path]:
        out = []
        for k in ("m0", "m1", "m2"):
            img = getattr(self, k)
            out += [img.write(f"{prefix}_{k}.fits"), img.replace(data=getattr(self, "e" + k[1])).write(f"{prefix}_{k}_error.fits")]
        return out


def moments(cube: RadioImage, rest_hz: float = U.HI_REST_HZ, mask: np.ndarray | None = None, rms: np.ndarray | NoiseModel | None = None, convention: str = "radio", min_snr: float = 3.0,
            noise_correlation: float = 1.0, max_bytes: float | None = None) -> Moments:
    """Moments 0, 1 and 2 with 1σ errors, from the channels selected by ``mask``.

    ``noise_correlation`` is the number of neighbouring channels that share noise: 1 when they are independent, about 2 after Hanning smoothing without dropping channels. Moment 1 and 2 are given
    where moment 0 exceeds ``min_snr`` σ. The errors are for noise only. A mask made from the same data favours positive noise peaks and biases moment 0 upwards by an
    amount that these errors do not contain. Without a mask, moment 2 is dominated by noise in empty channels.
    """
    c = _cube(cube)
    v = velocity(c, rest_hz, convention)
    dv = channel_widths(v)
    noise = _noise(c, rms, max_bytes)
    shape = c.data.shape[1:]
    out = {k: np.full(shape, np.nan) for k in ("m0", "m1", "m2", "e0", "e1", "e2", "n")}

    def one(sl: slice) -> None:
        d = np.asarray(c.data[:, sl], float)
        s = noise.at(rows=sl)
        m = np.isfinite(d) & np.isfinite(s)
        if mask is not None:
            m &= mask[:, sl]
        w = np.where(m, d, 0.0) * dv[:, None, None]
        e2 = np.where(m, (np.nan_to_num(s) * dv[:, None, None]) ** 2, 0.0) * noise_correlation
        n = m.sum(0)
        with np.errstate(divide="ignore", invalid="ignore"):
            m0, e0 = w.sum(0), np.sqrt(e2.sum(0))
            m1 = np.tensordot(v, w, 1) / m0
            r = v[:, None, None] - m1
            var = (w * r**2).sum(0) / m0
            m2 = np.sqrt(np.where(var > 0, var, np.nan))
            e1 = np.sqrt((e2 * r**2).sum(0)) / np.abs(m0)
            em2 = np.sqrt((e2 * (r**2 - var) ** 2).sum(0)) / np.abs(m0) / (2 * m2)
            weak = ~(m0 > min_snr * e0)
        for k, a in (("m1", m1), ("m2", m2), ("e1", e1), ("e2", em2)):
            out[k][sl] = np.where(weak, np.nan, a)
        out["m0"][sl], out["e0"][sl], out["n"][sl] = np.where(n > 0, m0, np.nan), np.where(n > 0, e0, np.nan), n

    pmap(one, plan_chunks(shape[0], 8 * 8 * len(v) * shape[1], max_bytes=max_bytes, workers=4), workers=4)
    img = {k: c.replace(data=out[k], unit=f"{c.unit} km/s" if k == "m0" else "km/s", freq=None, beams=None) for k in ("m0", "m1", "m2")}
    return Moments(img["m0"], img["m1"], img["m2"], out["e0"], out["e1"], out["e2"], out["n"].astype(int))


def spectrum(cube: RadioImage, region: np.ndarray, rms: np.ndarray | NoiseModel | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Flux density (Jy) per channel in a 2-D or 3-D mask, and its error. The error uses the number of beams in the region."""
    c = _cube(cube)
    ppb = c.pixels_per_beam
    if "beam" not in c.unit.lower():
        raise InvalidDataError(f"The cube is in {c.unit!r}; a flux density needs Jy/beam.")
    noise = _noise(c, rms)
    weight = np.ones(c.data.shape[1:]) if noise.pattern is None else noise.pattern**2
    reg = np.broadcast_to(region, c.data.shape)
    f, n, w = np.zeros((3, len(c.data)))
    for i in range(len(c.data)):
        d = np.asarray(c.data[i], float)
        k = reg[i] & np.isfinite(d) & np.isfinite(weight)
        f[i], n[i], w[i] = np.sum(d[k]) / ppb, k.sum(), np.sum(weight[k])
    # A region smaller than the beam still has the noise of one beam
    beams = np.where(n > 0, np.maximum(n / ppb, 1.0) * w / np.maximum(n, 1), 0.0)
    return f, noise.channel * np.sqrt(beams)


def injection_test(line: RadioImage, noise: NoiseModel, mask: np.ndarray, free: np.ndarray, flux: float, measure: Callable[[RadioImage], float | None], n: int = 20, seed: int = 0) -> np.ndarray:
    """Error of a flux measurement, from repeating it on copies of the emission in the cube's own noise.

    The area to sum is chosen from the same data as the flux, so it contains more positive than negative noise, and formulas give no value for this bias. Each copy has the masked emission, scaled to ``flux`` (Jy km/s), and noise from the ``free``
    channels: runs of neighbouring channels in random order and with random sign, so that noise which neighbouring channels share stays shared. ``measure`` must do everything that was done to the data, and returns the flux or None when it
    finds nothing. Returns measured minus injected flux for each copy that was measured: the mean is the bias, the scatter the error. When a continuum was fitted with few free channels, the noise in them has lost its slow part, and the
    scatter is about 20 % too small; use the larger of this and the formal error. Emission that is too faint for the mask is not in the copies either, so its loss stays unknown.
    """
    c = _cube(line)
    seen = np.nonzero(mask.any(0))
    if not len(seen[0]):
        raise InvalidDataError("The mask is empty.")
    pad = int(np.ceil(4 * c.require_beam().maj / np.sqrt(c.pixel_area)))
    y, x = (slice(max(0, int(a.min()) - pad), min(m, int(a.max()) + pad + 1)) for a, m in zip(seen, c.data.shape[1:]))
    runs = [r for r in np.split(np.nonzero(free)[0], np.nonzero(np.diff(np.nonzero(free)[0]) > 1)[0] + 1) if len(r)]
    longest = max(map(len, runs), default=0)
    if longest < 5:
        raise InvalidDataError(f"The longest range without emission has {longest} channels; at least 5 are needed.")
    d = np.asarray(c.data[:, y, x], np.float32)
    level = noise.channel[:, None, None]  # the pattern stays with the pixels
    size = int(np.clip(longest // 2, 5, max(5, len(d) - int(np.sum(free)))))
    starts = np.concatenate([r[: len(r) - size + 1] for r in runs if len(r) >= size])
    dv = np.abs(channel_widths(velocity(c, float(c.header.get("RESTFRQ") or np.mean(c.freq)))))
    emission = np.where(mask[:, y, x], np.nan_to_num(d), 0.0)
    total = float(np.sum(emission.sum((1, 2)) * dv) / c.pixels_per_beam)
    if not np.isfinite(total) or total <= 0:
        raise InvalidDataError("The masked emission has no positive flux.")
    emission *= flux / total
    rng, out = np.random.default_rng(seed), []
    small = c.replace(wcs=c.wcs[y, x])
    for _ in range(n):
        k = rng.choice(starts, int(np.ceil(len(d) / size)))
        k, sign = (k[:, None] + np.arange(size)).ravel()[: len(d)], np.repeat(rng.choice([-1.0, 1.0], len(k)), size)[: len(d)]
        got = measure(small.replace(data=(d[k] * (sign[:, None, None] * level / level[k]) + emission).astype(np.float32)))
        if got is not None:
            out.append(got - flux)
    return np.array(out)


def single_dish_ratio(total: RadioImage, single_dish: RadioImage, rest_hz: float, velocity_range: tuple[float, float], position: Any) -> tuple[float, float, float]:
    """Compare an integrated map (Jy/beam km/s) with a single-dish cube, which also sees smooth emission that an interferometer misses.

    The map is convolved to the single-dish beam, and both are read at ``position``. Returns the ratio map / single dish, the single-dish value (Jy/beam km/s) and its noise. The single-dish baseline is a line through the channels
    next to ``velocity_range`` (km/s), on each side as wide as half that range.
    """
    from scipy.ndimage import map_coordinates

    s = _cube(single_dish)
    if "jy" not in s.unit.lower():
        raise InvalidDataError(f"The single-dish cube is in {s.unit!r}; Jy/beam is needed.")
    v = velocity(s, rest_hz)
    lo, hi = sorted(velocity_range)
    half, on = (hi - lo) / 2, (v >= lo) & (v <= hi)
    off = ((v >= lo - 1.1 * half) & (v < lo - 0.1 * half)) | ((v > hi + 0.1 * half) & (v <= hi + 1.1 * half))
    if v.min() > lo or v.max() < hi or off.sum() < 10:
        raise InvalidDataError(f"The single-dish cube covers {v.min():.0f} to {v.max():.0f} km/s, too little for a line from {lo:.0f} to {hi:.0f} km/s and a baseline.")
    px, py = (float(a) for a in s.wcs.world_to_pixel(position))
    if not (0 <= px <= s.data.shape[2] - 1 and 0 <= py <= s.data.shape[1] - 1):
        raise InvalidDataError("The single-dish cube does not contain the source.")
    k = np.nonzero(on | off)[0]
    y = np.array([map_coordinates(np.nan_to_num(np.asarray(s.data[i], float)), [[py], [px]], order=1)[0] for i in k])
    x = (v[k] - (lo + hi) / 2) / half
    fit = np.polyfit(x[off[k]], y[off[k]], 1)
    r, dv = y - np.polyval(fit, x), np.abs(channel_widths(v))[k]
    value, noise = float(np.sum((r * dv)[on[k]])), float(np.std(r[off[k]]) * np.median(dv) * np.sqrt(on.sum()))
    m = convolve_to_beam(total.replace(data=np.nan_to_num(np.asarray(total.data, float))), s.require_beam())
    qx, qy = (float(a) for a in m.wcs.world_to_pixel(position))
    mine = float(map_coordinates(np.asarray(m.data, float), [[qy], [qx]], order=1)[0])
    return mine / value, value, noise


def to_dask(path: str | Path, chunks: tuple[int, int, int] | str = "auto"):
    """The cube's data as a dask array, read lazily from the file. Degenerate axes are kept."""
    da = need("dask.array", "cubes", "dask arrays")
    hdu = next(h for h in fits.open(path, memmap=True) if h.header.get("NAXIS", 0) >= 3)
    return da.from_array(hdu.data, chunks=chunks)


def to_spectral_cube(path: str | Path, use_dask: bool = True):
    """Open the file with the ``spectral-cube`` package."""
    return need("spectral_cube", "cubes", "the spectral-cube interface").SpectralCube.read(str(path), use_dask=use_dask)
