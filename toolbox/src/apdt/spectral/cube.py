"""Operations on spectral cubes that may be larger than memory.

A cube is a :class:`~apdt.core.image.RadioImage` with shape (channel, y, x), memory-mapped from its file. Functions work on blocks of rows, so
memory use is set by the block size and not by the cube. For interactive work, :func:`to_spectral_cube` and :func:`to_dask` open the same file in
those packages.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import partial
from pathlib import Path

import numpy as np
from astropy.io import fits

from apdt.core import units as U
from apdt.core.errors import InvalidDataError, need
from apdt.core.image import Beam, RadioImage, common_beam, convolve_to_beam, read_image, write_planes
from apdt.core.parallel import plan_chunks, pmap
from apdt.imaging.mosaic import robust_rms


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


def contsub_auto(cube: RadioImage, order: int = 1, threshold: float = 5.0, n_iter: int = 4) -> tuple[RadioImage, RadioImage, np.ndarray]:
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
        m = source_mask(line, threshold, reliability=1.5, grow=0.8 * threshold)[1]
        m = binary_dilation(binary_dilation(m, disc), np.ones((5, 1, 1), bool)) if m.any() else m
        line, cont = contsub(c, None, order, line_mask=m)
        if old is not None and np.logical_xor(m, old).sum() <= 0.01 * max(1, m.sum()):
            break
        old = m
    return line, cont, m


def source_mask(cube: RadioImage, threshold: float = 4.0, spatial: tuple[float, ...] = (0.0, 1.0, 2.0), spectral: tuple[int, ...] = (1, 3, 7), rms: np.ndarray | None = None,
                min_voxels: int | None = None, grow: float = 2.5, reliability: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Mask emission by smoothing at several scales and clipping, the approach of SoFiA (Serra et al. 2015).

    ``spatial`` holds Gaussian kernels in units of the beam and ``spectral`` boxcar widths in channels. Regions above ``threshold`` σ at any scale are kept, grown down to
    ``grow`` σ, and dropped when smaller than ``min_voxels`` (default: one beam area times two channels). With ``reliability`` above zero, regions whose peak S/N does not exceed that
    of the strongest region found in the negative cube, scaled by this factor, are dropped as well. Returns the labels (0 = no source) and a
    mask that can be used for moments. Works in memory; cut out sub-cubes first when the cube is large.
    """
    from scipy.ndimage import gaussian_filter, label, uniform_filter1d

    c = _cube(cube)
    beam, ppb = c.require_beam(), c.pixels_per_beam
    s0 = channel_rms(c) if rms is None else np.asarray(rms, float)
    inv = np.where(np.isfinite(s0) & (s0 > 0), 1 / np.where(s0 > 0, s0, 1), 0).astype(np.float32)
    nc, ny, nx = c.data.shape
    z = np.empty((nc, ny, nx), np.float32)
    channels = plan_chunks(nc, 8 * ny * nx, max_bytes=256e6, workers=4)
    rows = plan_chunks(ny, 12 * nc * nx, max_bytes=256e6, workers=4)

    def scale(out: np.ndarray, k: slice) -> None:
        out[k] = np.nan_to_num(np.asarray(c.data[k], np.float32) * inv[k, None, None])

    pmap(partial(scale, z), channels, workers=4)
    sig = beam.maj * U.FWHM_TO_SIGMA / np.sqrt(c.pixel_area)
    # The noise at each scale comes from about two million voxels, which is accurate to 0.1 %
    step = max(1, int(np.sqrt(z.size / 2e6)))
    best = np.full(z.shape, -np.inf, np.float32)
    worst = np.full(z.shape, np.inf, np.float32) if reliability > 0 else None

    def smooth(x: np.ndarray, width: int) -> np.ndarray:
        return uniform_filter1d(x, width, axis=0, mode="constant") if width > 1 else x

    def update(a: np.ndarray, high: np.ndarray, low: np.ndarray | None, width: int, noise: np.float32, k: slice) -> None:
        x = smooth(a[:, k], width) / noise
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
            noise = np.float32(robust_rms(smooth(a[:, step // 2::step, step // 2::step], sv)))
            if noise > 0:
                pmap(partial(update, a, best, worst, sv, noise), rows, workers=4)
        del a
    del z
    st = np.ones((3, 3, 3))
    size = min_voxels or int(max(3, 2 * ppb))

    def regions(v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Connected regions above ``grow`` that reach ``threshold`` and are large enough, with their peaks."""
        lab, n = label(v > min(grow, threshold), st, output=np.int32)
        inside = lab > 0
        index, peak = lab[inside], np.full(n + 1, -np.inf, np.float32)
        np.maximum.at(peak, index, v[inside])
        keep = (peak > threshold) & (np.bincount(index, minlength=n + 1) >= size)
        return np.where(keep, np.cumsum(keep), 0).astype(np.int32)[lab], peak[keep]

    lab, peak = regions(best)
    del best
    if worst is not None and len(peak):
        neg = regions(np.negative(worst, out=worst))[1]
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


def moments(cube: RadioImage, rest_hz: float = U.HI_REST_HZ, mask: np.ndarray | None = None, rms: np.ndarray | None = None, convention: str = "radio", min_snr: float = 3.0,
            noise_correlation: float = 1.0, max_bytes: float | None = None) -> Moments:
    """Moments 0, 1 and 2 with 1σ errors, from the channels selected by ``mask``.

    ``noise_correlation`` is the number of neighbouring channels that share noise: 1 when they are independent, about 2 after Hanning smoothing without dropping channels. Moment 1 and 2 are given
    where moment 0 exceeds ``min_snr`` σ. The errors are for noise only. A mask made from the same data favours positive noise peaks and biases moment 0 upwards by an
    amount that these errors do not contain. Without a mask, moment 2 is dominated by noise in empty channels.
    """
    c = _cube(cube)
    v = velocity(c, rest_hz, convention)
    dv = channel_widths(v)
    s = channel_rms(c) if rms is None else np.asarray(rms, float)
    shape = c.data.shape[1:]
    out = {k: np.full(shape, np.nan) for k in ("m0", "m1", "m2", "e0", "e1", "e2", "n")}

    def one(sl: slice) -> None:
        d = np.asarray(c.data[:, sl], float)
        m = np.isfinite(d) & np.isfinite(s)[:, None, None]
        if mask is not None:
            m &= mask[:, sl]
        w = np.where(m, d, 0.0) * dv[:, None, None]
        e2 = np.where(m, (np.nan_to_num(s) * dv)[:, None, None] ** 2, 0.0) * noise_correlation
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


def spectrum(cube: RadioImage, region: np.ndarray, rms: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Flux density (Jy) per channel in a 2-D or 3-D mask, and its error. The error uses the number of beams in the region."""
    c = _cube(cube)
    ppb = c.pixels_per_beam
    if "beam" not in c.unit.lower():
        raise InvalidDataError(f"The cube is in {c.unit!r}; a flux density needs Jy/beam.")
    s = channel_rms(c) if rms is None else np.asarray(rms, float)
    reg = np.broadcast_to(region, c.data.shape)
    f, n = np.empty(len(s)), np.empty(len(s))
    for i in range(len(s)):
        d = np.asarray(c.data[i], float)[reg[i]]
        f[i], n[i] = np.nansum(d) / ppb, np.isfinite(d).sum()
    return f, s * np.sqrt(np.maximum(n / ppb, np.where(n > 0, 1, 0)))


def to_dask(path: str | Path, chunks: tuple[int, int, int] | str = "auto"):
    """The cube's data as a dask array, read lazily from the file. Degenerate axes are kept."""
    da = need("dask.array", "cubes", "dask arrays")
    hdu = next(h for h in fits.open(path, memmap=True) if h.header.get("NAXIS", 0) >= 3)
    return da.from_array(hdu.data, chunks=chunks)


def to_spectral_cube(path: str | Path, use_dask: bool = True):
    """Open the file with the ``spectral-cube`` package."""
    return need("spectral_cube", "cubes", "the spectral-cube interface").SpectralCube.read(str(path), use_dask=use_dask)
