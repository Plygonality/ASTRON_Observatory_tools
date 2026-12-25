"""Quick-look imaging in pure Python and C++, with ducc0's w-gridder (Arras et al. 2021, A&A 646, A58).

For inspection, tests and machines without WSClean. It handles Stokes I, natural, uniform and Briggs weighting and Högbom
CLEAN with major cycles. Memory use is one block of visibilities plus a few images. It has no multiscale CLEAN, no spectral
fitting across the band and no primary beam: use :mod:`achird_radio.imaging.wsclean` for science images.
"""

from __future__ import annotations

import os
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits

from achird_radio import _kernels
from achird_radio.core import ms as msio
from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, RadioImage, gaussian_kernel, make_wcs


def grid_image(uvw: np.ndarray, freq: np.ndarray, vis: np.ndarray, weight: np.ndarray, npix: int, cell_arcsec: float,
               accuracy: float = 1e-6, threads: int | None = None) -> np.ndarray:
    """Adjoint transform ``Σ w Re[V exp(-2πi(ul + vm + w(n-1)))]``, shape (y, x) with north up and east left; not normalised."""
    from ducc0.wgridder import vis2dirty

    cell = cell_arcsec * U.ARCSEC
    v = np.asarray(vis, np.complex128 if accuracy < 2e-5 else np.complex64)
    # ducc0 predicts with exp(-2πi(ul + vm - w(n-1))), so v changes sign to follow the Measurement Set. u keeps its sign,
    # because the first image axis runs along -l: east is left. Flipping the image instead would misplace one column.
    img = vis2dirty(uvw=np.asarray(uvw, float) * [1, -1, 1], freq=np.asarray(freq, float), vis=v, wgt=np.asarray(weight, v.real.dtype),
                    npix_x=npix, npix_y=npix, pixsize_x=cell, pixsize_y=cell, epsilon=accuracy, do_wgridding=True, divide_by_n=False,
                    nthreads=threads or os.cpu_count() or 1)
    return img.T


def degrid(image: np.ndarray, uvw: np.ndarray, freq: np.ndarray, cell_arcsec: float, accuracy: float = 1e-6, threads: int | None = None) -> np.ndarray:
    """Predict visibilities from an image in Jy/pixel. This is the exact adjoint of :func:`grid_image`."""
    from ducc0.wgridder import dirty2vis

    cell = cell_arcsec * U.ARCSEC
    return dirty2vis(uvw=np.asarray(uvw, float) * [1, -1, 1], freq=np.asarray(freq, float), dirty=np.ascontiguousarray(np.asarray(image, float).T),
                     pixsize_x=cell, pixsize_y=cell, epsilon=accuracy, do_wgridding=True, divide_by_n=False, nthreads=threads or os.cpu_count() or 1)


def _uv_cell(uvw: np.ndarray, freq: np.ndarray, npix: int, cell_arcsec: float) -> np.ndarray:
    """Index of each sample on the half-plane uv grid of the image; -1 when it falls outside."""
    du = 1.0 / (npix * cell_arcsec * U.ARCSEC)
    s = freq / U.C / du
    u, v = np.rint(uvw[:, 0:1] * s).astype(np.int64), np.rint(uvw[:, 1:2] * s).astype(np.int64)
    neg = (v < 0) | ((v == 0) & (u < 0))
    u, v = np.where(neg, -u, u), np.where(neg, -v, v)
    h = npix // 2
    return np.where((np.abs(u) < h) & (v < h), v * npix + u + h, -1)


@dataclass
class QuickImage:
    dirty: RadioImage
    psf: np.ndarray
    restored: RadioImage | None
    model: np.ndarray | None  # Jy/pixel
    residual: np.ndarray | None
    sum_weight: float
    iterations: int = 0


def fit_beam(psf: np.ndarray, cell_arcsec: float) -> Beam:
    """Fit a Gaussian to the main lobe of a PSF with north up and east left.

    The fit uses the pixels above 35 % of the peak, so it follows the half-power contour. Other programs use other regions. WSClean's fit reaches
    further out and gave a major axis 17 % larger for uniform and Briggs 0 weighting in the test array. For natural weighting, where the main lobe is
    not Gaussian, no single beam describes the lobe and the fits differ by more. Integrated fluxes of extended emission inherit that difference.
    """
    from scipy.ndimage import label
    from scipy.optimize import least_squares

    n = psf.shape[0]
    lab, _ = label(psf > 0.35 * psf.max())
    core = lab == lab[n // 2, n // 2]
    y, x = np.nonzero(core)
    if len(x) < 6:
        raise InvalidDataError("The beam covers fewer than 6 pixels; use a smaller pixel scale.")
    e, no = -(x - n // 2) * cell_arcsec, (y - n // 2) * cell_arcsec
    z = psf[core] / psf.max()
    r2 = max((core.sum() / np.pi) * cell_arcsec**2, cell_arcsec**2)

    def model(p):
        return np.exp(-(p[0] ** 2 * e**2 + 2 * p[0] * p[1] * e * no + (p[1] ** 2 + p[2] ** 2) * no**2)) - z

    p = least_squares(model, [1 / np.sqrt(r2), 0.0, 1 / np.sqrt(r2)]).x
    inv = 2 * np.array([[p[0] ** 2, p[0] * p[1]], [p[0] * p[1], p[1] ** 2 + p[2] ** 2]])
    return Beam.from_covariance(np.linalg.inv(inv))


def image_ms(path: str | Path | Sequence[str | Path], npix: int = 1024, cell_arcsec: float = 6.0, column: str = "DATA", weighting: str = "briggs", robust: float = 0.0,
             niter: int = 0, gain: float = 0.1, threshold_sigma: float = 3.0, mask: np.ndarray | None = None, spw: int = 0, field: int = 0,
             max_bytes: float | None = None, accuracy: float = 1e-5, threads: int | None = None, major_cycles: int = 8) -> QuickImage:
    """Image Stokes I from one or more Measurement Sets with the same phase centre, such as the bands of one observation.

    With ``niter > 0`` the image is cleaned in major cycles, as in WSClean: Högbom CLEAN finds components down to a fifth of the highest residual, and these are then subtracted from the visibilities. That matters in wide
    fields, where the w-term changes the PSF with position, so that subtracting one PSF in the image leaves residuals of about 1 % of the source.
    """
    if npix < 64 or npix % 2:
        raise InvalidDataError("npix must be an even number of at least 64.")
    if weighting not in ("natural", "uniform", "briggs"):
        raise InvalidDataError("weighting must be natural, uniform or briggs.")
    paths = [Path(p) for p in ([path] if isinstance(path, (str, Path)) else path)]
    if not paths:
        raise InvalidDataError("No Measurement Set was given.")
    metas = [msio.info(p) for p in paths]
    pars = []
    for p, meta in zip(paths, metas):
        pars.append([i for i, c in enumerate(meta.corr) if c in ("XX", "YY", "RR", "LL", "I")])
        if not pars[-1]:
            raise InvalidDataError(f"{p} has no correlations that form Stokes I: {meta.corr}.")
        if not np.allclose(meta.phase_center[field], metas[0].phase_center[field], atol=1e-6):
            raise InvalidDataError(f"{p} has another phase centre than {paths[0]}. Image them separately and make a mosaic.")
    meta = metas[0]
    ra, dec = meta.phase_center[field]
    freqs = [m.freq[spw] for m in metas]

    def blocks():
        for p, par, freq in zip(paths, pars, freqs):
            for b in msio.iter_blocks(p, column, spw, field, max_bytes):
                g = b.good_weight[..., par]
                ok = (g > 0).all(-1)  # Stokes I needs both parallel hands
                v = np.where(ok, np.nan_to_num(b.vis[..., par]).mean(-1), 0)
                var = np.where(ok, (1 / np.where(g > 0, g, 1)).sum(-1) / len(par) ** 2, np.inf)
                yield b.uvw, freq, v, np.where(ok, 1 / var, 0.0)

    dens = None
    if weighting != "natural":
        dens = np.zeros(npix * npix)
        tot = 0.0
        for uvw, freq, _, w in blocks():
            k = _uv_cell(uvw, freq, npix, cell_arcsec)
            ok = k >= 0
            dens += np.bincount(k[ok], w[ok], minlength=npix * npix)
            tot += w.sum()
        # Briggs: w / (1 + D f²), with f² = (5·10^-R)² / (Σ D² / Σ w); uniform: w / D
        f2 = (5 * 10**-robust) ** 2 / (np.sum(dens**2) / tot) if weighting == "briggs" and tot > 0 else None

    def weighted():
        for uvw, freq, v, w in blocks():
            if dens is not None:
                k = _uv_cell(uvw, freq, npix, cell_arcsec)
                d = np.where(k >= 0, dens[np.maximum(k, 0)], 0)
                w = np.where(k < 0, 0, w / (1 + d * f2) if f2 is not None else w / np.where(d > 0, d, 1))
            yield uvw, freq, v, w

    big = 2 * npix if niter else npix  # a full-size CLEAN subtraction needs a PSF twice the image size
    dirty, psf, sw = np.zeros((npix, npix)), np.zeros((big, big)), 0.0
    for uvw, freq, v, w in weighted():
        dirty += grid_image(uvw, freq, v, w, npix, cell_arcsec, accuracy, threads)
        psf += grid_image(uvw, freq, np.ones_like(v), w, big, cell_arcsec, accuracy, threads)
        sw += w.sum()
    if sw <= 0:
        raise InvalidDataError(f"{paths[0]}: all data are flagged or have zero weight.")
    dirty /= sw
    psf /= sw
    peak = psf[big // 2, big // 2]
    if abs(peak - 1) > 1e-3:
        raise InvalidDataError(f"The PSF peak is {peak:.5f} instead of 1; the gridding accuracy is too low for these data.")
    c = big // 2
    beam = fit_beam(psf[c - npix // 2:c + npix // 2, c - npix // 2:c + npix // 2], cell_arcsec)
    h = fits.Header()
    if any(m.synthetic for m in metas):
        h["SYNTHET"] = (True, "synthetic data, not an observation")
    h["TELESCOP"] = meta.telescope[:60]
    allf = np.concatenate(freqs)
    base = RadioImage(dirty, make_wcs(ra, dec, npix, cell_arcsec), h, beam, np.array([allf.mean()]), "Jy/beam", "I", paths[0],
                      meta={"bandwidth": float(np.ptp(allf))})
    if niter <= 0:
        return QuickImage(base, psf, None, None, None, float(sw))
    m = np.ones((npix, npix), np.uint8) if mask is None else np.asarray(mask, np.uint8)
    # The threshold follows the residual noise, which falls as sources are removed.
    resid, model, done = dirty.copy(), np.zeros_like(dirty), 0
    for cycle in range(max(1, major_cycles)):
        limit = threshold_sigma * 1.4826 * np.median(np.abs(resid - np.median(resid)))
        top = np.abs(resid[m > 0]).max() if m.any() else 0.0
        if top <= limit or done >= niter:
            break
        # The last cycle goes down to the threshold
        comp, resid, it = _kernels.hogbom(resid, psf, m, gain, limit if cycle == major_cycles - 1 else max(limit, 0.2 * top), niter - done)
        model += comp
        done += it
        if major_cycles > 0:
            resid = np.zeros_like(dirty)
            for uvw, freq, v, w in weighted():
                resid += grid_image(uvw, freq, v - degrid(model, uvw, freq, cell_arcsec, accuracy, threads), w, npix, cell_arcsec, accuracy, threads)
            resid /= sw
    from scipy.signal import fftconvolve

    restored = fftconvolve(model, gaussian_kernel(beam.covariance(), base.wcs), mode="same") + resid
    return QuickImage(base, psf, base.replace(data=restored), model, resid, float(sw), done)
