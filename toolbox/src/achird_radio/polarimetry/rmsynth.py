"""RM synthesis (Burn 1966; Brentjens & de Bruyn 2005) and RM-CLEAN (Heald 2009).

Conventions: ``P = Q + iU = p I exp(2iχ)`` and ``χ(λ²) = χ₀ + φ λ²``. The Faraday spectrum is

    ``F(φ) = Σ w P exp(−2iφ(λ² − λ₀²)) / Σ w``

with λ₀² the weighted mean of λ². The angle of ``F`` at a peak is therefore the angle at λ₀², and the intrinsic angle is ``χ₀ = χ(λ₀²) − φ λ₀²``. Position angles run north through east (IAU). LOFAR's own frame uses
the same sense, but check the sign of U for other telescopes: a flipped U flips the sign of every RM.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits

from achird_radio import _kernels
from achird_radio.core.errors import InvalidDataError, need
from achird_radio.core.image import RadioImage, read_image
from achird_radio.core.parallel import plan_chunks
from achird_radio.core.units import lambda_squared


@dataclass(frozen=True)
class RMSetup:
    """What a set of channels can measure. All values in rad m⁻²."""

    lam2: np.ndarray
    weights: np.ndarray
    lam2_0: float
    fwhm: float  # resolution: measured width of the RM spread function
    phi_max: float  # |φ| at which sensitivity has dropped by half because of rotation within a channel
    max_scale: float  # width of Faraday-thick structure at which sensitivity has dropped by half

    @property
    def lam2_std(self) -> float:
        return float(np.sqrt(np.average((self.lam2 - self.lam2_0) ** 2, weights=self.weights)))

    @property
    def describe(self) -> str:
        return (f"resolution {self.fwhm:.3g} rad/m², range ±{self.phi_max:.3g} rad/m², largest scale {self.max_scale:.3g} rad/m²"
                + (" (smaller than the resolution: Faraday-thick emission is not resolved)" if self.max_scale < self.fwhm else ""))


def setup(freq_hz: np.ndarray, weights: np.ndarray | None = None, channel_width_hz: float | None = None) -> RMSetup:
    f = np.asarray(freq_hz, float)
    if f.ndim != 1 or len(f) < 3:
        raise InvalidDataError("RM synthesis needs at least three channels.")
    w = np.ones(len(f)) if weights is None else np.asarray(weights, float)
    if w.shape != f.shape or np.any(w < 0) or not w.sum() > 0:
        raise InvalidDataError("Weights must be non-negative, one per channel, and not all zero.")
    l2 = lambda_squared(f)
    l0 = float((w * l2).sum() / w.sum())
    width = channel_width_hz or float(np.median(np.abs(np.diff(f))))
    use = w > 0
    dl2 = float(np.max(lambda_squared(f[use] - width / 2) - lambda_squared(f[use] + width / 2)))
    guess = 3.8 / np.ptp(l2[use])
    phi = np.linspace(0, 2 * guess, 4001)
    r = np.abs(np.exp(-2j * np.outer(phi, l2 - l0)) @ w) / w.sum()
    k = int(np.argmax(r < 0.5))
    if k == 0:
        raise InvalidDataError("The RM spread function has no half-power point; the channels do not sample λ² well enough.")
    hw = np.interp(0.5, [r[k], r[k - 1]], [phi[k], phi[k - 1]])
    return RMSetup(l2, w, l0, float(2 * hw), float(np.sqrt(3) / dl2), float(np.pi / l2[use].min()))


def phi_axis(s: RMSetup, phi_max: float | None = None, oversample: float = 5.0) -> np.ndarray:
    """Faraday depths symmetric around zero, with ``oversample`` samples per resolution element."""
    top = phi_max or s.phi_max
    step = s.fwhm / oversample
    n = int(np.ceil(top / step))
    if 2 * n + 1 > 200_000:
        raise InvalidDataError(f"The Faraday axis would have {2 * n + 1} samples; give a smaller phi_max.")
    return np.arange(-n, n + 1) * step


def rmsf(s: RMSetup, phi: np.ndarray) -> np.ndarray:
    """RM spread function on twice the range of ``phi`` (2n−1 samples), as RM-CLEAN needs it."""
    step = float(phi[1] - phi[0])
    p = np.arange(-(len(phi) - 1), len(phi)) * step
    return np.exp(-2j * np.outer(p, s.lam2 - s.lam2_0)) @ s.weights / s.weights.sum()


def synthesize(q: np.ndarray, u: np.ndarray, s: RMSetup, phi: np.ndarray, backend: str = "numpy") -> np.ndarray:
    """Faraday spectra. ``q`` and ``u`` have shape (channel, ...); the result has shape (φ, ...) in the same unit per RMSF beam.

    Blank channels (NaN) must be blank in every spectrum; set their weight to zero. A spectrum with other blanks becomes NaN, because its spread function would differ from the common one.
    ``backend="cupy"`` runs the transform on a GPU in the same precision.
    """
    if backend not in ("numpy", "cupy"):
        raise InvalidDataError("backend must be numpy or cupy.")
    xp = np if backend == "numpy" else need("cupy", purpose="the GPU backend")
    p = np.asarray(q, float) + 1j * np.asarray(u, float)
    if p.shape[0] != len(s.lam2):
        raise InvalidDataError(f"The data have {p.shape[0]} channels; the setup has {len(s.lam2)}.")
    use = s.weights > 0
    p = p[use]
    shape = p.shape[1:]
    p = p.reshape(len(p), -1)
    k = np.exp(-2j * np.outer(phi, s.lam2[use] - s.lam2_0)) * s.weights[use] / s.weights.sum()
    out = xp.asarray(k) @ xp.asarray(p)
    if xp is not np:
        out = xp.asnumpy(out)
    return out.reshape(len(phi), *shape)


@dataclass
class CleanResult:
    fdf: np.ndarray  # restored spectrum: components convolved with a Gaussian of the RMSF's width, plus residuals
    components: np.ndarray
    residual: np.ndarray
    iterations: np.ndarray


def clean(fdf: np.ndarray, s: RMSetup, phi: np.ndarray, threshold: float | np.ndarray, gain: float = 0.1, max_iter: int = 1000) -> CleanResult:
    """RM-CLEAN down to ``threshold`` (absolute, for example 5 times the noise in Q or U divided by the square root of the number of channels)."""
    shape = fdf.shape[1:]
    f = np.moveaxis(np.asarray(fdf, complex).reshape(len(phi), -1), 0, 1)
    t = np.broadcast_to(np.asarray(threshold, float), shape).reshape(-1) if shape else np.atleast_1d(float(np.asarray(threshold)))
    res, comp, nit = _kernels.rm_clean(np.ascontiguousarray(f), rmsf(s, phi), np.ascontiguousarray(t, float), gain, max_iter)
    step = phi[1] - phi[0]
    sig = s.fwhm / 2.354820045
    h = min(int(np.ceil(5 * sig / step)), len(phi) - 1)
    g = np.exp(-0.5 * (np.arange(-h, h + 1) * step / sig) ** 2)
    from scipy.ndimage import convolve1d

    rest = convolve1d(comp.real, g, axis=1, mode="constant") + 1j * convolve1d(comp.imag, g, axis=1, mode="constant") + res

    def back(a: np.ndarray) -> np.ndarray:
        return np.moveaxis(a, 1, 0).reshape(len(phi), *shape)

    return CleanResult(back(rest), back(comp), back(res), nit.reshape(shape))


@dataclass
class PeakMaps:
    rm: np.ndarray  # rad/m²
    e_rm: np.ndarray
    p: np.ndarray  # debiased polarised intensity, unit of the input
    p_raw: np.ndarray
    snr: np.ndarray
    angle: np.ndarray  # degrees at λ0², north through east
    angle0: np.ndarray  # degrees, corrected to λ² = 0
    e_angle0: np.ndarray


def debias(p: np.ndarray, sigma: np.ndarray | float) -> np.ndarray:
    """Remove the positive bias of a peak in a Faraday spectrum: ``sqrt(P² − 2.3σ²)`` (George, Stil & Keller 2012). Zero below that. Not reliable under about 8σ."""
    return np.sqrt(np.maximum(np.asarray(p) ** 2 - 2.3 * np.asarray(sigma) ** 2, 0))


def peaks(fdf: np.ndarray, s: RMSetup, phi: np.ndarray, sigma: float | np.ndarray, min_snr: float = 8.0) -> PeakMaps:
    """Properties of the strongest peak in each spectrum, with a Gaussian through the three highest samples.

    ``sigma`` is the noise in the real (or imaginary) part of the Faraday spectrum. RM and angles are blanked below ``min_snr``: with many independent Faraday depths searched, a 5σ limit
    still gives false detections (George et al. 2012). The errors hold for one Faraday-thin component; ionospheric and calibration errors come on top.
    """
    shape = fdf.shape[1:]
    f = fdf.reshape(len(phi), -1)
    a = np.abs(f)
    bad = ~np.isfinite(a).all(0)
    k = np.clip(np.argmax(np.where(np.isfinite(a), a, -1), 0), 1, len(phi) - 2)
    i = np.arange(f.shape[1])
    # A parabola through the logarithm is exact for a Gaussian peak. Through the amplitude itself it would shift the RM by up to 0.5 % of the FWHM, more than the noise at high S/N.
    with np.errstate(divide="ignore", invalid="ignore"):
        y0, y1, y2 = np.log(a[k - 1, i]), np.log(a[k, i]), np.log(a[k + 1, i])
        den = y0 - 2 * y1 + y2
        d = np.clip(np.where(np.isfinite(den) & (den < 0), 0.5 * (y0 - y2) / den, 0), -0.5, 0.5)
    step = phi[1] - phi[0]
    rm = phi[k] + d * step
    with np.errstate(invalid="ignore"):
        praw = np.where(np.isfinite(d) & np.isfinite(den), np.exp(y1 - 0.25 * (y0 - y2) * d), a[k, i])
    ang = np.empty(len(i))
    # The angle changes along the spectrum only through the sidelobe structure, so the phase is interpolated between samples.
    lo = np.where(d < 0, k - 1, k)
    fr = np.where(d < 0, 1 + d, d)
    z = f[lo, i] * (1 - fr) + f[lo + 1, i] * fr
    ang = 0.5 * np.angle(z)
    sg = np.broadcast_to(np.asarray(sigma, float), shape).reshape(-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        snr = praw / sg
        e_rm = 1 / (2 * s.lam2_std * snr)  # least-squares limit; the common FWHM/2 rule is about 10 % larger
        ang0 = np.degrees(ang - rm * s.lam2_0) % 180
        # var(χ0) = var(χ) + λ0⁴ var(φ); both follow from the S/N, and they are independent because λ0² is the weighted mean
        e_ang = np.degrees(np.hypot(0.5 / snr, s.lam2_0 * e_rm))
    weak = bad | ~(snr >= min_snr)
    out = {"rm": rm, "e_rm": e_rm, "p": debias(praw, sg), "p_raw": praw, "snr": snr, "angle": np.degrees(ang) % 180, "angle0": ang0, "e_angle0": e_ang}
    for n in ("rm", "e_rm", "angle", "angle0", "e_angle0"):
        out[n] = np.where(weak, np.nan, out[n])
    for n in ("p", "p_raw", "snr"):
        out[n] = np.where(bad, np.nan, out[n])
    return PeakMaps(**{n: v.reshape(shape) for n, v in out.items()})


def fdf_noise(sigma_chan: np.ndarray, weights: np.ndarray) -> float:
    """Noise in the real or imaginary part of the Faraday spectrum from the noise per channel in Q and U."""
    s, w = np.asarray(sigma_chan, float), np.asarray(weights, float)
    use = w > 0
    return float(np.sqrt(np.sum((w[use] * s[use]) ** 2)) / w.sum())


def _open(p: str | Path | RadioImage, stokes: str) -> RadioImage:
    if isinstance(p, RadioImage):
        return p
    n = {fits.getheader(p).get(f"CTYPE{i}", "").strip() for i in range(1, 5)}
    return read_image(p, stokes if "STOKES" in n and _n_stokes(p) > 1 else 0)


def _n_stokes(p: str | Path) -> int:
    h = fits.getheader(p)
    return next((int(h[f"NAXIS{i}"]) for i in range(1, h["NAXIS"] + 1) if h.get(f"CTYPE{i}", "").strip() == "STOKES"), 1)


def synthesize_cubes(q: str | Path | RadioImage, u: str | Path | RadioImage, prefix: str | Path, *, phi: np.ndarray | None = None, phi_max: float | None = None, weights: np.ndarray | str = "variance",
                     clean_sigma: float | None = 5.0, min_snr: float = 8.0, save_fdf: bool = False, max_bytes: float | None = None, backend: str = "numpy") -> dict[str, Path]:
    """RM synthesis of Stokes Q and U cubes, in blocks of rows, with maps of the peak written as FITS files.

    ``weights="variance"`` weights channels by the inverse noise variance, ``"uniform"`` weights them equally. The Q and U cubes must have one common beam
    (:func:`achird_radio.spectral.cube.to_common_beam`), and the ionospheric Faraday rotation must have been corrected, or it ends up in the RM.
    """
    from achird_radio.spectral.cube import channel_rms

    q, u = _open(q, "Q"), _open(u, "U")
    if not (q.is_cube and u.is_cube) or q.data.shape != u.data.shape or q.freq is None or not np.allclose(q.freq, u.freq):
        raise InvalidDataError("Q and U must be cubes with the same shape and frequencies.")
    if q.beams or u.beams:
        raise InvalidDataError("The channels have different beams. Convolve the cubes with achird_radio.spectral.cube.to_common_beam first.")
    sq, su = channel_rms(q), channel_rms(u)
    sc = np.sqrt((sq**2 + su**2) / 2)
    ok = np.isfinite(sc) & (sc > 0)
    if isinstance(weights, str):
        if weights not in ("variance", "uniform"):
            raise InvalidDataError("weights must be 'variance', 'uniform' or an array.")
        w = np.where(ok, 1 / np.where(ok, sc, 1) ** 2 if weights == "variance" else 1.0, 0.0)
    else:
        w = np.where(ok, np.asarray(weights, float), 0.0)
    w = w / w.max()
    s = setup(q.freq, w)
    phi = phi_axis(s, phi_max) if phi is None else np.asarray(phi, float)
    noise = fdf_noise(np.where(ok, sc, 0), w)
    nc, ny, nx = q.data.shape
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    maps = {k: np.full((ny, nx), np.nan, np.float32) for k in PeakMaps.__dataclass_fields__}
    out: dict[str, Path] = {}
    sink = None
    if save_fdf:
        h = q.wcs.to_header()
        h["CTYPE3"], h["CUNIT3"], h["CRPIX3"], h["CRVAL3"], h["CDELT3"], h["BUNIT"] = "FDEP", "rad/m2", 1.0, float(phi[0]), float(phi[1] - phi[0]), f"{q.unit}/RMSF"
        h["SYNTHET"] = q.synthetic
        out["fdf"] = Path(f"{prefix}_fdf_amplitude.fits")
        fits.PrimaryHDU(np.zeros((1, 1, 1), np.float32), h).writeto(out["fdf"], overwrite=True)
        out["fdf"].unlink()
        head = fits.PrimaryHDU(None, h).header
        head.update(NAXIS=3, BITPIX=-32)
        for i, n in enumerate((nx, ny, len(phi)), 1):
            head.set(f"NAXIS{i}", n, after=f"NAXIS{i - 1}" if i > 1 else "NAXIS")
        size = len(head.tostring())
        head.tofile(out["fdf"])
        body = 4 * nx * ny * len(phi)
        with open(out["fdf"], "r+b") as fh:
            fh.truncate(size + -(-body // 2880) * 2880)
        sink = np.memmap(out["fdf"], ">f4", "r+", size, (len(phi), ny, nx))
    for sl in plan_chunks(ny, nx * (16 * nc + 16 * 6 * len(phi)), max_bytes=max_bytes):
        f = synthesize(q.data[:, sl], u.data[:, sl], s, phi, backend)
        if clean_sigma:
            f = clean(f, s, phi, clean_sigma * noise).fdf
        for k, v in peaks(f, s, phi, noise, min_snr).__dict__.items():
            maps[k][sl] = v
        if sink is not None:
            sink[:, sl] = np.abs(f)
    if sink is not None:
        sink.flush()
    units = {"rm": "rad/m2", "e_rm": "rad/m2", "p": q.unit, "p_raw": q.unit, "snr": "", "angle": "deg", "angle0": "deg", "e_angle0": "deg"}
    base = q.replace(freq=np.array([float(np.sqrt(299792458.0**2 / s.lam2_0))]), beams=None)
    for k, a in maps.items():
        out[k] = base.replace(data=a, unit=units[k]).write(f"{prefix}_{k}.fits", history=f"RM synthesis: {s.describe}; noise {noise:.3g} {q.unit}")
    return out
