"""1-D spectrum and spectral-cube analysis.

Spectra
-------
* Continuum: iterative sigma-clipped running median (window in spectral
  pixels, recorded), so lines do not drag the continuum.
* Line detection: contiguous runs of channels where ``|flux − continuum| /
  σ`` exceeds ``n_sigma``; σ is the uncertainty array when present, otherwise
  the robust scatter of the continuum-subtracted spectrum.
* Each line is fitted with a Gaussian plus constant (``scipy.optimize.curve_fit``)
  giving centre, σ, FWHM, amplitude, integrated flux and equivalent width with
  covariance errors.
* Identification: nearest line in a rest-frame list after applying the given
  redshift, within ``tolerance`` (default 3 × fitted σ). An identification is
  a *coincidence in wavelength*, not proof; blends and unknown redshift make
  it ambiguous, and every candidate within tolerance is reported.

Cubes
-----
Moment 0 (integrated intensity), moment 1 (intensity-weighted velocity) and
moment 2 (velocity dispersion) using a mask of channels above ``n_sigma`` ×
the per-pixel RMS estimated from line-free edge channels. Velocities use the
radio convention relative to the cube's rest frequency.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from astron.core.errors import InvalidDataError
from astron.core.provenance import utc_now
from astron.models.spectrum import SpectralCube, Spectrum1D

C_KMS = 299792.458

# Rest wavelengths in Angstrom (air for lambda > 2000 A, as in most optical
# catalogues; vacuum for UV). Source: NIST Atomic Spectra Database / SDSS line lists.
OPTICAL_LINES: dict[str, float] = {
    "Lyα 1216": 1215.67, "C IV 1549": 1549.06, "C III] 1909": 1908.73, "Mg II 2798": 2798.75,
    "[O II] 3727": 3727.09, "[Ne III] 3869": 3868.76, "Hδ": 4101.74, "Hγ": 4340.47, "Hβ": 4861.33,
    "[O III] 4959": 4958.91, "[O III] 5007": 5006.84, "He I 5876": 5875.62, "Na D2": 5889.95,
    "Na D1": 5895.92, "[O I] 6300": 6300.30, "[N II] 6548": 6548.05, "Hα": 6562.80,
    "[N II] 6583": 6583.45, "[S II] 6716": 6716.44, "[S II] 6731": 6730.82,
    "Ca II K": 3933.66, "Ca II H": 3968.47, "Mg b 5175": 5175.36, "Ca II 8542": 8542.09,
    "Paα": 18751.0, "Brγ": 21661.0,
}
LINE_LIST_NOTE = "Air wavelengths above 2000 Å (NIST ASD); match tolerance in observed frame."

_TO_ANGSTROM = {"angstrom": 1.0, "aa": 1.0, "a": 1.0, "nm": 10.0, "um": 1e4, "micron": 1e4, "m": 1e10}


@dataclass
class SpectrumConfig:
    continuum_window: int = 101
    n_sigma: float = 5.0
    min_channels: int = 3
    redshift: float = 0.0
    line_list: dict[str, float] | None = None


def to_angstrom(spec: Spectrum1D) -> np.ndarray | None:
    unit = (spec.spectral_unit or "").strip().lower().replace("ångström", "angstrom")
    if spec.spectral_type not in (None, "WAVELENGTH"):
        return None
    factor = _TO_ANGSTROM.get(unit)
    return None if factor is None else np.asarray(spec.spectral_axis, float) * factor


def continuum(flux: np.ndarray, window: int, n_iter: int = 3, clip: float = 3.0) -> np.ndarray:
    from scipy.ndimage import median_filter

    work = np.array(flux, float)
    finite = np.isfinite(work)
    work[~finite] = np.nanmedian(work)
    window = max(5, int(window) | 1)
    cont = median_filter(work, size=window, mode="nearest")
    for _ in range(n_iter):
        resid = work - cont
        s = 1.4826 * np.median(np.abs(resid - np.median(resid)))
        outlier = np.abs(resid) > clip * s
        if not outlier.any():
            break
        filled = np.where(outlier, cont, work)
        cont = median_filter(filled, size=window, mode="nearest")
    return cont


def _gauss(x, a, mu, sig, c):
    return a * np.exp(-0.5 * ((x - mu) / sig) ** 2) + c


def fit_line(x, y, err, centre_guess, width_guess):
    from scipy.optimize import curve_fit

    a0 = y[np.argmin(np.abs(x - centre_guess))]
    p0 = [a0, centre_guess, max(width_guess, np.median(np.diff(x))), 0.0]
    popt, pcov = curve_fit(_gauss, x, y, p0=p0, sigma=err, absolute_sigma=err is not None, maxfev=20000)
    perr = np.sqrt(np.diag(pcov)) if np.all(np.isfinite(pcov)) else np.full(4, np.nan)
    return popt, perr


def analyze_spectrum(spec: Spectrum1D, config: SpectrumConfig | None = None) -> dict[str, Any]:
    cfg = config or SpectrumConfig()
    good = spec.good()
    x_all = np.asarray(spec.spectral_axis, float)
    if good.sum() < 20:
        raise InvalidDataError("Fewer than 20 usable spectral channels.")
    x, f = x_all[good], np.asarray(spec.flux, float)[good]
    e = None if spec.flux_err is None else np.asarray(spec.flux_err, float)[good]
    order = np.argsort(x)
    x, f = x[order], f[order]
    e = None if e is None else e[order]
    cont = continuum(f, cfg.continuum_window)
    resid = f - cont
    noise = e if e is not None and np.all(np.isfinite(e)) and np.all(e > 0) else np.full_like(f, 1.4826 * np.median(np.abs(resid)))
    snr = resid / noise
    lines = []
    for sign, kind in ((1, "EMISSION"), (-1, "ABSORPTION")):
        hot = sign * snr > cfg.n_sigma
        i = 0
        while i < len(hot):
            if not hot[i]:
                i += 1
                continue
            j = i
            while j + 1 < len(hot) and hot[j + 1]:
                j += 1
            if j - i + 1 >= cfg.min_channels:
                k = i + int(np.argmax(sign * resid[i:j + 1]))
                half = max(3 * (j - i + 1), 10)
                lo, hi = max(0, k - half), min(len(x), k + half + 1)
                entry = {"type": kind, "channel_peak": int(k), "x_peak": float(x[k]),
                         "peak_snr": float(abs(snr[k])), "n_channels": int(j - i + 1)}
                try:
                    popt, perr = fit_line(x[lo:hi], resid[lo:hi], None if e is None else e[lo:hi], x[k], (x[j] - x[i]) / 2.355 + 1e-9)
                    a, mu, sig, c = popt
                    sig = abs(sig)
                    flux_int = a * sig * np.sqrt(2 * np.pi)
                    cont_at = float(np.interp(mu, x, cont))
                    entry.update(centre=float(mu), centre_err=float(perr[1]), sigma=float(sig), sigma_err=float(perr[2]),
                                 fwhm=float(2.3548 * sig), amplitude=float(a), amplitude_err=float(perr[0]),
                                 integrated_flux=float(flux_int),
                                 integrated_flux_err=float(np.sqrt(2 * np.pi) * np.hypot(perr[0] * sig, a * perr[2])),
                                 equivalent_width=float(-flux_int / cont_at) if cont_at != 0 else None,
                                 fit_status="CONVERGED")
                except Exception as exc:  # noqa: BLE001 - recorded per line
                    entry.update(fit_status=f"FAILED: {type(exc).__name__}")
                lines.append(entry)
            i = j + 1
    lines = identify(spec, lines, cfg)
    frame = pd.DataFrame({"x": x, "flux": f, "continuum": cont, "residual": resid, "snr": snr})
    return {"schema": "astron.spectrum/1", "utc": utc_now(), "spectrum": spec.summary(),
            "continuum": {"method": "iterative sigma-clipped running median", "window_channels": cfg.continuum_window},
            "noise_source": "uncertainty array" if e is not None else "robust scatter of residual",
            "detection_threshold_sigma": cfg.n_sigma, "lines": lines,
            "identification_note": ("Identifications are wavelength coincidences with a rest-frame list at the assumed "
                                    f"redshift z={cfg.redshift}; they are hypotheses. {LINE_LIST_NOTE}"),
            "equivalent_width_convention": "positive for absorption, negative for emission (spectral-axis units)",
            "frame": frame}


def identify(spec: Spectrum1D, lines: list[dict], cfg: SpectrumConfig) -> list[dict]:
    factor = None
    unit = (spec.spectral_unit or "").strip().lower()
    if spec.spectral_type in (None, "WAVELENGTH") and unit in _TO_ANGSTROM:
        factor = _TO_ANGSTROM[unit]
    table = cfg.line_list or OPTICAL_LINES
    for ln in lines:
        ln["identifications"] = []
        if factor is None or "centre" not in ln:
            continue
        obs_a = ln["centre"] * factor
        tol = max(3 * ln["sigma"] * factor, 2.0)
        for name, rest in table.items():
            expected = rest * (1 + cfg.redshift)
            d = obs_a - expected
            if abs(d) <= tol:
                ln["identifications"].append({"line": name, "rest_angstrom": rest, "expected_angstrom": expected,
                                              "offset_angstrom": d, "velocity_offset_kms": C_KMS * d / expected})
        ln["identifications"].sort(key=lambda r: abs(r["offset_angstrom"]))
    return lines


def cube_moments(cube: SpectralCube, n_sigma: float = 3.0, edge_channels: int | None = None) -> dict[str, Any]:
    data = np.asarray(cube.data, float)
    nchan = data.shape[0]
    if nchan < 5:
        raise InvalidDataError("Cube has fewer than 5 channels.")
    axis = np.asarray(cube.spectral_axis, float)
    if cube.spectral_type == "FREQUENCY" and cube.rest_frequency_hz:
        scale = {"hz": 1.0, "khz": 1e3, "mhz": 1e6, "ghz": 1e9}.get((cube.spectral_unit or "hz").lower(), 1.0)
        vel = C_KMS * (1 - axis * scale / cube.rest_frequency_hz)
        vel_note = "radio convention from rest frequency"
    elif cube.spectral_type == "VELOCITY":
        vel = axis / 1000.0 if (cube.spectral_unit or "").lower() in ("m/s", "m s-1") else axis
        vel_note = "spectral axis is velocity"
    else:
        vel = None
        vel_note = "no rest frequency: moments 1 and 2 in spectral-axis units"
    v = vel if vel is not None else axis
    edge = edge_channels or max(2, nchan // 10)
    edges = np.concatenate([data[:edge], data[-edge:]], axis=0)
    rms = 1.4826 * np.nanmedian(np.abs(edges - np.nanmedian(edges, axis=0)), axis=0)
    mask = data > n_sigma * rms
    dv = np.abs(np.gradient(v))[:, None, None]
    m = np.where(mask & np.isfinite(data), data, 0.0)
    mom0 = np.sum(m * dv, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        w = np.sum(m, axis=0)
        mom1 = np.sum(m * v[:, None, None], axis=0) / w
        mom2 = np.sqrt(np.clip(np.sum(m * (v[:, None, None] - mom1) ** 2, axis=0) / w, 0, None))
    empty = ~mask.any(axis=0)
    mom1[empty] = np.nan
    mom2[empty] = np.nan
    return {"schema": "astron.cube_moments/1", "utc": utc_now(), "cube": cube.summary(),
            "moment0": mom0, "moment1": mom1, "moment2": mom2, "rms_map": rms,
            "mask_rule": f"channel > {n_sigma} × RMS from {edge} edge channels on each side",
            "velocity": vel_note, "moment0_unit": f"{cube.brightness_unit} × {'km/s' if vel is not None else cube.spectral_unit}",
            "n_pixels_with_signal": int((~empty).sum()),
            "peak_moment0": float(np.nanmax(mom0)) if np.isfinite(mom0).any() else None,
            "velocity_range_kms": [float(np.nanmin(mom1)), float(np.nanmax(mom1))] if np.isfinite(mom1).any() else None,
            "note": "Moment maps from a threshold mask are biased low for faint, extended emission.",
            "celestial_wcs": cube.celestial_wcs}
