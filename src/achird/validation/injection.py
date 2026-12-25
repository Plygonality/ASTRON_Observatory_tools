"""Injection and recovery on a real (or synthetic) observation.

Artificial sources are added to a **copy** of the observation's pixels, the
same ACHIRD pipeline is run on the original and on the injected copy, and the
injections are matched one-to-one (``validation.matching``) to detections.

Observatory awareness
---------------------
* The injected profile uses the PSF FWHM measured in the image (or the
  observation's PSF/beam), never a Roman default. A user-supplied PSF image
  (e.g. from STPSF/WebbPSF) can replace the Gaussian.
* Fluxes are in the image's own unit (total flux summed over pixels), the same
  unit the catalogue measures in, so photometric recovery is a like-for-like
  ratio. This fixes RomanRecover finding B-04 for ACHIRD's engine.
* Positions avoid masked pixels, the border, and existing detections.
* No extra shot noise is added for the injected flux unless ``add_poisson``
  is set and the image unit is a count unit (electron/DN/counts) — rates
  would need the exposure time and gain. Without it, bright-end completeness
  and photometric scatter are slightly optimistic; the report states this.

False positives are estimated by baseline subtraction (RomanRecover policy):
a detection in the injected run that matches neither an injection nor a
baseline detection is a *candidate* false positive under that assumption.
"""

from __future__ import annotations

import dataclasses
import logging
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from achird.core.errors import InvalidDataError
from achird.core.provenance import utc_now
from achird.models.observation import Observation
from achird.pipeline import AnalysisConfig, AnalysisResult, analyze
from achird.validation.matching import match_positions
from achird.validation.statistics import completeness

logger = logging.getLogger(__name__)
GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))
COUNT_UNITS = {"electron", "electrons", "e-", "dn", "adu", "count", "counts"}


@dataclass
class InjectionConfig:
    n_per_trial: int = 40
    n_trials: int = 3
    flux_min: float | None = None  # image units; default from noise
    flux_max: float | None = None
    snr_min: float = 2.0  # used only when flux_min/max are None
    snr_max: float = 50.0
    fwhm_px: float | None = None
    match_radius_px: float | None = None
    min_separation_px: float | None = None
    edge_margin_px: float = 10.0
    add_poisson: bool = False
    seed: int = 1234
    n_bins: int = 8
    psf_image: Any = field(default=None, repr=False)


def with_science(obs: Observation, science: np.ndarray, note: str) -> Observation:
    """New Observation with replaced pixels and an explicit provenance note."""
    prov = dataclasses.replace(obs.provenance, notes=[*obs.provenance.notes, note])
    new = dataclasses.replace(obs, science=np.array(science, copy=True), provenance=prov,
                              product_type=f"{obs.product_type or 'IMAGE'}+INJECTED",
                              metadata={**obs.metadata, "injection": note})
    return new


def _stamp(image, x, y, flux, fwhm, psf_image=None):
    if psf_image is not None:
        psf = np.asarray(psf_image, float)
        psf = psf / psf.sum()
        from scipy.ndimage import shift as nd_shift

        h, w = psf.shape
        x0, y0 = int(np.floor(x)) - w // 2, int(np.floor(y)) - h // 2
        shifted = nd_shift(psf, (y - np.floor(y), x - np.floor(x)), order=3, mode="constant")
        ys, xs = slice(max(0, y0), min(image.shape[0], y0 + h)), slice(max(0, x0), min(image.shape[1], x0 + w))
        image[ys, xs] += flux * shifted[ys.start - y0: ys.stop - y0, xs.start - x0: xs.stop - x0]
        return
    sigma = fwhm / GAUSS_FWHM
    r = int(np.ceil(5 * sigma)) + 1
    x0, x1 = max(0, int(x) - r), min(image.shape[1], int(x) + r + 1)
    y0, y1 = max(0, int(y) - r), min(image.shape[0], int(y) + r + 1)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    # pixel-integrated Gaussian (error functions) so total flux is exact for small sigma
    from scipy.special import erf

    s2 = np.sqrt(2) * sigma
    fx = 0.5 * (erf((xx + 0.5 - x) / s2) - erf((xx - 0.5 - x) / s2))
    fy = 0.5 * (erf((yy + 0.5 - y) / s2) - erf((yy - 0.5 - y) / s2))
    image[y0:y1, x0:x1] += flux * fx * fy


def _positions(rng, n, shape, mask, avoid_xy, margin, min_sep):
    ny, nx = shape
    from scipy.spatial import cKDTree

    tree = cKDTree(avoid_xy) if len(avoid_xy) else None
    chosen: list[tuple[float, float]] = []
    attempts = 0
    while len(chosen) < n and attempts < n * 200:
        attempts += 1
        x, y = rng.uniform(margin, nx - 1 - margin), rng.uniform(margin, ny - 1 - margin)
        if mask[int(round(y)), int(round(x))]:
            continue
        if tree is not None and tree.query([x, y])[0] < min_sep:
            continue
        if any(np.hypot(x - a, y - b) < min_sep for a, b in chosen):
            continue
        chosen.append((x, y))
    return np.array(chosen, dtype=float).reshape(-1, 2)


def run_injection_recovery(obs: Observation, config: InjectionConfig | None = None,
                           analysis: AnalysisConfig | None = None,
                           baseline: AnalysisResult | None = None) -> dict[str, Any]:
    config = config or InjectionConfig()
    analysis = analysis or AnalysisConfig()
    baseline = baseline or analyze(obs, analysis)
    fwhm = config.fwhm_px or baseline.run_record.get("psf_fwhm_px_used")
    if not fwhm:
        raise InvalidDataError("No PSF FWHM known or measurable; pass fwhm_px.")
    fwhm = float(fwhm)
    radius = config.match_radius_px or max(1.5, fwhm)
    min_sep = config.min_separation_px or 4 * fwhm
    rms = baseline.background.median_rms
    # flux at which a PSF-fitted point source reaches SNR s: s * rms * sqrt(4 pi sigma^2)
    nea = 4 * np.pi * (fwhm / GAUSS_FWHM) ** 2
    fmin = config.flux_min or config.snr_min * rms * np.sqrt(nea)
    fmax = config.flux_max or config.snr_max * rms * np.sqrt(nea)
    if not (np.isfinite(fmin) and np.isfinite(fmax) and 0 < fmin < fmax):
        raise InvalidDataError(f"Invalid injection flux range ({fmin}, {fmax}).")
    count_unit = (obs.unit or "").strip().lower() in COUNT_UNITS
    poisson = config.add_poisson and count_unit
    rng = np.random.default_rng(config.seed)
    existing = baseline.catalog[["x_centroid", "y_centroid"]].to_numpy(float) if len(baseline.catalog) else np.empty((0, 2))
    rows = []
    false_pos = []
    for trial in range(config.n_trials):
        xy = _positions(rng, config.n_per_trial, obs.shape, baseline.mask, existing, config.edge_margin_px, min_sep)
        fluxes = 10 ** rng.uniform(np.log10(fmin), np.log10(fmax), len(xy))
        science = np.array(obs.science, dtype=np.float64, copy=True)
        for (x, y), f in zip(xy, fluxes):
            added = np.zeros_like(science)
            _stamp(added, x, y, f, fwhm, config.psf_image)
            if poisson:
                added = rng.poisson(np.clip(added, 0, None)).astype(float)
            science += added
        injected = with_science(obs, science, f"INJECTION TRIAL {trial}: {len(xy)} artificial point sources added by ACHIRD (seed {config.seed}).")
        result = analyze(injected, analysis)
        cat = result.catalog
        det_xy = cat[["x_centroid", "y_centroid"]].to_numpy(float) if len(cat) else np.empty((0, 2))
        m = match_positions(xy, det_xy, radius)
        matched_det = set(m.detection_index.tolist())
        # baseline subtraction for false positives
        mb = match_positions(det_xy, existing, radius) if len(existing) and len(det_xy) else None
        explained = set() if mb is None else set(mb.truth_index.tolist())
        fp = [j for j in range(len(det_xy)) if j not in matched_det and j not in explained]
        false_pos.append(len(fp))
        enclosed = 1 - 2 ** (-4 * (cat["aper_radius_px"].iloc[0] / fwhm) ** 2) if len(cat) else np.nan
        lookup = {int(t): (int(d), float(s)) for t, d, s in zip(m.truth_index, m.detection_index, m.separation)}
        for i, ((x, y), f) in enumerate(zip(xy, fluxes)):
            rec = {"trial": trial, "x": x, "y": y, "flux_injected": f, "snr_proxy": f / (rms * np.sqrt(nea)),
                   "recovered": i in lookup, "ambiguous": bool(m.n_candidate_detections[i] > 1)}
            if i in lookup:
                j, sep = lookup[i]
                row = cat.iloc[j]
                rec.update(dx=row["x_centroid"] - x, dy=row["y_centroid"] - y, separation=sep,
                           segment_flux=row["segment_flux"], aper_flux=row["aper_flux"],
                           aper_flux_corrected=row["aper_flux"] / enclosed if enclosed else np.nan,
                           snr=row["snr"], x_err_px=row["x_err_px"])
            rows.append(rec)
    table = pd.DataFrame(rows)
    return summarise(table, obs, config, fwhm, radius, fmin, fmax, poisson, count_unit, false_pos, baseline)


def summarise(table, obs, config, fwhm, radius, fmin, fmax, poisson, count_unit, false_pos, baseline) -> dict[str, Any]:
    k, n = int(table["recovered"].sum()), int(len(table))
    norm = float((table["flux_injected"] / table["snr_proxy"]).median()) if n else np.nan
    edges = np.logspace(np.log10(fmin), np.log10(fmax), config.n_bins + 1)
    bins = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = table[(table["flux_injected"] >= lo) & (table["flux_injected"] < hi)] if hi < edges[-1] else table[table["flux_injected"] >= lo]
        c = completeness(int(sel["recovered"].sum()), int(len(sel)))
        c.update(flux_lo=float(lo), flux_hi=float(hi), snr_proxy_mid=float(np.sqrt(lo * hi) / norm))
        bins.append(c)
    f50 = _interp_level(bins, 0.5)
    rec = table[table["recovered"]]
    pos = {}
    phot = {}
    if len(rec):
        pos = {"median_dx_px": float(rec["dx"].median()), "median_dy_px": float(rec["dy"].median()),
               "rms_separation_px": float(np.sqrt(np.mean(rec["separation"] ** 2))),
               "median_separation_px": float(rec["separation"].median()),
               "rms_separation_px_snr_ge_10": float(np.sqrt(np.mean(rec.loc[rec["snr_proxy"] >= 10, "separation"] ** 2)))
               if (rec["snr_proxy"] >= 10).any() else None,
               "median_reported_err_px": float(rec["x_err_px"].median())}
        bright = rec[rec["snr_proxy"] >= 10]
        def stats(col):
            ratio = (bright[col] / bright["flux_injected"]).replace([np.inf, -np.inf], np.nan).dropna()
            return None if ratio.empty else {"median_ratio": float(ratio.median()),
                                               "p16": float(ratio.quantile(0.16)), "p84": float(ratio.quantile(0.84)), "n": int(ratio.size)}
        phot = {"subset": "recovered injections with snr_proxy >= 10",
                "segment_flux_over_injected": stats("segment_flux"),
                "aperture_flux_corrected_over_injected": stats("aper_flux_corrected"),
                "definition": "Both quantities in the image unit; aperture flux divided by the analytic Gaussian enclosed fraction.",
                "status": "DEFINED"}
    return {
        "schema": "achird.injection_recovery/1",
        "utc": utc_now(),
        "observation": {"file": obs.provenance.filename, "observatory": obs.observatory, "instrument": obs.instrument,
                        "filter": obs.filter_name, "data_kind": obs.data_kind.value, "unit": obs.unit},
        "settings": {"fwhm_px": fwhm, "match_radius_px": radius, "flux_range": [float(fmin), float(fmax)],
                     "n_per_trial": config.n_per_trial, "n_trials": config.n_trials, "seed": config.seed,
                     "profile": "user PSF image" if config.psf_image is not None else "pixel-integrated Gaussian at measured FWHM",
                     "poisson_noise_added": poisson,
                     "noise_note": ("Poisson noise added to injected flux." if poisson else
                                    "No shot noise added for injected flux" + ("" if count_unit else " (image unit is not a count unit)") +
                                    "; completeness and photometric scatter are slightly optimistic at the bright end.")},
        "overall": completeness(k, n),
        "completeness_by_flux": bins,
        "flux_at_50pct_completeness": f50,
        "positional_accuracy": pos,
        "photometric_accuracy": phot,
        "false_positives": {"per_trial": false_pos,
                            "assumption": "Baseline subtraction: detections matching neither an injection nor a baseline detection.",
                            "note": "Candidate false positives under that assumption, not proven spurious detections."},
        "baseline_n_sources": int(len(baseline.catalog)),
        "limitations": [
            "Completeness applies to point sources with this PSF; extended sources are less complete.",
            "Injections avoid existing sources, so crowding losses are not measured.",
            "Intervals assume independent Bernoulli trials.",
            "snr_proxy is the ideal PSF-fit SNR from the median background RMS, not a measured SNR.",
        ],
        "table": table,
    }


def _interp_level(bins, level):
    x = [np.sqrt(b["flux_lo"] * b["flux_hi"]) for b in bins if b["completeness"] is not None]
    y = [b["completeness"] for b in bins if b["completeness"] is not None]
    for i in range(1, len(x)):
        if (y[i - 1] - level) * (y[i] - level) <= 0 and y[i] != y[i - 1]:
            lx = np.log10(x[i - 1]) + (level - y[i - 1]) * (np.log10(x[i]) - np.log10(x[i - 1])) / (y[i] - y[i - 1])
            return float(10 ** lx)
    return None
