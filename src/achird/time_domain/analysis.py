"""Light-curve analysis: cleaning, detrending, periodograms, events.

Operates on :class:`~achird.models.timeseries.LightCurve` (TESS, Kepler-like,
Rubin forced photometry, or any CSV with time/flux/err columns). It is kept
separate from the image interface on purpose.

Methods
-------
* Quality: the instrument dictionary's DEFAULT policy, plus non-finite removal.
* Normalisation: divide by the median (relative flux); unit recorded.
* Detrending: running median in a window (default 1 d) — removes rotation and
  systematics longer than the window; transits much shorter than the window
  survive. The window is a choice that biases what is found; it is recorded.
* Periodicity: astropy ``LombScargle`` with its analytic false-alarm
  probability (Baluev), which assumes white Gaussian noise — red noise makes
  it optimistic. ``BoxLeastSquares`` for transit-like dips, with a
  signal-detection efficiency proxy (depth SNR).
* Events: flares (≥ ``n_sigma`` consecutive positive outliers in the detrended
  curve, at least ``min_points``) and isolated dips.

A periodic signal or an event is a *feature of the light curve*. Eclipsing
binaries, blends, systematics (momentum dumps, scattered light) and stellar
activity all produce such features; nothing here classifies an exoplanet.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from achird.core.errors import InvalidDataError
from achird.core.provenance import utc_now
from achird.models.timeseries import LightCurve


@dataclass
class TimeSeriesConfig:
    quality_policy: str = "DEFAULT"
    detrend_window_d: float = 1.0
    min_period_d: float | None = None
    max_period_d: float | None = None
    ls_samples_per_peak: int = 10
    bls_durations_h: tuple[float, ...] = (1.0, 2.0, 3.0, 4.0, 6.0)
    event_sigma: float = 4.0
    event_min_points: int = 3
    event_merge_gap_d: float = 0.03  # runs of one type closer than this (~45 min) form one event
    sigma_clip: float = 5.0  # upward clip before BLS only


def clean(lc: LightCurve, policy: str = "DEFAULT") -> tuple[np.ndarray, np.ndarray, np.ndarray | None, dict]:
    good = lc.good_mask(policy) & np.isfinite(lc.time) & np.isfinite(lc.flux)
    if lc.flux_err is not None:
        good &= np.isfinite(lc.flux_err)
    t, f = np.asarray(lc.time[good], float), np.asarray(lc.flux[good], float)
    e = None if lc.flux_err is None else np.asarray(lc.flux_err[good], float)
    order = np.argsort(t)
    info = {"n_cadences": len(lc), "n_used": int(good.sum()), "quality_policy": policy}
    if good.sum() < 10:
        raise InvalidDataError(f"Only {good.sum()} usable cadences after quality filtering.")
    return t[order], f[order], None if e is None else e[order], info


def normalise(flux: np.ndarray, err: np.ndarray | None):
    med = np.nanmedian(flux)
    if not np.isfinite(med) or med == 0:
        raise InvalidDataError("Median flux is zero or undefined; cannot normalise.")
    return flux / med, None if err is None else err / abs(med), float(med)


def running_median(t: np.ndarray, f: np.ndarray, window: float) -> np.ndarray:
    out = np.empty_like(f)
    lo = np.searchsorted(t, t - window / 2)
    hi = np.searchsorted(t, t + window / 2, side="right")
    for i in range(len(t)):
        out[i] = np.median(f[lo[i]:hi[i]])
    return out


def robust_std(x: np.ndarray) -> float:
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if x.size else float("nan")


def variability_metrics(t, f, e) -> dict[str, Any]:
    std = float(np.std(f))
    rstd = robust_std(f)
    out = {"std": std, "robust_std": rstd, "amplitude_p95_p5": float(np.percentile(f, 95) - np.percentile(f, 5)),
           "skewness": float(pd.Series(f).skew()), "von_neumann_eta": float(np.mean(np.diff(f) ** 2) / np.var(f)) if np.var(f) > 0 else None}
    if e is not None:
        chi2 = float(np.sum(((f - np.median(f)) / e) ** 2) / max(1, len(f) - 1))
        out["reduced_chi2_constant"] = chi2
        out["median_err"] = float(np.median(e))
        out["excess_rms"] = float(np.sqrt(max(0.0, std ** 2 - np.median(e) ** 2)))
    return out


def lomb_scargle(t, f, e, cfg: TimeSeriesConfig) -> dict[str, Any]:
    from astropy.timeseries import LombScargle

    baseline = t.max() - t.min()
    fmin = 1.0 / (cfg.max_period_d or baseline / 2)
    dt = np.median(np.diff(t))
    fmax = 1.0 / (cfg.min_period_d or max(2 * dt, 0.02))
    ls = LombScargle(t, f, e)
    freq, power = ls.autopower(minimum_frequency=fmin, maximum_frequency=fmax, samples_per_peak=cfg.ls_samples_per_peak)
    i = int(np.argmax(power))
    fap = float(ls.false_alarm_probability(power[i], minimum_frequency=fmin, maximum_frequency=fmax, method="baluev"))
    top = np.argsort(power)[::-1]
    peaks = []
    for j in top:
        if all(abs(freq[j] - freq[k]) > 2 / baseline for k in [p["_i"] for p in peaks]):
            peaks.append({"_i": int(j), "period_d": float(1 / freq[j]), "power": float(power[j])})
        if len(peaks) == 5:
            break
    for p in peaks:
        p.pop("_i")
    return {"best_period_d": float(1 / freq[i]), "power": float(power[i]), "false_alarm_probability": fap,
            "fap_method": "Baluev 2008 analytic (white-noise assumption)", "top_peaks": peaks,
            "semi_amplitude": float(np.sqrt(power[i] * 2) * np.std(f)) if power[i] > 0 else None,
            "frequency_grid": [float(fmin), float(fmax), int(len(freq))]}, (freq, power)


def bls(t, f, e, cfg: TimeSeriesConfig) -> dict[str, Any]:
    from astropy.timeseries import BoxLeastSquares

    keep = f < np.median(f) + cfg.sigma_clip * robust_std(f)  # remove flares, keep dips
    t2, f2 = t[keep], f[keep]
    e2 = None if e is None else e[keep]
    baseline = t2.max() - t2.min()
    durations = np.array(cfg.bls_durations_h) / 24.0
    pmin = max(cfg.min_period_d or 0.3, 3 * durations.max())
    pmax = cfg.max_period_d or baseline / 2
    if pmax <= pmin:
        return {"status": "BASELINE_TOO_SHORT"}
    model = BoxLeastSquares(t2, f2, e2)
    periods = np.exp(np.linspace(np.log(pmin), np.log(pmax), 20000))
    res = model.power(periods, durations, objective="snr")
    i = int(np.argmax(res.power))
    period, t0, dur, depth = float(res.period[i]), float(res.transit_time[i]), float(res.duration[i]), float(res.depth[i])
    stats = model.compute_stats(period, dur, t0)
    n_transits = int(np.sum(stats["per_transit_count"] > 0))
    odd, even = stats["depth_odd"], stats["depth_even"]
    odd_even_sigma = float(abs(odd[0] - even[0]) / np.hypot(odd[1], even[1])) if odd[1] > 0 and even[1] > 0 else None
    return {"period_d": period, "t0": t0, "duration_h": dur * 24, "depth": depth,
            "depth_err": float(res.depth_err[i]), "depth_snr": float(res.depth_snr[i]), "power": float(res.power[i]),
            "n_transits_with_data": n_transits, "odd_even_depth_difference_sigma": odd_even_sigma,
            "harmonic_delta_log_likelihood": float(stats["harmonic_delta_log_likelihood"]),
            "note": ("A box-shaped dip. Odd/even depth difference or a positive harmonic Δlog L argue for an "
                     "eclipsing binary or variability; contamination by nearby stars is not assessed here."),
            "status": "COMPUTED"}


def find_events(t, resid, sigma, cfg: TimeSeriesConfig) -> list[dict[str, Any]]:
    """Runs of >= event_min_points cadences beyond event_sigma; nearby runs are merged."""
    events = []
    for sign, kind in ((1, "BRIGHTENING"), (-1, "DIMMING")):
        hot = sign * resid > cfg.event_sigma * sigma
        runs = []
        i = 0
        while i < len(hot):
            if hot[i]:
                j = i
                while j + 1 < len(hot) and hot[j + 1]:
                    j += 1
                runs.append([i, j])
                i = j + 1
            else:
                i += 1
        merged: list[list[int]] = []
        for r in runs:
            if merged and t[r[0]] - t[merged[-1][1]] <= cfg.event_merge_gap_d:
                merged[-1][1] = r[1]
            else:
                merged.append(list(r))
        for i, j in merged:
            seg = slice(i, j + 1)
            n_hot = int(hot[seg].sum())
            if n_hot < cfg.event_min_points:
                continue
            k = i + int(np.argmax(sign * resid[seg]))
            events.append({"type": kind, "t_start": float(t[i]), "t_end": float(t[j]), "t_peak": float(t[k]),
                           "n_points": n_hot, "duration_h": float((t[j] - t[i]) * 24),
                           "peak_amplitude": float(resid[k]), "peak_sigma": float(abs(resid[k]) / sigma),
                           "mean_amplitude": float(np.mean(resid[seg]))})
    return sorted(events, key=lambda ev: -ev["peak_sigma"])


def tag_periodic(events: list[dict], bls_result: dict) -> list[dict]:
    """Mark dimming events that fall on the BLS ephemeris (they are the periodic dip, not separate events)."""
    if bls_result.get("status") != "COMPUTED":
        return events
    p, t0, half = bls_result["period_d"], bls_result["t0"], bls_result["duration_h"] / 48.0
    for ev in events:
        phase = ((ev["t_peak"] - t0 + 0.5 * p) % p) - 0.5 * p
        ev["on_bls_ephemeris"] = bool(ev["type"] == "DIMMING" and abs(phase) <= 1.5 * half)
    return events


def analyze_lightcurve(lc: LightCurve, config: TimeSeriesConfig | None = None) -> dict[str, Any]:
    cfg = config or TimeSeriesConfig()
    t, f, e, info = clean(lc, cfg.quality_policy)
    fn, en, med = normalise(f, e)
    trend = running_median(t, fn, cfg.detrend_window_d)
    det = fn / trend
    sigma = robust_std(det - 1)
    ls, (freq, power) = lomb_scargle(t, fn, en, cfg)
    b = bls(t, det, en, cfg)
    events = tag_periodic(find_events(t, det - 1, sigma, cfg), b)
    frame = pd.DataFrame({"time": t, "flux": f, "flux_norm": fn, "trend": trend, "flux_detrended": det})
    if e is not None:
        frame["flux_err"], frame["flux_err_norm"] = e, en
    return {
        "schema": "achird.timeseries/1", "utc": utc_now(), "lightcurve": lc.summary(), "cleaning": info,
        "normalisation": {"median_flux": med, "unit": lc.flux_unit, "flux_column": lc.flux_column},
        "detrending": {"method": "running median", "window_d": cfg.detrend_window_d,
                       "note": "Signals longer than the window are removed from the detrended curve (not from the LS search)."},
        "variability": variability_metrics(t, fn, en),
        "detrended_robust_std": sigma,
        "lomb_scargle": ls,
        "bls": b,
        "events": events,
        "interpretation": ("Periodicity, dips and brightenings are light-curve features. They require vetting "
                           "(pixel-level centroid tests, contamination, systematics) before any astrophysical claim."),
        "frame": frame, "periodogram": pd.DataFrame({"frequency_per_d": freq, "power": power}),
    }


def read_csv_lightcurve(path: str | Path, time_col: str = "time", flux_col: str = "flux",
                        err_col: str | None = "flux_err", time_format: str | None = None) -> LightCurve:
    from achird.adapters.base import classify_kind, read_acquisition_record
    from achird.core.provenance import ProvenanceRecord, sha256_file, verify_unchanged

    path = Path(path)
    sha, size = sha256_file(path)
    rec = ProvenanceRecord(str(path.resolve()), path.name, sha, size, "csv_lightcurve", "1", reader="pandas.read_csv")
    df = pd.read_csv(path)
    verify_unchanged(path, sha, size)
    for c in (time_col, flux_col):
        if c not in df:
            raise InvalidDataError(f"{path.name}: column {c!r} not found (columns: {list(df.columns)}).")
    acq = read_acquisition_record(path, rec.sha256)
    kind, note = classify_kind(acq, observatory="UNKNOWN")
    return LightCurve(df[time_col].to_numpy(float), df[flux_col].to_numpy(float), "UNKNOWN", kind, rec,
                      flux_err=df[err_col].to_numpy(float) if err_col and err_col in df else None,
                      time_format=time_format, flux_column=flux_col,
                      metadata={"data_kind_note": note, "source": "CSV"})
