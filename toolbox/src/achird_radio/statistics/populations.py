"""Source counts, luminosity functions and samples with upper limits."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError


def poisson_interval(n: np.ndarray, confidence: float = 0.6827) -> tuple[np.ndarray, np.ndarray]:
    """Exact central Poisson interval for counts (Garwood 1936; the values tabulated by Gehrels 1986)."""
    from scipy.stats import chi2

    n, a = np.asarray(n, float), 1 - confidence
    return np.where(n > 0, chi2.ppf(a / 2, 2 * np.maximum(n, 1e-9)) / 2, 0.0), chi2.ppf(1 - a / 2, 2 * n + 2) / 2


def visibility_area(rms: np.ndarray, pixel_area_arcsec2: float, threshold_sigma: float = 5.0) -> Callable[[np.ndarray], np.ndarray]:
    """Area (deg²) over which a point source of a given flux density (same unit as ``rms``) exceeds the detection threshold."""
    r = np.sort(np.asarray(rms, float)[np.isfinite(rms)]) * threshold_sigma

    def area(s: np.ndarray) -> np.ndarray:
        return np.searchsorted(r, np.asarray(s, float), side="right") * pixel_area_arcsec2 / 3600**2

    return area


def source_counts(flux_jy: np.ndarray, area: Callable[[np.ndarray], np.ndarray] | float, bins: np.ndarray, completeness: Callable[[np.ndarray], np.ndarray] | None = None, min_completeness: float = 0.5) -> Table:
    """Euclidean-normalised differential counts ``S^2.5 dN/dS`` in Jy^1.5 sr⁻¹, with Poisson errors.

    Every source gets the weight ``1/(area × completeness)`` at its own flux. Bins whose completeness is below ``min_completeness`` are NaN, because the correction then dominates. No correction is made for Eddington bias, for resolved sources that are missed
    at a given total flux, or for sources that are split into several entries; together they can change the faint counts by tens of per cent.
    """
    s, bins = np.asarray(flux_jy, float), np.asarray(bins, float)
    a = (lambda x: np.full(np.shape(x), float(area))) if np.isscalar(area) else area
    c = completeness or (lambda x: np.ones(np.shape(x)))
    sr = (np.pi / 180) ** 2
    rows = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        k = (s >= lo) & (s < hi)
        mid = np.sqrt(lo * hi)
        n = int(k.sum())
        cm, am = float(c(np.array([mid]))[0]), float(a(np.array([mid]))[0])
        if cm < min_completeness or am <= 0:
            rows.append((mid, lo, hi, n, cm, np.nan, np.nan, np.nan))
            continue
        w = 1 / (a(s[k]) * c(s[k])) if n else np.array([])
        eff = n / w.sum() if n else am * cm
        l, h = poisson_interval(n)
        f = mid**2.5 / (hi - lo) / eff / sr
        rows.append((mid, lo, hi, n, cm, n * f, (n - l) * f, (h - n) * f))
    t = Table(rows=rows, names=("flux", "flux_lo", "flux_hi", "n", "completeness", "counts", "e_minus", "e_plus"))
    for x in ("flux", "flux_lo", "flux_hi"):
        t[x].unit = "Jy"
    for x in ("counts", "e_minus", "e_plus"):
        t[x].unit = "Jy1.5 / sr"
    return t


def luminosity_function(lum: np.ndarray, z: np.ndarray, flux_limit_jy: float, freq_obs: float, freq_rest: float, alpha: np.ndarray | float, area_deg2: float, z_range: tuple[float, float], bins_log10: np.ndarray,
                        cosmology=None, completeness: Callable[[np.ndarray], np.ndarray] | None = None) -> Table:
    """Luminosity function per dex (Mpc⁻³ dex⁻¹) with the 1/Vmax method (Schmidt 1968) for a radio flux limit.

    Assumes no evolution within ``z_range``; ``v_over_vmax`` tests that and should average 0.5. Any optical limit of the redshift survey is not included and would make Vmax too large.
    """
    from astropy.cosmology import Planck18

    from achird_radio.multiwavelength.sed import radio_luminosity

    cos = cosmology or Planck18
    lum, z = np.asarray(lum, float), np.asarray(z, float)
    al = np.broadcast_to(np.asarray(alpha, float), lum.shape)
    zz = np.linspace(max(z_range[0], 1e-4), z_range[1], 2000)
    vol = cos.comoving_volume(zz).value * area_deg2 * (np.pi / 180) ** 2 / (4 * np.pi)
    unit = np.array([radio_luminosity(1.0, freq_obs, freq_rest, 0.0, zz, cos)])[0]
    phi, v1 = np.zeros(len(lum)), np.full(len(lum), np.nan)
    for i in range(len(lum)):
        if not z_range[0] <= z[i] <= z_range[1]:
            continue
        s = lum[i] / (unit * (1 + zz) ** -al[i] * (freq_rest / freq_obs) ** al[i])
        w = (s >= flux_limit_jy).astype(float) * (completeness(s) if completeness else 1.0)
        dv = np.diff(vol) * 0.5 * (w[1:] + w[:-1])
        vm = dv.sum()
        if vm > 0:
            phi[i] = 1 / vm
            v1[i] = np.interp(z[i], zz, np.r_[0, np.cumsum(dv)]) / vm
    rows = []
    x = np.log10(lum)
    for lo, hi in zip(bins_log10[:-1], bins_log10[1:]):
        k = (x >= lo) & (x < hi) & (phi > 0)
        n = int(k.sum())
        p, d = phi[k].sum() / (hi - lo), hi - lo
        l, h = poisson_interval(n)
        eff = np.sqrt((phi[k] ** 2).sum()) / d if n else np.nan
        rows.append(((lo + hi) / 2, n, p, p * (n - l) / n if n else np.nan, p * (h - n) / n if n else np.nan, eff, np.nanmean(v1[k]) if n else np.nan))
    return Table(rows=rows, names=("log_lum", "n", "phi", "e_minus", "e_plus", "e_weights", "v_over_vmax"))


def kaplan_meier(value: np.ndarray, upper_limit: np.ndarray) -> Table:
    """Cumulative distribution ``P(X ≤ x)`` of a sample with upper limits (Feigelson & Nelson 1985), with Greenwood errors.

    Valid when the limits are unrelated to the true values. In a flux-limited sample of luminosities they usually are related, so be careful there. The curve stops at the lowest detection; what lies below it is unknown.
    """
    v, lim = np.asarray(value, float), np.asarray(upper_limit, bool)
    if (~lim).sum() < 2:
        raise InvalidDataError("At least two detections are needed.")
    # Left-censored data become right-censored ones when the axis is reversed. A limit equal to a detection counts as still at risk.
    d = np.unique(v[~lim])[::-1]
    s, var, rows = 1.0, 0.0, []
    for x in d:
        n = int((v <= x).sum())  # limits above x say nothing about values below x
        k = int(((v == x) & ~lim).sum())
        rows.append((x, s, s * np.sqrt(var)))  # P(X <= x)
        s *= 1 - k / n
        var += k / (n * (n - k)) if n > k else 0.0
    t = Table(rows=rows[::-1], names=("x", "cdf", "e_cdf"))
    t.meta.update(n_detected=int((~lim).sum()), n_limits=int(lim.sum()), below_lowest_detection=s)
    return t


def km_median(t: Table) -> float:
    """Median of a Kaplan-Meier estimate; NaN when more than half of the sample lies below the lowest detection."""
    c, x = np.asarray(t["cdf"]), np.asarray(t["x"])
    if t.meta["below_lowest_detection"] >= 0.5:
        return float("nan")
    return float(x[np.argmax(c >= 0.5)])
