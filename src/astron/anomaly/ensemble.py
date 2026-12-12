"""Anomaly ranking: several detectors plus transparent rule flags.

What the numbers mean
---------------------
Every score here is a **within-dataset ranking**. It says how unusual a source
is *compared with the other sources in the same catalogue*, under the chosen
features. It is not a probability that a source is astrophysically new, and
the most unusual source in a catalogue of ordinary stars still ranks first
(NGRST audit A-10). Candidate selection never uses one score alone
(mandate 7.5): :func:`select_candidates` combines the ensemble rank with
explicit, named rules, and every candidate carries its reasons.

Detectors
---------
* Isolation Forest (ported from NGRST ``score.py``; 200 trees, seed recorded).
* Local Outlier Factor (density-based, k = min(20, n−1)).
* Robust Mahalanobis distance (Minimum Covariance Determinant).
* Rank aggregation: mean of the three percentile ranks → ``anomaly_rank``.

Features (standardised): log flux, log area, axis ratio, eccentricity, Gini,
concentration, FWHM relative to the PSF, peak/flux fraction. Rows with
non-finite features or SNR below ``min_snr`` are not scored (left NaN).

Rule flags (each is an INFERRED label with a stated threshold):
``SHARPER_THAN_PSF`` (fwhm/psf < 0.6 or peak fraction > 2× that of a point
source → possible cosmic ray / hot pixel; for undersampled PSFs the expected
peak fraction approaches 1 and the test correctly stops firing, which fixes
RomanArtifactLens finding C-03),
``HIGHLY_ELONGATED`` (elongation > 4), ``EXTENDED_LOW_SURFACE_BRIGHTNESS``
(area in the top 1 % and peak/flux in the bottom 10 %), ``DQ_AFFECTED``
(masked pixels inside the segment), ``EDGE`` (touches border or mask).
Science rules require SNR ≥ ``min_snr`` and no edge contact.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from sklearn.covariance import MinCovDet
from sklearn.ensemble import IsolationForest
from sklearn.neighbors import LocalOutlierFactor
from sklearn.preprocessing import StandardScaler

logger = logging.getLogger(__name__)

MIN_TRAINING_ROWS = 15


@dataclass
class AnomalyConfig:
    min_snr: float = 5.0
    seed: int = 42
    n_estimators: int = 200
    top_n: int = 25
    rank_threshold: float = 97.0
    sharp_ratio: float = 0.6
    sharp_peak_ratio: float = 2.0
    elongation_threshold: float = 4.0
    detectors: tuple[str, ...] = ("isolation_forest", "local_outlier_factor", "robust_mahalanobis")
    notes: list[str] = field(default_factory=list)


def feature_frame(catalog: pd.DataFrame) -> pd.DataFrame:
    def num(name):
        return pd.to_numeric(catalog.get(name, pd.Series(np.nan, index=catalog.index)), errors="coerce").to_numpy(float)

    flux, area, maxv = num("segment_flux"), num("area"), num("max_value")
    a, b = num("semimajor_axis"), num("semiminor_axis")
    with np.errstate(divide="ignore", invalid="ignore"):
        feats = pd.DataFrame({
            "log_flux": np.where(flux > 0, np.log10(flux), np.nan),
            "log_area": np.where(area > 0, np.log10(area), np.nan),
            "axis_ratio": np.where(a > 0, b / a, np.nan),
            "eccentricity": num("eccentricity"),
            "gini": num("gini"),
            "concentration": num("concentration"),
            "peak_fraction": np.where(flux > 0, maxv / flux, np.nan),
        }, index=catalog.index)
    ratio = num("fwhm_over_psf")
    if np.isfinite(ratio).sum() > 0:
        feats["log_fwhm_over_psf"] = np.where(ratio > 0, np.log10(ratio), np.nan)
    return feats


def score(catalog: pd.DataFrame, config: AnomalyConfig | None = None) -> tuple[pd.DataFrame, dict]:
    config = config or AnomalyConfig()
    out = catalog.copy()
    for column in ("score_isolation_forest", "score_lof", "score_mahalanobis", "anomaly_rank"):
        out[column] = np.nan
    feats = feature_frame(out)
    snr = pd.to_numeric(out.get("snr"), errors="coerce").to_numpy(float)
    finite = np.isfinite(feats.to_numpy(float))
    usable = finite.all(axis=1) & np.isfinite(snr) & (snr >= config.min_snr)
    status = np.full(len(out), "RANKED", dtype=object)
    low = ~(np.isfinite(snr) & (snr >= config.min_snr))
    status[low] = f"NOT_RANKED: SNR below {config.min_snr:g}"
    for i in np.flatnonzero(~low & ~finite.all(axis=1)):
        bad = [c for c, ok in zip(feats.columns, finite[i]) if not ok]
        status[i] = "NOT_RANKED: undefined feature " + ",".join(bad)
    out["rank_status"] = status
    info = {"features": list(feats.columns), "n_scored": int(usable.sum()), "config": {
        k: v for k, v in config.__dict__.items() if k != "notes"},
        "interpretation": "Percentile ranks within this catalogue. Not probabilities of discovery."}
    if usable.sum() < MIN_TRAINING_ROWS:
        info["status"] = f"NOT_SCORED: {int(usable.sum())} usable sources < {MIN_TRAINING_ROWS}"
        out.loc[usable, "rank_status"] = "NOT_RANKED: too few sources to rank"
        logger.warning(info["status"])
        out["rule_flags"] = _rules(out, config)
        return out, info
    X = StandardScaler().fit_transform(feats.loc[usable].to_numpy(float))
    ranks = []
    iso = IsolationForest(n_estimators=config.n_estimators, random_state=config.seed, n_jobs=1).fit(X)
    s_iso = -iso.decision_function(X)
    out.loc[usable, "score_isolation_forest"] = s_iso
    ranks.append(pd.Series(s_iso).rank(pct=True).to_numpy())
    k = int(min(20, usable.sum() - 1))
    lof = LocalOutlierFactor(n_neighbors=k)
    lof.fit(X)
    s_lof = -lof.negative_outlier_factor_
    out.loc[usable, "score_lof"] = s_lof
    ranks.append(pd.Series(s_lof).rank(pct=True).to_numpy())
    try:
        mcd = MinCovDet(random_state=config.seed).fit(X)
        s_mah = np.sqrt(mcd.mahalanobis(X))
        out.loc[usable, "score_mahalanobis"] = s_mah
        ranks.append(pd.Series(s_mah).rank(pct=True).to_numpy())
    except (ValueError, np.linalg.LinAlgError) as exc:  # singular covariance
        info["mahalanobis_status"] = f"NOT_COMPUTED: {exc}"
    out.loc[usable, "anomaly_rank"] = np.mean(ranks, axis=0) * 100.0
    out["rule_flags"] = _rules(out, config)
    info["status"] = "SCORED"
    info["n_detectors_combined"] = len(ranks)
    return out, info


def _rules(frame: pd.DataFrame, config: AnomalyConfig) -> list[str]:
    def num(name):
        return pd.to_numeric(frame.get(name, pd.Series(np.nan, index=frame.index)), errors="coerce")

    ratio, elong, area, flux, maxv = num("fwhm_over_psf"), num("elongation"), num("area"), num("segment_flux"), num("max_value")
    pf_ratio, snr = num("peak_fraction_over_psf"), num("snr")
    peak_frac = maxv / flux.where(flux > 0)
    area_hi = area.quantile(0.99) if area.notna().sum() >= 20 else np.inf
    pf_lo = peak_frac.quantile(0.10) if peak_frac.notna().sum() >= 20 else -np.inf
    flags = []
    for i in frame.index:
        f = []
        significant = snr.get(i, np.nan) >= config.min_snr
        edge = bool(frame.at[i, "touches_edge"]) if "touches_edge" in frame else False
        if significant and (ratio.get(i, np.nan) < config.sharp_ratio or pf_ratio.get(i, np.nan) > config.sharp_peak_ratio):
            f.append("SHARPER_THAN_PSF")
        if significant and not edge and elong.get(i, np.nan) > config.elongation_threshold:
            f.append("HIGHLY_ELONGATED")
        if significant and not edge and area.get(i, np.nan) >= area_hi and peak_frac.get(i, np.nan) <= pf_lo:
            f.append("EXTENDED_LOW_SURFACE_BRIGHTNESS")
        if int(frame.at[i, "n_masked_pixels"]) > 0 if "n_masked_pixels" in frame else False:
            f.append("DQ_AFFECTED")
        if edge:
            f.append("EDGE")
        flags.append(";".join(f))
    return flags


SCIENCE_RULES = {"HIGHLY_ELONGATED", "EXTENDED_LOW_SURFACE_BRIGHTNESS"}
ARTEFACT_RULES = {"SHARPER_THAN_PSF", "DQ_AFFECTED", "EDGE"}


def select_candidates(scored: pd.DataFrame, config: AnomalyConfig | None = None) -> pd.DataFrame:
    """Rows worth a human look, each with ``selection_reasons``.

    A row is selected if (a) its ensemble rank ≥ ``rank_threshold`` and it is
    among the ``top_n`` ranks, or (b) a science rule fired. Artefact rules are
    *not* selection reasons on their own; they are carried as warnings so a
    DQ-affected source is still reviewed if selected by (a) or (b).
    """
    config = config or AnomalyConfig()
    rank = pd.to_numeric(scored["anomaly_rank"], errors="coerce")
    top = rank.nlargest(config.top_n).index
    reasons = {}
    for i in scored.index:
        r = []
        if i in top and rank[i] >= config.rank_threshold:
            r.append(f"ENSEMBLE_RANK_{rank[i]:.1f}")
        flags = set(filter(None, str(scored.at[i, "rule_flags"]).split(";")))
        r.extend(sorted(flags & SCIENCE_RULES))
        if r:
            reasons[i] = r
    selected = scored.loc[list(reasons)].copy()
    selected["selection_reasons"] = [";".join(reasons[i]) for i in selected.index]
    selected["artefact_warnings"] = [
        ";".join(sorted(set(filter(None, str(f).split(";"))) & ARTEFACT_RULES)) for f in selected["rule_flags"]
    ]
    return selected.sort_values("anomaly_rank", ascending=False, na_position="last")
