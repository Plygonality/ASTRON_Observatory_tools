"""Binomial intervals for completeness, ported from RomanRecover ``metrics.py``.

Completeness ``k/n`` is treated as a binomial proportion of independent
trials. Blending and a shared threshold violate independence, so the
intervals are descriptive. The Wilson interval is the one to quote;
Clopper–Pearson is reported beside it. ``n = 0`` leaves completeness undefined.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import beta, norm

from astron.core.errors import InvalidDataError

Z95 = float(norm.ppf(0.975))


def _check(k: int, n: int) -> None:
    if n < 0 or k < 0 or k > n:
        raise InvalidDataError(f"Binomial counts must satisfy 0 <= k <= n, got k={k}, n={n}.")


def wilson_interval(k: int, n: int, z: float = Z95) -> tuple[float, float] | None:
    _check(k, n)
    if n == 0:
        return None
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return float(max(0.0, centre - half)), float(min(1.0, centre + half))


def clopper_pearson_interval(k: int, n: int, alpha: float = 0.05) -> tuple[float, float] | None:
    _check(k, n)
    if n == 0:
        return None
    lo = 0.0 if k == 0 else float(beta.ppf(alpha / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - alpha / 2, k + 1, n - k))
    return lo, hi


def completeness(k: int, n: int) -> dict:
    w = wilson_interval(k, n)
    cp = clopper_pearson_interval(k, n)
    return {
        "recovered": int(k),
        "eligible": int(n),
        "completeness": None if n == 0 else k / n,
        "status": "UNDEFINED" if n == 0 else "DEFINED",
        "wilson_95": None if w is None else list(w),
        "clopper_pearson_95": None if cp is None else list(cp),
    }
