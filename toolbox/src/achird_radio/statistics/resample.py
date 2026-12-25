"""Bootstrap intervals, permutation tests and multiple-testing control."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

from achird_radio.core.errors import InvalidDataError


def bootstrap(data: np.ndarray, statistic: Callable[..., np.ndarray], n: int = 2000, confidence: float = 0.95, seed: int = 0) -> dict[str, np.ndarray]:
    """Statistic with its standard error and percentile interval. Resamples rows, so pass related columns together. Unreliable for extremes and for fewer than about 20 rows."""
    d = np.asarray(data)
    if len(d) < 3:
        raise InvalidDataError("A bootstrap needs at least 3 rows.")
    r = np.random.default_rng(seed)
    b = np.array([statistic(d[r.integers(0, len(d), len(d))]) for _ in range(n)])
    a = 100 * (1 - confidence) / 2
    return {"value": np.asarray(statistic(d)), "error": b.std(0, ddof=1), "low": np.percentile(b, a, 0), "high": np.percentile(b, 100 - a, 0)}


def permutation_test(a: np.ndarray, b: np.ndarray, statistic: Callable[[np.ndarray, np.ndarray], float] | None = None, n: int = 9999, seed: int = 0) -> float:
    """Two-sided p-value that two samples come from the same distribution. Never returns 0: the smallest value is 1/(n+1)."""
    f = statistic or (lambda x, y: float(np.mean(x) - np.mean(y)))
    r = np.random.default_rng(seed)
    z, k = np.concatenate([a, b]), len(a)
    obs = abs(f(np.asarray(a), np.asarray(b)))
    hits = 0
    for _ in range(n):
        p = r.permutation(z)
        hits += abs(f(p[:k], p[k:])) >= obs * (1 - 1e-12)
    return (hits + 1) / (n + 1)


def benjamini_hochberg(p: np.ndarray, rate: float = 0.05) -> np.ndarray:
    """Which tests to accept so that the expected fraction of false ones is at most ``rate`` (Benjamini & Hochberg 1995). NaN is never accepted."""
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    m = int(ok.sum())
    out = np.zeros(len(p), bool)
    if m == 0:
        return out
    s = np.sort(p[ok])
    k = np.nonzero(s <= rate * np.arange(1, m + 1) / m)[0]
    if len(k):
        out[ok] = p[ok] <= s[k[-1]]
    return out
