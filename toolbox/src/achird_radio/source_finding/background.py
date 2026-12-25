"""Local background and noise maps."""

from __future__ import annotations

import numpy as np

from achird_radio.core.errors import InvalidDataError


def rms_map(data: np.ndarray, box: int, step: int | None = None, clip: float = 3.0, n_iter: int = 10, min_fraction: float = 0.2) -> tuple[np.ndarray, np.ndarray]:
    """Background and rms in boxes of ``box`` pixels every ``step`` pixels, interpolated to every pixel.

    Uses the median and standard deviation after sigma clipping. The deviation is corrected for the noise that the clipping
    removes (a 3σ clip lowers it by 1.4 %). A box should be at least 20 beams wide, otherwise sources raise their own noise estimate.
    """
    from scipy.ndimage import zoom
    from scipy.stats import norm

    a = np.asarray(data, float)
    if a.ndim != 2:
        raise InvalidDataError("rms_map works on one plane.")
    step = step or max(1, box // 3)
    if box < 8 or box > 2 * max(a.shape):
        raise InvalidDataError(f"A box of {box} pixels does not suit an image of {a.shape}.")
    corr = np.sqrt(1 - 2 * clip * norm.pdf(clip) / (2 * norm.cdf(clip) - 1))
    cy, cx = (np.linspace(0, n - 1, max(2, int(round((n - 1) / step)) + 1)) for n in a.shape)
    mean, rms = np.full((len(cy), len(cx)), np.nan), np.full((len(cy), len(cx)), np.nan)
    h = box // 2
    for i, y in enumerate(cy.astype(int)):
        for j, x in enumerate(cx.astype(int)):
            v = a[max(0, y - h):y + h + 1, max(0, x - h):x + h + 1]
            size = v.size
            v = v[np.isfinite(v)]
            if len(v) < max(16, min_fraction * size):
                continue
            m, s = np.median(v), 1.4826 * np.median(np.abs(v - np.median(v)))
            for _ in range(n_iter):
                k = np.abs(v - m) <= clip * s
                m2, s2 = np.median(v[k]), v[k].std() / corr
                if abs(s2 - s) < 1e-4 * s:
                    break
                m, s = m2, s2
            mean[i, j], rms[i, j] = m, s
    if not np.isfinite(rms).any():
        raise InvalidDataError("No box has enough valid pixels for a noise estimate.")
    out = []
    for g in (mean, rms):
        bad = ~np.isfinite(g)
        if bad.any():
            from scipy.ndimage import distance_transform_edt

            g = g[tuple(distance_transform_edt(bad, return_distances=False, return_indices=True))]
        z = zoom(g, [n / k for n, k in zip(a.shape, g.shape)], order=1, mode="nearest", grid_mode=False)
        out.append(np.where(np.isfinite(a), z[:a.shape[0], :a.shape[1]], np.nan))
    return out[0], np.maximum(out[1], np.nanmin(rms[rms > 0]) if (rms > 0).any() else 0)
