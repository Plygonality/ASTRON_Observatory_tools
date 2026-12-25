"""One-to-one gated matching of truth positions to detections.

Ported from RomanRecover ``match.py`` (Plygonality, MIT): a rectangular
linear-sum assignment (Hungarian algorithm) on Euclidean separation, gated by
a radius, so one detection cannot recover two injections and duplicate
detections cannot inflate recovery. Ambiguity (truth with >1 detection in
radius) and blending (detection with >1 truth in radius) are flagged.

Change (audit G-02): candidate pairs are found with a KD-tree inside the
radius, and the assignment is solved separately on each connected component
of the pair graph. The cubic solve therefore sees only small local problems
instead of the full dense matrix. Pairs outside the radius never enter it.
Tie-breaking stays deterministic (stable index perturbation far below a pixel).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from achird.core.errors import InvalidDataError


@dataclass(frozen=True)
class MatchResult:
    truth_index: np.ndarray
    detection_index: np.ndarray
    separation: np.ndarray
    n_candidate_detections: np.ndarray  # per truth
    n_candidate_truths: np.ndarray  # per detection

    @property
    def n_matched(self) -> int:
        return int(self.truth_index.size)


def match_positions(truth_xy: np.ndarray, detection_xy: np.ndarray, radius: float,
                    eligible: np.ndarray | None = None) -> MatchResult:
    if not np.isfinite(radius) or radius <= 0:
        raise InvalidDataError(f"Match radius must be positive and finite, got {radius}.")
    truth_xy = np.asarray(truth_xy, dtype=float).reshape(-1, 2)
    det_xy = np.asarray(detection_xy, dtype=float).reshape(-1, 2)
    nt, nd = len(truth_xy), len(det_xy)
    eligible = np.ones(nt, bool) if eligible is None else np.asarray(eligible, bool)
    n_cand_det = np.zeros(nt, int)
    n_cand_truth = np.zeros(nd, int)
    empty = MatchResult(np.array([], int), np.array([], int), np.array([], float), n_cand_det, n_cand_truth)
    good_t = eligible & np.isfinite(truth_xy).all(axis=1)
    good_d = np.isfinite(det_xy).all(axis=1)
    if nt == 0 or nd == 0 or not good_t.any() or not good_d.any():
        return empty
    t_idx = np.flatnonzero(good_t)
    d_idx = np.flatnonzero(good_d)
    tree = cKDTree(det_xy[d_idx])
    rows, cols, dists = [], [], []
    for local_t, hits in enumerate(tree.query_ball_point(truth_xy[t_idx], r=radius)):
        for local_d in hits:
            rows.append(local_t)
            cols.append(local_d)
            dists.append(float(np.hypot(*(truth_xy[t_idx[local_t]] - det_xy[d_idx[local_d]]))))
    if not rows:
        return empty
    rows_a, cols_a, d_a = np.array(rows), np.array(cols), np.array(dists)
    np.add.at(n_cand_det, t_idx[rows_a], 1)
    np.add.at(n_cand_truth, d_idx[cols_a], 1)
    nT, nD = len(t_idx), len(d_idx)
    graph = coo_matrix((np.ones(len(rows_a)), (rows_a, nT + cols_a)), shape=(nT + nD, nT + nD))
    _, labels = connected_components(graph, directed=False)
    keep_t, keep_d, keep_s = [], [], []
    comp_of_pair = labels[rows_a]
    for comp in np.unique(comp_of_pair):
        sel = comp_of_pair == comp
        ut, inv_t = np.unique(rows_a[sel], return_inverse=True)
        ud, inv_d = np.unique(cols_a[sel], return_inverse=True)
        big = radius * 10 + 1.0
        cost = np.full((len(ut), len(ud)), big)
        cost[inv_t, inv_d] = d_a[sel]
        tie = 1e-9 * (np.arange(len(ut))[:, None] * len(ud) + np.arange(len(ud))[None, :]) / max(cost.size, 1)
        r, c = linear_sum_assignment(cost + tie)
        for a, b in zip(r, c):
            if cost[a, b] <= radius:
                keep_t.append(t_idx[ut[a]])
                keep_d.append(d_idx[ud[b]])
                keep_s.append(cost[a, b])
    order = np.argsort(keep_t)
    return MatchResult(np.array(keep_t, int)[order], np.array(keep_d, int)[order],
                       np.array(keep_s, float)[order], n_cand_det, n_cand_truth)
