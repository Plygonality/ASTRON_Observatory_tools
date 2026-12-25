"""Classification with the checks that make its probabilities usable.

A classifier here is always validated on groups it has not seen (for example other fields), calibrated, compared with a trivial baseline, and refuses to give a label for objects unlike the training data.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from achird_radio.core.errors import InvalidDataError, need


@dataclass
class Validation:
    """Scores from grouped cross-validation. ``skill`` compares the Brier score with always predicting the class frequencies: 0 is useless, 1 perfect."""

    balanced_accuracy: float
    balanced_accuracy_error: float  # scatter between folds divided by √folds; folds overlap in training data, so this is a lower bound
    brier: float
    skill: float
    calibration_error: float  # mean absolute difference between predicted probability and observed frequency
    confusion: np.ndarray
    n_groups: int


@dataclass
class TrainedClassifier:
    model: Any
    classes: np.ndarray
    features: tuple[str, ...]
    validation: Validation
    importance: dict[str, float]  # permutation importance on held-out groups
    _median: np.ndarray
    _scale: np.ndarray
    _train: np.ndarray
    _limit: float

    def predict(self, x: np.ndarray, min_probability: float = 0.0) -> dict[str, np.ndarray]:
        """Class, probability, and whether the object resembles the training set. Objects that do not, or with a lower probability than asked, get the class ``"unknown"``."""
        x = np.atleast_2d(np.asarray(x, float))
        if x.shape[1] != len(self.features):
            raise InvalidDataError(f"The model needs {len(self.features)} features: {self.features}.")
        fin = np.isfinite(x).all(1)
        p = np.full((len(x), len(self.classes)), np.nan)
        near = np.zeros(len(x), bool)
        if fin.any():
            p[fin] = self.model.predict_proba(x[fin])
            near[fin] = _knn((x[fin] - self._median) / self._scale, self._train) <= self._limit
        top = np.where(fin, np.nanmax(np.where(np.isfinite(p), p, -1), 1), np.nan)
        lab = np.where(fin & near & (np.nan_to_num(top) >= min_probability), self.classes[np.argmax(np.nan_to_num(p), 1)].astype(str), "unknown")
        return {"class": lab, "probability": top, "in_domain": near, "probabilities": p}


def _knn(q: np.ndarray, ref: np.ndarray, k: int = 5, skip_self: bool = False) -> np.ndarray:
    from scipy.spatial import cKDTree

    return cKDTree(ref).query(q, k + skip_self)[0][:, -1]


def train(x: np.ndarray, y: Sequence, groups: Sequence, features: Sequence[str], n_splits: int = 5, domain_quantile: float = 0.99, seed: int = 0, n_trees: int = 300) -> TrainedClassifier:
    """Train a calibrated random forest and validate it on unseen groups.

    ``groups`` marks rows that belong together, such as the field, the observation or the source. Rows of one group in both training and test data make scores look better than they are. Labels are only as good as the training catalogue, and probabilities hold for its mix of classes.
    """
    need("sklearn", "stats", "machine learning")
    from sklearn.calibration import CalibratedClassifierCV
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.inspection import permutation_importance
    from sklearn.metrics import balanced_accuracy_score, confusion_matrix
    from sklearn.model_selection import StratifiedGroupKFold

    x, y, g = np.asarray(x, float), np.asarray(y), np.asarray(groups)
    if not np.isfinite(x).all():
        raise InvalidDataError("The features contain missing values. Decide how to treat them before training; filling them in silently hides a selection effect.")
    cls, cnt = np.unique(y, return_counts=True)
    ng = len(np.unique(g))
    if len(cls) < 2 or cnt.min() < 10 * n_splits:
        raise InvalidDataError(f"Every class needs at least {10 * n_splits} examples; found {dict(zip(cls.tolist(), cnt.tolist()))}.")
    if ng < n_splits:
        raise InvalidDataError(f"{ng} groups are too few for {n_splits} folds.")

    def make() -> Any:
        rf = RandomForestClassifier(n_trees, min_samples_leaf=3, class_weight=None, random_state=seed, n_jobs=1)
        return CalibratedClassifierCV(rf, method="sigmoid", cv=3)

    p = np.zeros((len(x), len(cls)))
    acc, imp = [], []
    for tr, te in StratifiedGroupKFold(n_splits, shuffle=True, random_state=seed).split(x, y, g):
        m = make().fit(x[tr], y[tr])
        p[te] = m.predict_proba(x[te])
        acc.append(balanced_accuracy_score(y[te], cls[np.argmax(p[te], 1)]))
        imp.append(permutation_importance(m, x[te], y[te], scoring="balanced_accuracy", n_repeats=3, random_state=seed).importances_mean)
    onehot = (y[:, None] == cls).astype(float)
    brier = float(np.mean(((p - onehot) ** 2).sum(1)))
    base = float(np.mean(((onehot.mean(0) - onehot) ** 2).sum(1)))
    q, t = p.ravel(), onehot.ravel()
    b = np.clip((q * 10).astype(int), 0, 9)
    ece = sum(abs(q[b == k].mean() - t[b == k].mean()) * (b == k).mean() for k in range(10) if (b == k).any())
    val = Validation(float(np.mean(acc)), float(np.std(acc, ddof=1) / np.sqrt(n_splits)), brier, 1 - brier / base, float(ece), confusion_matrix(y, cls[np.argmax(p, 1)], labels=cls), ng)
    med = np.median(x, 0)
    sc = np.maximum(1.4826 * np.median(np.abs(x - med), 0), 1e-12 + 0.01 * np.std(x, 0))
    z = (x - med) / sc
    return TrainedClassifier(make().fit(x, y), cls, tuple(features), val, dict(zip(features, np.mean(imp, 0).round(4).tolist())), med, sc, z, float(np.quantile(_knn(z, z, skip_self=True), domain_quantile)))
