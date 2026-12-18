"""Precision-recall metrics for the benchmark (docs/protocol_benchmark.md, section 6).

AUPRC is the primary metric because the classes are unbalanced, but its baseline is the prevalence:
two scorers with identical discrimination get different AUPRC on sets with different class mixes
(AUROC 0.90 gives 0.68 at 15% positives and 0.98 at 85%). Any comparison across sets or strata whose
prevalence differs therefore uses `average_precision_at_prevalence`, which reweights the negatives so
that every set is read at the same, stated prevalence.
"""

from __future__ import annotations

import numpy as np


def average_precision(y, score, weight=None) -> float:
    """Average precision: the area under the precision-recall step curve.

    Tied scores form one threshold. `weight` multiplies each row's contribution to the true and false
    positive counts, which is how a prevalence is imposed. Raises when there is nothing to rank.
    """
    y = np.asarray(y).astype(bool)
    s = np.asarray(score, dtype=float)
    w = np.ones(y.size) if weight is None else np.asarray(weight, dtype=float)
    if not (y.size == s.size == w.size):
        raise ValueError("y, score and weight must have the same length")
    if np.isnan(s).any() or np.isnan(w).any():
        raise ValueError("scores and weights must not contain NaN")
    if (w < 0).any():
        raise ValueError("weights must not be negative")
    if not (w[y] > 0).any():
        raise ValueError("no positives: average precision is undefined")

    order = np.argsort(-s, kind="mergesort")
    s, y, w = s[order], y[order], w[order]
    tp = np.cumsum(w * y)
    fp = np.cumsum(w * ~y)
    last = np.r_[np.flatnonzero(np.diff(s) != 0), s.size - 1]  # one point per distinct score
    tp, fp = tp[last], fp[last]
    precision = tp / (tp + fp)
    recall = tp / tp[-1]
    return float(np.sum(np.diff(np.r_[0.0, recall]) * precision))


def average_precision_at_prevalence(y, score, prevalence: float) -> float:
    """Average precision as if the set held `prevalence` positives, whatever it really holds.

    Negatives are weighted by (n_pos / n_neg) * (1 - prevalence) / prevalence, so the weighted
    positive share equals `prevalence`. Recall and the false-positive rate are untouched, so the
    value depends on the scorer's discrimination and on the stated prevalence, not on how the
    evaluation set happened to be composed.
    """
    if not 0.0 < prevalence < 1.0:
        raise ValueError("prevalence must lie strictly between 0 and 1")
    y = np.asarray(y).astype(bool)
    n_pos, n_neg = int(y.sum()), int((~y).sum())
    if n_pos == 0 or n_neg == 0:
        raise ValueError("need both classes to read a set at another prevalence")
    w = np.where(y, 1.0, (n_pos / n_neg) * (1.0 - prevalence) / prevalence)
    return average_precision(y, score, w)
