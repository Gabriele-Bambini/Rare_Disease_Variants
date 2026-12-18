"""The circularity decomposition and its decision rules (docs/protocol_benchmark.md, sections 8 and 10).

A cumulative ablation (remove the endorsed predictors, then allele frequency, then gene-level
features) gives a different number for each group under a different order whenever groups overlap:
AlphaMissense is trained on population frequency and REVEL embeds conservation, so whichever of
`pred_`, `af_` and `cons_` is removed first looks small. Two things guard against reporting an
order as if it were a fact:

* `shapley` averages a group's marginal contribution over every order, from the metric of every
  subset of groups (a full table of 2^n models, n at most about ten).
* `marginal_range` returns the smallest and largest contribution the group can have in any context,
  so the cumulative term is always quoted with the range it could have taken.

Nothing here fits a model. The caller fits one model per subset and passes the metric in.
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Mapping, Sequence

from rdv.metrics import minimum_detectable_effect


def _subsets(players: Sequence[str]):
    for r in range(len(players) + 1):
        for combo in itertools.combinations(players, r):
            yield frozenset(combo)


def _check(value: Mapping[frozenset[str], float], players: Sequence[str]) -> None:
    if len(set(players)) != len(players):
        raise ValueError("duplicate players")
    if len(players) > 12:
        raise ValueError("2^%d models is not a decomposition anyone will fit; merge groups first" % len(players))
    missing = [s for s in _subsets(players) if s not in value]
    if missing:
        names = ["{" + ",".join(sorted(m)) + "}" for m in missing[:3]]
        raise KeyError("metric missing for %d subsets, e.g. %s" % (len(missing), ", ".join(names)))


def shapley(value: Mapping[frozenset[str], float], players: Sequence[str]) -> dict[str, float]:
    """Shapley value of each group: its marginal contribution averaged over all orders.

    `value[S]` is the metric of the model that uses exactly the groups in S; `value[frozenset()]` is
    the baseline (a model with no features). The values add up to `value[all] - value[empty]`.
    """
    _check(value, players)
    n = len(players)
    out = {}
    for p in players:
        others = [q for q in players if q != p]
        total = 0.0
        for s in _subsets(others):
            weight = math.factorial(len(s)) * math.factorial(n - len(s) - 1) / math.factorial(n)
            total += weight * (value[s | {p}] - value[s])
        out[p] = total
    return out


def marginal_range(
    value: Mapping[frozenset[str], float], players: Sequence[str], player: str
) -> tuple[float, float]:
    """Smallest and largest gain from adding `player` to any subset of the others.

    A cumulative-waterfall term for this group is one of these gains, picked by the removal order.
    """
    _check(value, players)
    others = [q for q in players if q != player]
    gains = [value[s | {player}] - value[s] for s in _subsets(others)]
    return min(gains), max(gains)


def waterfall(
    value: Mapping[frozenset[str], float], players: Sequence[str], order: Sequence[str]
) -> list[tuple[str, float]]:
    """Cumulative ablation: start from all groups and remove `order` one at a time.

    The term for each removed group is the drop in the metric it causes at that point. The terms add
    up to the metric of the full model minus the metric after every group in `order` is gone.
    """
    present = frozenset(players)
    if set(order) - present or len(set(order)) != len(order):
        raise ValueError("order must list distinct groups drawn from players")
    current = present
    terms = []
    for g in order:
        smaller = current - {g}
        terms.append((g, value[current] - value[smaller]))
        current = smaller
    return terms


def combined_interval(point: float, boot_low: float, boot_high: float, partition_sd: float) -> tuple[float, float, float]:
    """Normal-approximation interval that adds the spread across partitions to the bootstrap error.

    The gene bootstrap resamples the test genes of one partition; it knows nothing about how the
    result moves when the genes are dealt into folds differently. Returns (low, high, se_total).
    """
    if boot_high < boot_low:
        raise ValueError("bootstrap interval is inverted")
    se_boot = (boot_high - boot_low) / (2 * 1.96)
    se = math.sqrt(se_boot**2 + partition_sd**2)
    return point - 1.96 * se, point + 1.96 * se, se


def is_material(point: float, low: float, high: float, floor: float = 0.01) -> bool:
    """A decomposition term is material if its interval excludes zero and |point| reaches the floor."""
    return (low > 0.0 or high < 0.0) and abs(point) >= floor


def detectable(se: float) -> float:
    """The smallest term this design could have told apart from zero (80% power, two-sided 5%).

    A term below this is reported as 'below detectability', which is not the same as 'zero'.
    """
    return minimum_detectable_effect(se)


def equivalent(low: float, high: float, margin: float) -> bool:
    """True if the whole interval lies inside (-margin, +margin): equivalence, not a failure to reject.

    'The difference is not significant' says nothing when the interval is wide; with few assays it is
    always wide. Calling two models close requires the interval to be narrow enough to rule out a gap
    of `margin`.
    """
    if high < low:
        raise ValueError("interval is inverted")
    if margin <= 0:
        raise ValueError("margin must be positive")
    return low > -margin and high < margin
