"""Evaluation splits (docs/protocol_benchmark.md, section 5).

Four schemes, all returning one fold index per variant: `random` (the inflated reference), `gene`
(primary), `family` (connected components of a gene-similarity graph) and `temporal`.

The grouped schemes use a greedy balance rather than a shuffle: groups are placed largest first
into whichever fold currently holds the fewest positives, ties broken by fewest variants and then
by fold index. A shuffle of genes whose sizes span three orders of magnitude routinely produces a
fold with no positives at all, which silently breaks both AUPRC and the within-gene metrics.

Greedy placement is deterministic. With `jitter` at 0 the seed only reorders groups of identical
size, so the large genes, which decide the partition, never move and a single run carries no
information about how much the result depends on the partition. `jitter` above 0 perturbs the
placement order multiplicatively (size times exp(jitter * N(0, 1))), which reshuffles groups of
similar size while the balance stays tight. The protocol runs a fixed number of such partitions and
reports their spread next to the bootstrap interval.
"""

from __future__ import annotations

import calendar
import re
from datetime import date

import numpy as np
import polars as pl

#: A ClinVar snapshot label: year and month, nothing else.
_SNAPSHOT = re.compile(r"^\d{4}-(0[1-9]|1[0-2])$")
#: Months in which the quarterly archives are taken (see `rdv.history.quarter_of`).
_SNAPSHOT_MONTHS = (1, 4, 7, 10)


def connected_components(nodes: list[str], edges: list[tuple[str, str]]) -> pl.DataFrame:
    """Union-find over an undirected graph. Returns `node`, `component` (the smallest member).

    Nodes with no edges are their own component, which is what we want: a gene with no homologue
    above the identity threshold is held out alone.
    """
    parent = {n: n for n in nodes}

    def find(x: str) -> str:
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:  # path compression
            parent[x], x = root, parent[x]
        return root

    for a, b in edges:
        if a not in parent or b not in parent:
            continue
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    return pl.DataFrame(
        {"node": nodes, "component": [find(n) for n in nodes]}, schema={"node": pl.Utf8, "component": pl.Utf8}
    ).sort("node")


def balanced_group_folds(groups: pl.DataFrame, k: int, seed: int, jitter: float = 0.0) -> pl.DataFrame:
    """Assign groups to `k` folds, balancing positives then size.

    `groups` needs `group`, `n` and `n_pos`. With `jitter` 0 the seed only breaks ties between
    equal-sized groups, so the result is deterministic and reproducible; the placement itself is
    greedy, not random. With `jitter` above 0 the placement order is perturbed (see module docstring)
    and different seeds give different, equally valid partitions.
    """
    if k < 2:
        raise ValueError("k must be at least 2")
    if groups.height < k:
        raise ValueError("fewer groups (%d) than folds (%d)" % (groups.height, k))
    if jitter < 0:
        raise ValueError("jitter must not be negative")

    rng = np.random.default_rng(seed)
    tie = rng.permutation(groups.height)
    if jitter > 0:
        scale = np.exp(jitter * rng.standard_normal(groups.height))
        keyed = groups.with_columns(
            pl.Series("_tie", tie),
            pl.Series("_kp", groups["n_pos"].to_numpy() * scale),
            pl.Series("_kn", groups["n"].to_numpy() * scale),
        )
        order = keyed.sort(["_kp", "_kn", "_tie"], descending=[True, True, False]).drop("_tie", "_kp", "_kn")
    else:
        order = (
            groups.with_columns(pl.Series("_tie", tie))
            .sort(["n_pos", "n", "_tie"], descending=[True, True, False])
            .drop("_tie")
        )

    pos = np.zeros(k, dtype=np.int64)
    tot = np.zeros(k, dtype=np.int64)
    assignment = np.empty(order.height, dtype=np.int64)
    for i, (n, n_pos) in enumerate(zip(order["n"].to_list(), order["n_pos"].to_list())):
        f = int(np.lexsort((np.arange(k), tot, pos))[0])
        assignment[i] = f
        pos[f] += n_pos
        tot[f] += n
    return order.with_columns(pl.Series("fold", assignment)).select("group", "fold").sort("group")


def _grouped(variants: pl.DataFrame, group_col: str, k: int, seed: int, jitter: float = 0.0) -> pl.Series:
    groups = (
        variants.group_by(group_col)
        .agg(pl.len().cast(pl.Int64).alias("n"), pl.col("y").sum().cast(pl.Int64).alias("n_pos"))
        .rename({group_col: "group"})
    )
    folds = balanced_group_folds(groups, k, seed, jitter)
    joined = variants.join(folds, left_on=group_col, right_on="group", how="left")
    return joined["fold"]


def random_folds(variants: pl.DataFrame, k: int, seed: int) -> pl.Series:
    """Variant-level folds, stratified on the label. The inflated reference, never a result."""
    rng = np.random.default_rng(seed)
    fold = np.empty(variants.height, dtype=np.int64)
    y = variants["y"].to_numpy()
    for cls in (0, 1):
        idx = np.flatnonzero(y == cls)
        idx = idx[rng.permutation(idx.size)]
        fold[idx] = np.arange(idx.size) % k
    return pl.Series("fold", fold)


def gene_folds(variants: pl.DataFrame, k: int, seed: int, jitter: float = 0.0) -> pl.Series:
    """Primary scheme: no gene appears in two folds."""
    return _grouped(variants, "gene", k, seed, jitter)


def family_folds(
    variants: pl.DataFrame, components: pl.DataFrame, k: int, seed: int, jitter: float = 0.0
) -> pl.Series:
    """No gene-similarity component appears in two folds.

    `components` is the output of `connected_components`, mapping gene to component.
    """
    v = variants.join(components.rename({"node": "gene"}), on="gene", how="left")
    if v["component"].null_count():
        missing = v.filter(pl.col("component").is_null())["gene"].unique().to_list()
        raise ValueError("genes missing from the similarity graph: %s" % sorted(missing)[:5])
    return _grouped(v, "component", k, seed, jitter)


def largest_group_share(variants: pl.DataFrame, group_col: str) -> float:
    """Share of variants in the largest group. A component above 1/k of the variants makes one fold
    that component alone, so the protocol checks this before accepting a similarity threshold."""
    if not variants.height:
        return 0.0
    return int(variants.group_by(group_col).len()["len"].max()) / variants.height


def contaminate(fold: pl.Series, frac: float, seed: int) -> pl.Series:
    """A deliberately broken split, for the protocol's negative control.

    Moves each variant, independently with probability `frac`, to a different fold. Applied to a gene
    split it puts some variants of every test gene into training. A leakage probe that does not rise
    on this split cannot be trusted to notice a real leak.
    """
    if not 0.0 <= frac <= 1.0:
        raise ValueError("frac must lie in [0, 1]")
    f = fold.to_numpy().astype(np.int64)
    k = int(f.max()) + 1
    rng = np.random.default_rng(seed)
    move = rng.random(f.size) < frac
    shift = rng.integers(1, k, size=f.size)  # 1 .. k-1, never zero, so a moved variant changes fold
    return pl.Series("fold", np.where(move, (f + shift) % k, f).astype(np.int64))


def _add_months(d: date, n: int) -> date:
    year, month0 = divmod(d.month - 1 + n, 12)
    year += d.year
    month = month0 + 1
    return date(year, month, min(d.day, calendar.monthrange(year, month)[1]))


def first_snapshot_after(day: str) -> str:
    """First quarterly snapshot whose labels were all assigned after `day` (YYYY-MM-DD).

    An entry first confident at snapshot S was labelled during the quarter before S, so the snapshot
    that carries a label assigned just after `day` is up to three months later. Snapshot S is wholly
    after `day` once S is at least `day` plus three months. For 2024-01-01 that is 2024-04, not
    2024-01: the 2024-01 snapshot holds labels from the last quarter of 2023.
    """
    earliest = _add_months(date.fromisoformat(day), 3)
    for k in range(5):
        idx = earliest.month - 1 + k
        year, month = earliest.year + idx // 12, idx % 12 + 1
        if month in _SNAPSHOT_MONTHS and date(year, month, 1) >= earliest:
            return "%04d-%02d" % (year, month)
    raise AssertionError("unreachable: a quarter start lies within five months of any date")


def temporal_split(variants: pl.DataFrame, cutoff: str, date_col: str = "first_confident") -> pl.Series:
    """Train on labels first confident before snapshot `cutoff` (fold 0), test on the rest (fold 1).

    `cutoff` is the first snapshot assigned to the test side, as `YYYY-MM`, and `date_col` holds
    snapshot labels in the same form. Both are checked: comparing `2024-01-01` with `2024-01` as
    strings puts that snapshot on the training side, while comparing `2024-01` with `2024-01` puts it
    on the test side, and nothing downstream would notice. Use `first_snapshot_after` to turn a
    calendar date into the right snapshot.

    Variants with no date are placed in training: an absent date means the label predates the
    snapshot history, never that it is recent.
    """
    if not _SNAPSHOT.match(cutoff):
        raise ValueError(
            "cutoff must be a snapshot label like '2024-04', got %r; use first_snapshot_after() for a date" % cutoff
        )
    d = variants[date_col]
    if d.dtype == pl.Null or d.null_count() == d.len():
        return pl.Series("fold", np.zeros(variants.height, dtype=np.int64))
    if d.dtype != pl.Utf8:
        raise ValueError("%s must hold snapshot labels as strings, got %s" % (date_col, d.dtype))
    present = d.drop_nulls()
    bad = present.filter(~present.str.contains(_SNAPSHOT.pattern))
    if bad.len():
        raise ValueError("%s has values that are not 'YYYY-MM' snapshots: %s" % (date_col, bad.unique().head(3).to_list()))
    after = d.is_not_null() & (d >= cutoff)
    return pl.Series("fold", np.where(after.to_numpy(), 1, 0).astype(np.int64))


def fold_report(variants: pl.DataFrame, fold: pl.Series) -> pl.DataFrame:
    """Per-fold counts, to be checked before any model is fitted.

    A fold with `n_pos` or `n_neg` of zero makes AUPRC undefined and must stop the run.
    """
    return (
        variants.with_columns(fold.alias("fold"))
        .group_by("fold")
        .agg(
            pl.len().cast(pl.Int64).alias("n"),
            pl.col("y").sum().cast(pl.Int64).alias("n_pos"),
            (1 - pl.col("y")).sum().cast(pl.Int64).alias("n_neg"),
            pl.col("gene").n_unique().cast(pl.Int64).alias("n_genes"),
        )
        .sort("fold")
    )


def assert_disjoint(variants: pl.DataFrame, fold: pl.Series, group_col: str) -> None:
    """Raise if any group spans two folds. Cheap, and worth calling on every grouped split."""
    spans = (
        variants.with_columns(fold.alias("fold"))
        .group_by(group_col)
        .agg(pl.col("fold").n_unique().alias("folds"))
        .filter(pl.col("folds") > 1)
    )
    if spans.height:
        raise AssertionError("%d %s span more than one fold" % (spans.height, group_col))
