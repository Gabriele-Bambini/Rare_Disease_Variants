"""Evaluation splits (docs/protocol_benchmark.md, section 5).

Four schemes, all returning one fold index per variant: `random` (the inflated reference), `gene`
(primary), `family` (connected components of a gene-similarity graph) and `temporal`.

The grouped schemes use a greedy balance rather than a shuffle: groups are placed largest first
into whichever fold currently holds the fewest positives, ties broken by fewest variants and then
by fold index. A shuffle of genes whose sizes span three orders of magnitude routinely produces a
fold with no positives at all, which silently breaks both AUPRC and the within-gene metrics.
"""

from __future__ import annotations

import numpy as np
import polars as pl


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


def balanced_group_folds(groups: pl.DataFrame, k: int, seed: int) -> pl.DataFrame:
    """Assign groups to `k` folds, balancing positives then size.

    `groups` needs `group`, `n` and `n_pos`. The seed only breaks ties between equal-sized groups,
    so the result is deterministic and reproducible; the placement itself is greedy, not random.
    """
    if k < 2:
        raise ValueError("k must be at least 2")
    if groups.height < k:
        raise ValueError("fewer groups (%d) than folds (%d)" % (groups.height, k))

    rng = np.random.default_rng(seed)
    jitter = rng.permutation(groups.height)
    order = (
        groups.with_columns(pl.Series("_tie", jitter))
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


def _grouped(variants: pl.DataFrame, group_col: str, k: int, seed: int) -> pl.Series:
    groups = (
        variants.group_by(group_col)
        .agg(pl.len().cast(pl.Int64).alias("n"), pl.col("y").sum().cast(pl.Int64).alias("n_pos"))
        .rename({group_col: "group"})
    )
    folds = balanced_group_folds(groups, k, seed)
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


def gene_folds(variants: pl.DataFrame, k: int, seed: int) -> pl.Series:
    """Primary scheme: no gene appears in two folds."""
    return _grouped(variants, "gene", k, seed)


def family_folds(variants: pl.DataFrame, components: pl.DataFrame, k: int, seed: int) -> pl.Series:
    """No gene-similarity component appears in two folds.

    `components` is the output of `connected_components`, mapping gene to component.
    """
    v = variants.join(components.rename({"node": "gene"}), on="gene", how="left")
    if v["component"].null_count():
        missing = v.filter(pl.col("component").is_null())["gene"].unique().to_list()
        raise ValueError("genes missing from the similarity graph: %s" % sorted(missing)[:5])
    return _grouped(v, "component", k, seed)


def temporal_split(variants: pl.DataFrame, cutoff: str, date_col: str = "first_confident") -> pl.Series:
    """Train on labels confident before `cutoff` (fold 0), test on the rest (fold 1).

    Variants with no date are placed in training: an absent date means the label predates the
    snapshot history, never that it is recent.
    """
    d = variants[date_col]
    after = (d.is_not_null()) & (d.cast(pl.Utf8) >= cutoff)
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
