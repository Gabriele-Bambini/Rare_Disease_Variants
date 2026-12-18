"""Gene set selection for the benchmark (docs/protocol_benchmark.md, section 2).

The brief asks for 300 to 600 rare-disease genes. Choosing them by hand, or by taking the top N,
would let the final count be picked after seeing results. Instead `select` applies a ladder on the
minimum number of confident missense variants per gene and stops at the first rung that lands in
range, so the data fixes the count. The rung that was used is returned, not inferred later.

The rule looks at how many confident variants a gene has and never at how they split between
classes. Requiring a minimum per class (the first draft did, with 3) conditions the selection on the
very quantity the gene-shortcut term measures: it forces every gene's pathogenic fraction into a
band that narrows as the threshold falls (0.3 to 0.7 at ten variants) and so makes the gene prior
less informative than it is in ClinVar. `min_per_class` stays as an option for a sensitivity run and
defaults to 0, which is what the protocol requires.
"""

from __future__ import annotations

from dataclasses import dataclass

import polars as pl

#: Rungs tried in order, as fixed by the protocol: start at 10 and raise by 5 while the set is too
#: large. The text says "by 5", so the code does too; a coarser ladder would silently pick a
#: different gene set from the one the team signed.
UP_LADDER = tuple(range(10, 105, 5))
#: Looser minima, tried only if 10 already yields too few genes.
DOWN_LADDER = (8, 6, 5)


@dataclass(frozen=True)
class Selection:
    """The outcome of the ladder, with everything needed to reproduce and report it."""

    genes: pl.DataFrame
    min_total: int
    min_per_class: int
    n_genes: int
    in_range: bool
    reason: str

    def require_in_range(self) -> "Selection":
        """Stop the run if no rung landed in range.

        The protocol gives the program no discretion here: a set outside [300, 600] is a decision for
        the team, recorded in the pull request before anything is fitted, never a silent fallback.
        """
        if not self.in_range:
            raise ValueError("gene set is out of range, the team must decide: " + self.reason)
        return self


def confident_counts(labelled: pl.DataFrame) -> pl.DataFrame:
    """Per-gene counts of confident missense variants.

    `labelled` needs `gene` and `y` (1 = P/LP, 0 = B/LB), already filtered to the review-star floor
    and to the missense universe. Returns one row per gene with `n_path`, `n_benign`, `n_total`.
    """
    return (
        labelled.group_by("gene")
        .agg(
            pl.col("y").sum().cast(pl.Int64).alias("n_path"),
            (1 - pl.col("y")).sum().cast(pl.Int64).alias("n_benign"),
        )
        .with_columns((pl.col("n_path") + pl.col("n_benign")).alias("n_total"))
        .sort("gene")
    )


def _eligible(counts: pl.DataFrame, min_total: int, min_per_class: int) -> pl.DataFrame:
    return counts.filter(
        (pl.col("n_total") >= min_total)
        & (pl.col("n_path") >= min_per_class)
        & (pl.col("n_benign") >= min_per_class)
    )


def select(
    counts: pl.DataFrame,
    eligible_genes: list[str] | set[str] | pl.Series | None = None,
    *,
    min_per_class: int = 0,
    low: int = 300,
    high: int = 600,
) -> Selection:
    """Apply the protocol's ladder and return the chosen gene set.

    `counts` comes from `confident_counts`. `eligible_genes` restricts to genes that passed the
    earlier filters (PanelApp green, MANE Select, UniProt canonical); None means all of `counts`.

    The ladder: try `min_total` = 10. While more than `high` genes qualify, step up by 5. If 10
    already gives fewer than `low`, step down through 8, 6, 5 and stop at the first value reaching
    `low`. If no rung lands in [low, high], return the closest attempt with `in_range` False, so the
    team sees the problem rather than a silently truncated set; call `require_in_range` on the
    result to turn that into an error.
    """
    if eligible_genes is not None:
        keep = set(eligible_genes.to_list() if isinstance(eligible_genes, pl.Series) else eligible_genes)
        counts = counts.filter(pl.col("gene").is_in(list(keep)))

    at_start = _eligible(counts, UP_LADDER[0], min_per_class).height

    if at_start > high:
        ladder, direction = UP_LADDER, "raised the minimum until at most %d genes remained" % high
    elif at_start < low:
        ladder, direction = (UP_LADDER[0], *DOWN_LADDER), "lowered the minimum until at least %d genes qualified" % low
    else:
        return Selection(
            genes=_eligible(counts, UP_LADDER[0], min_per_class),
            min_total=UP_LADDER[0],
            min_per_class=min_per_class,
            n_genes=at_start,
            in_range=True,
            reason="the first rung (minimum %d) landed in range" % UP_LADDER[0],
        )

    best: Selection | None = None
    for m in ladder:
        genes = _eligible(counts, m, min_per_class)
        n = genes.height
        here = Selection(genes, m, min_per_class, n, low <= n <= high, direction)
        if here.in_range:
            return here
        if best is None or _distance(n, low, high) < _distance(best.n_genes, low, high):
            best = here
    assert best is not None
    return Selection(
        best.genes,
        best.min_total,
        min_per_class,
        best.n_genes,
        False,
        "no rung landed in [%d, %d]; closest was minimum %d with %d genes"
        % (low, high, best.min_total, best.n_genes),
    )


def _distance(n: int, low: int, high: int) -> int:
    return max(low - n, n - high, 0)


def selection_summary(sel: Selection) -> dict[str, float]:
    """What the write-up must state about the chosen set, beyond its size.

    `share_single_class` is the fraction of genes with only one class among their confident
    variants. The gene prior is only as informative as this tail lets it be, so the protocol reports
    it next to the gene-prior baseline. `pathogenic_fraction_*` are quantiles of the per-gene
    pathogenic fraction (unweighted over genes); `top5_variant_share` is the share of variants in the
    five largest genes, the number that decides whether pooled metrics are dominated by a few genes.
    """
    g = sel.genes
    n_variants = int(g["n_total"].sum()) if g.height else 0
    frac = (g["n_path"] / g["n_total"]) if g.height else pl.Series([], dtype=pl.Float64)
    top5 = int(g.sort("n_total", descending=True).head(5)["n_total"].sum()) if g.height else 0
    single = g.filter((pl.col("n_path") == 0) | (pl.col("n_benign") == 0)).height if g.height else 0
    return {
        "n_genes": float(sel.n_genes),
        "n_variants": float(n_variants),
        "min_total": float(sel.min_total),
        "share_single_class": single / g.height if g.height else 0.0,
        "pathogenic_fraction_p10": float(frac.quantile(0.10, "linear")) if g.height else float("nan"),
        "pathogenic_fraction_median": float(frac.median()) if g.height else float("nan"),
        "pathogenic_fraction_p90": float(frac.quantile(0.90, "linear")) if g.height else float("nan"),
        "top5_variant_share": top5 / n_variants if n_variants else 0.0,
    }
