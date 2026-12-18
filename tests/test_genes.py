import polars as pl
import pytest

from rdv.genes import DOWN_LADDER, UP_LADDER, confident_counts, select, selection_summary


def labelled(spec):
    """spec: {gene: (n_path, n_benign)} -> a long frame of gene/y rows."""
    rows = []
    for gene, (npath, nben) in spec.items():
        rows += [(gene, 1)] * npath + [(gene, 0)] * nben
    return pl.DataFrame(rows, schema=["gene", "y"], orient="row")


def test_confident_counts_hand_computed():
    got = confident_counts(labelled({"A": (3, 2), "B": (0, 4)}))
    assert got.to_dicts() == [
        {"gene": "A", "n_path": 3, "n_benign": 2, "n_total": 5},
        {"gene": "B", "n_path": 0, "n_benign": 4, "n_total": 4},
    ]


def genes_with(n, npath, nben):
    return {f"G{i:04d}": (npath, nben) for i in range(n)}


def test_first_rung_used_when_it_lands_in_range():
    counts = confident_counts(labelled(genes_with(400, 6, 6)))  # 12 each, clears a minimum of 10
    sel = select(counts)
    assert (sel.n_genes, sel.min_total, sel.in_range) == (400, UP_LADDER[0], True)
    assert "first rung" in sel.reason


def test_ladder_steps_up_when_too_many_genes_qualify():
    spec = genes_with(500, 6, 6)  # 12 variants: dropped once the minimum passes 12
    spec.update({f"B{i:04d}": (10, 10) for i in range(350)})  # 20 variants: survive longer
    sel = select(confident_counts(labelled(spec)))
    assert sel.in_range and sel.n_genes == 350
    assert sel.min_total > 12 and sel.min_total <= 20
    assert set(sel.genes["gene"].to_list()) == {f"B{i:04d}" for i in range(350)}


def test_ladder_steps_down_when_the_first_rung_is_too_strict():
    spec = genes_with(320, 3, 3)  # 6 variants each: below the first rung, above the 6 rung
    sel = select(confident_counts(labelled(spec)))
    assert sel.in_range and (sel.n_genes, sel.min_total) == (320, 6)
    assert "lowered" in sel.reason


# --- the ladder is the one the protocol text states ------------------------------------------


def test_up_ladder_is_steps_of_five_as_the_protocol_says():
    assert UP_LADDER == tuple(range(10, 105, 5))
    assert DOWN_LADDER == (8, 6, 5)


def test_a_rung_the_old_coarse_ladder_skipped_is_now_reachable():
    # 620 genes have at least 40 variants but only 580 have at least 45. The protocol says "raise by 5",
    # so the answer is 45 with 580 genes; a ladder that jumps from 40 to 50 would return 50 and 500.
    spec = genes_with(500, 15, 15)  # 30 variants: gone by minimum 35
    spec.update({f"M{i:04d}": (22, 22) for i in range(40)})  # 44 variants: gone at 45
    spec.update({f"H{i:04d}": (30, 30) for i in range(580)})  # 60 variants: survive 45
    # at minimum 10 there are 1120 genes, at 40 there are 620 (> 600), at 45 there are 580.
    sel = select(confident_counts(labelled(spec)))
    assert sel.in_range
    assert (sel.min_total, sel.n_genes) == (45, 580)


def test_down_rungs_are_distinct_without_a_class_floor():
    # With a class floor of 3 the rungs 5 and 6 pick the same genes (3 + 3 = 6). Without it they differ.
    spec = {f"A{i}": (3, 2) for i in range(10)}  # 5 variants
    spec.update({f"B{i}": (3, 3) for i in range(10)})  # 6 variants
    counts = confident_counts(labelled(spec))
    at6 = select(counts, low=1, high=10)  # 10 genes with at least 6 ... but first rung (10) has none
    assert at6.in_range and at6.min_total == 6 and at6.n_genes == 10
    at5 = select(counts, low=15, high=25)
    assert at5.in_range and at5.min_total == 5 and at5.n_genes == 20


# --- no conditioning on the class mix --------------------------------------------------------


def test_single_class_genes_are_kept_by_default():
    spec = {"P": (40, 0), "B": (0, 40), "M": (20, 20)}
    sel = select(confident_counts(labelled(spec)), low=1, high=10)
    assert sorted(sel.genes["gene"].to_list()) == ["B", "M", "P"]
    assert sel.min_per_class == 0


def test_class_floor_is_available_as_a_sensitivity_option_only():
    spec = {"P": (40, 0), "B": (0, 40), "M": (20, 20)}
    sel = select(confident_counts(labelled(spec)), min_per_class=3, low=1, high=10)
    assert sel.genes["gene"].to_list() == ["M"]
    assert sel.min_per_class == 3


def test_the_class_floor_narrows_the_gene_prior_it_leaves_behind():
    # The mechanism behind the change: at ten variants a floor of 3 per class confines the pathogenic
    # fraction of every selected gene to [0.3, 0.7]; without the floor the extremes are kept.
    spec = {f"G{i}": (i, 10 - i) for i in range(11)}  # pathogenic fractions 0.0, 0.1, ... 1.0
    counts = confident_counts(labelled(spec))
    with_floor = select(counts, min_per_class=3, low=1, high=20).genes
    without = select(counts, low=1, high=20).genes
    frac = lambda g: (g["n_path"] / g["n_total"]).to_list()
    assert min(frac(with_floor)) == pytest.approx(0.3) and max(frac(with_floor)) == pytest.approx(0.7)
    assert min(frac(without)) == 0.0 and max(frac(without)) == 1.0


def test_eligible_genes_filter_applies_before_the_ladder():
    counts = confident_counts(labelled(genes_with(10, 8, 8)))
    sel = select(counts, eligible_genes=["G0000", "G0001"], low=1, high=5)
    assert sel.genes["gene"].to_list() == ["G0000", "G0001"]


def test_unreachable_range_is_reported_not_hidden():
    sel = select(confident_counts(labelled(genes_with(20, 8, 8))), low=300, high=600)
    assert not sel.in_range
    assert sel.n_genes == 20 and "no rung landed" in sel.reason


def test_require_in_range_turns_a_miss_into_an_error():
    miss = select(confident_counts(labelled(genes_with(20, 8, 8))), low=300, high=600)
    with pytest.raises(ValueError, match="team must decide"):
        miss.require_in_range()
    hit = select(confident_counts(labelled(genes_with(400, 6, 6))))
    assert hit.require_in_range() is hit


# --- what the write-up must state ------------------------------------------------------------


def test_selection_summary_hand_computed():
    # Five genes: fractions 0.0, 0.5, 0.5, 1.0, 0.25 with sizes 10, 20, 20, 10, 40.
    spec = {"A": (0, 10), "B": (10, 10), "C": (10, 10), "D": (10, 0), "E": (10, 30)}
    sel = select(confident_counts(labelled(spec)), low=1, high=10)
    s = selection_summary(sel)
    assert s["n_genes"] == 5 and s["n_variants"] == 100
    assert s["share_single_class"] == pytest.approx(2 / 5)  # A and D
    assert s["pathogenic_fraction_median"] == pytest.approx(0.5)
    assert s["top5_variant_share"] == pytest.approx(1.0)  # all five genes are the top five
    # A sixth gene of ten variants: the five largest hold 40 + 20 + 20 + 10 + 10 of 110.
    sel6 = select(confident_counts(labelled({**spec, "F": (3, 7)})), low=1, high=10)
    assert selection_summary(sel6)["top5_variant_share"] == pytest.approx(100 / 110)
