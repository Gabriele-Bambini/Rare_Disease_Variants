import polars as pl

from rdv.genes import UP_LADDER, confident_counts, select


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


def test_both_classes_are_required():
    spec = {"P": (40, 0), "B": (0, 40), "M": (20, 20)}
    sel = select(confident_counts(labelled(spec)), low=1, high=10)
    assert sel.genes["gene"].to_list() == ["M"]


def test_eligible_genes_filter_applies_before_the_ladder():
    counts = confident_counts(labelled(genes_with(10, 8, 8)))
    sel = select(counts, eligible_genes=["G0000", "G0001"], low=1, high=5)
    assert sel.genes["gene"].to_list() == ["G0000", "G0001"]


def test_unreachable_range_is_reported_not_hidden():
    sel = select(confident_counts(labelled(genes_with(20, 8, 8))), low=300, high=600)
    assert not sel.in_range
    assert sel.n_genes == 20 and "no rung landed" in sel.reason
