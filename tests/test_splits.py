import numpy as np
import polars as pl
import pytest

from rdv.splits import (
    assert_disjoint,
    balanced_group_folds,
    connected_components,
    family_folds,
    fold_report,
    gene_folds,
    random_folds,
    temporal_split,
)


def variants(spec, dates=None):
    """spec: {gene: (n_path, n_benign)} -> variant rows with gene, y and an optional date."""
    rows = []
    for gene, (npath, nben) in spec.items():
        rows += [(gene, 1)] * npath + [(gene, 0)] * nben
    df = pl.DataFrame(rows, schema=["gene", "y"], orient="row")
    if dates is not None:
        df = df.with_columns(pl.col("gene").replace_strict(dates, default=None).alias("first_confident"))
    return df


# --- connected components -------------------------------------------------------------------


def test_components_by_hand():
    got = connected_components(["A", "B", "C", "D"], [("A", "B"), ("B", "C")])
    assert dict(zip(got["node"], got["component"])) == {"A": "A", "B": "A", "C": "A", "D": "D"}


def test_components_merge_transitively_in_any_edge_order():
    nodes = list("ABCDEF")
    edges = [("E", "F"), ("C", "D"), ("A", "B"), ("D", "E"), ("B", "C")]
    got = connected_components(nodes, edges)
    assert set(got["component"].to_list()) == {"A"}


def test_components_ignore_unknown_nodes_and_self_loops():
    got = connected_components(["A", "B"], [("A", "A"), ("A", "Z"), ("A", "B")])
    assert dict(zip(got["node"], got["component"])) == {"A": "A", "B": "A"}


# --- greedy balance -------------------------------------------------------------------------


def test_balanced_folds_place_every_group_once():
    groups = pl.DataFrame({"group": [f"g{i}" for i in range(37)], "n": list(range(1, 38)), "n_pos": [1] * 37})
    got = balanced_group_folds(groups, k=5, seed=1)
    assert got.height == 37
    assert sorted(got["group"].to_list()) == sorted(groups["group"].to_list())
    assert set(got["fold"].to_list()) == {0, 1, 2, 3, 4}


def test_balance_beats_a_shuffle_when_positives_sit_in_few_genes():
    # Five of twenty-five genes carry every positive, as happens when most genes in a panel are
    # benign-only. Greedy must put those five in five different folds; a shuffle usually cannot.
    k, carriers = 5, 5
    groups = pl.DataFrame(
        {
            "group": [f"g{i}" for i in range(25)],
            "n": [40] * carriers + [10] * 20,
            "n_pos": [20] * carriers + [0] * 20,
        }
    )
    folds = balanced_group_folds(groups, k=k, seed=7)
    per_fold = groups.join(folds, on="group").group_by("fold").agg(pl.col("n_pos").sum().alias("pos"))
    assert per_fold.height == k and per_fold["pos"].min() > 0

    # The fixture bites: a plain shuffle leaves at least one fold with no positives most of the time.
    rng = np.random.default_rng(0)
    empty = sum(
        len(set(rng.permutation(25)[:carriers] % k)) < k for _ in range(200)
    )
    assert empty > 100


def test_balance_is_tighter_than_round_robin_on_unequal_genes():
    # Gene sizes in ClinVar span orders of magnitude. Dealing the sorted genes out in turn is not
    # enough: the fold that takes the largest gene must then be skipped, which is what greedy does.
    # Size and positive count are deliberately in conflict here: the genes carrying the most
    # positives are the smallest. Balancing on size instead of on positives fails this test.
    pos = [40, 37, 31, 24, 19, 15, 12, 9, 5, 3]
    n = [45, 44, 40, 60, 80, 100, 130, 160, 200, 240]
    groups = pl.DataFrame({"group": [f"g{i}" for i in range(10)], "n": n, "n_pos": pos})
    folds = balanced_group_folds(groups, k=2, seed=0)
    got = groups.join(folds, on="group").group_by("fold").agg(pl.col("n_pos").sum().alias("pos"))
    spread = got["pos"].max() - got["pos"].min()

    round_robin = [sum(pos[f::2]) for f in range(2)]
    assert spread < abs(round_robin[0] - round_robin[1])
    assert spread <= 2


def test_balanced_folds_are_deterministic_given_the_seed():
    groups = pl.DataFrame({"group": [f"g{i}" for i in range(50)], "n": [7] * 50, "n_pos": [2] * 50})
    a = balanced_group_folds(groups, k=5, seed=42)
    b = balanced_group_folds(groups, k=5, seed=42)
    assert a.equals(b)


def test_balanced_folds_reject_impossible_requests():
    groups = pl.DataFrame({"group": ["a", "b"], "n": [1, 1], "n_pos": [1, 0]})
    with pytest.raises(ValueError):
        balanced_group_folds(groups, k=5, seed=0)
    with pytest.raises(ValueError):
        balanced_group_folds(groups, k=1, seed=0)


# --- the schemes ----------------------------------------------------------------------------


def test_gene_folds_never_split_a_gene():
    v = variants({f"G{i}": (3 + i % 4, 2 + i % 3) for i in range(40)})
    fold = gene_folds(v, k=5, seed=3)
    assert_disjoint(v, fold, "gene")
    assert fold.null_count() == 0


def test_random_folds_do_split_genes_and_keep_both_classes_everywhere():
    v = variants({f"G{i}": (6, 6) for i in range(20)})
    fold = random_folds(v, k=5, seed=3)
    report = fold_report(v, fold)
    assert report["n_pos"].min() > 0 and report["n_neg"].min() > 0
    with pytest.raises(AssertionError):
        assert_disjoint(v, fold, "gene")  # the point of the reference split


def test_family_folds_keep_homologous_genes_together():
    v = variants({g: (4, 4) for g in ["A1", "A2", "A3", "B1", "B2", "C1", "D1", "E1", "F1", "G1"]})
    comp = connected_components(
        v["gene"].unique().sort().to_list(), [("A1", "A2"), ("A2", "A3"), ("B1", "B2")]
    )
    fold = family_folds(v, comp, k=3, seed=5)
    by_gene = dict(zip(v["gene"].to_list(), fold.to_list()))
    assert by_gene["A1"] == by_gene["A2"] == by_gene["A3"]
    assert by_gene["B1"] == by_gene["B2"]


def test_family_folds_refuse_genes_absent_from_the_graph():
    v = variants({"A": (2, 2), "B": (2, 2)})
    comp = connected_components(["A"], [])
    with pytest.raises(ValueError, match="missing from the similarity graph"):
        family_folds(v, comp, k=2, seed=0)


def test_temporal_split_is_a_date_cut_and_keeps_undated_in_training():
    v = variants(
        {"A": (1, 1), "B": (1, 1), "C": (1, 1)},
        dates={"A": "2023-05", "B": "2024-01", "C": None},
    )
    fold = temporal_split(v, cutoff="2024-01")
    assert dict(zip(v["gene"].to_list(), fold.to_list())) == {"A": 0, "B": 1, "C": 0}


def test_fold_report_counts_add_up():
    v = variants({f"G{i}": (2, 3) for i in range(15)})
    report = fold_report(v, gene_folds(v, k=5, seed=11))
    assert report["n"].sum() == v.height
    assert report["n_genes"].sum() == 15
    assert np.all(report["n_pos"].to_numpy() + report["n_neg"].to_numpy() == report["n"].to_numpy())
