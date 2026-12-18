from datetime import date

import numpy as np
import polars as pl
import pytest

from rdv.splits import (
    assert_disjoint,
    balanced_group_folds,
    connected_components,
    contaminate,
    family_folds,
    first_snapshot_after,
    fold_report,
    gene_folds,
    largest_group_share,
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


def test_first_snapshot_after_is_the_snapshot_wholly_past_the_date():
    # Snapshot S holds labels assigned in the quarter before S, so S must be at least date + 3 months.
    assert first_snapshot_after("2024-01-01") == "2024-04"  # not 2024-01: that one holds late 2023
    assert first_snapshot_after("2023-12-31") == "2024-04"
    assert first_snapshot_after("2024-02-15") == "2024-07"
    assert first_snapshot_after("2024-04-01") == "2024-07"
    assert first_snapshot_after("2024-04-02") == "2024-10"
    assert first_snapshot_after("2023-11-30") == "2024-04"  # +3 months clamps to 29 February
    assert first_snapshot_after("2025-12-31") == "2026-04"  # across a year end


def test_the_protocol_cut_puts_only_snapshots_wholly_after_2024_01_01_in_test():
    v = pl.DataFrame(
        {
            "gene": list("ABCD"),
            "y": [1, 0, 1, 0],
            "first_confident": ["2023-10", "2024-01", "2024-04", None],
        }
    )
    fold = temporal_split(v, cutoff=first_snapshot_after("2024-01-01"))
    assert fold.to_list() == [0, 0, 1, 0]


def test_temporal_split_refuses_a_calendar_date_as_cutoff():
    v = variants({"A": (1, 1)}, dates={"A": "2024-01"})
    with pytest.raises(ValueError, match="snapshot label"):
        temporal_split(v, cutoff="2024-01-01")


def test_temporal_split_refuses_dates_that_are_not_snapshot_labels():
    day = variants({"A": (1, 1)}, dates={"A": "2024-01-15"})
    with pytest.raises(ValueError, match="not 'YYYY-MM'"):
        temporal_split(day, cutoff="2024-01")
    typed = variants({"A": (1, 1)}).with_columns(pl.lit(date(2024, 1, 1)).alias("first_confident"))
    with pytest.raises(ValueError, match="strings"):
        temporal_split(typed, cutoff="2024-01")


def test_temporal_split_with_no_dates_at_all_is_all_training():
    v = variants({"A": (1, 1)}, dates={"A": None})
    assert temporal_split(v, cutoff="2024-01").to_list() == [0, 0]


# --- partitions that differ, and a split that is broken on purpose ---------------------------


def heavy_tailed_groups(n=60):
    size = [max(2, int(600 / (i + 1))) for i in range(n)]
    return pl.DataFrame({"group": [f"g{i:02d}" for i in range(n)], "n": size, "n_pos": [s // 3 for s in size]})


def fold_of(groups, seed, jitter):
    return dict(balanced_group_folds(groups, k=5, seed=seed, jitter=jitter).iter_rows())


def test_without_jitter_the_seed_never_moves_the_large_groups():
    groups = heavy_tailed_groups()
    largest = [f"g{i:02d}" for i in range(10)]  # sizes 600, 300, 200, ... all distinct
    reference = fold_of(groups, 1, 0.0)
    for seed in range(2, 12):
        assert {g: fold_of(groups, seed, 0.0)[g] for g in largest} == {g: reference[g] for g in largest}


def test_with_jitter_the_seed_moves_the_large_groups_too():
    groups = heavy_tailed_groups()
    largest = [f"g{i:02d}" for i in range(10)]
    seen = {tuple(fold_of(groups, seed, 0.5)[g] for g in largest) for seed in range(12)}
    assert len(seen) > 3  # the partition really changes, not just the tail


def test_jittered_partitions_stay_valid_and_balanced():
    groups = heavy_tailed_groups()
    for seed in range(12):
        folds = balanced_group_folds(groups, k=5, seed=seed, jitter=0.3)
        assert folds.height == groups.height and set(folds["fold"].to_list()) == {0, 1, 2, 3, 4}
        per_fold = groups.join(folds, on="group").group_by("fold").agg(pl.col("n_pos").sum().alias("pos"))
        assert per_fold["pos"].max() / per_fold["pos"].min() < 1.2


def test_jittered_balance_still_puts_positives_before_size():
    # The same fixture as the round-robin test: the groups with the most positives are the smallest.
    # Placing by size first would leave one fold far short of positives; a small jitter must not
    # change which of the two comes first.
    pos = [40, 37, 31, 24, 19, 15, 12, 9, 5, 3]
    n = [45, 44, 40, 60, 80, 100, 130, 160, 200, 240]
    groups = pl.DataFrame({"group": [f"g{i}" for i in range(10)], "n": n, "n_pos": pos})
    for seed in range(10):
        folds = balanced_group_folds(groups, k=2, seed=seed, jitter=0.02)
        got = groups.join(folds, on="group").group_by("fold").agg(pl.col("n_pos").sum().alias("pos"))
        assert got["pos"].max() - got["pos"].min() <= 3


def test_jitter_is_reproducible_given_the_seed_and_zero_jitter_is_the_default():
    groups = heavy_tailed_groups()
    assert balanced_group_folds(groups, 5, 9, 0.3).equals(balanced_group_folds(groups, 5, 9, 0.3))
    assert balanced_group_folds(groups, 5, 9).equals(balanced_group_folds(groups, 5, 9, 0.0))
    with pytest.raises(ValueError):
        balanced_group_folds(groups, 5, 9, -0.1)


def test_jittered_gene_folds_still_never_split_a_gene():
    v = variants({f"G{i}": (3 + i % 5, 2 + i % 4) for i in range(60)})
    for seed in range(5):
        assert_disjoint(v, gene_folds(v, k=5, seed=seed, jitter=0.4), "gene")


def test_contaminate_moves_the_stated_share_into_other_folds_only():
    v = variants({f"G{i}": (30, 30) for i in range(40)})
    fold = gene_folds(v, k=5, seed=1)
    assert contaminate(fold, 0.0, seed=3).equals(fold)
    everything = contaminate(fold, 1.0, seed=3)
    assert (everything.to_numpy() != fold.to_numpy()).all()  # a moved variant always changes fold
    some = contaminate(fold, 0.1, seed=3)
    moved = (some.to_numpy() != fold.to_numpy()).mean()
    assert 0.07 < moved < 0.13
    assert some.min() >= 0 and some.max() <= 4
    with pytest.raises(ValueError):
        contaminate(fold, 1.5, seed=0)


def test_a_contaminated_gene_split_is_caught_by_the_disjointness_check():
    v = variants({f"G{i}": (30, 30) for i in range(40)})
    fold = gene_folds(v, k=5, seed=1)
    assert_disjoint(v, fold, "gene")
    with pytest.raises(AssertionError, match="span more than one fold"):
        assert_disjoint(v, contaminate(fold, 0.1, seed=3), "gene")


def test_largest_group_share_by_hand():
    v = variants({"A": (3, 3), "B": (2, 1), "C": (1, 0)})  # 6, 3, 1 of 10
    assert largest_group_share(v, "gene") == pytest.approx(0.6)
    assert largest_group_share(v.head(0), "gene") == 0.0


def test_fold_report_counts_add_up():
    v = variants({f"G{i}": (2, 3) for i in range(15)})
    report = fold_report(v, gene_folds(v, k=5, seed=11))
    assert report["n"].sum() == v.height
    assert report["n_genes"].sum() == 15
    assert np.all(report["n_pos"].to_numpy() + report["n_neg"].to_numpy() == report["n"].to_numpy())
