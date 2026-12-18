import math

import pytest

from rdv.decomposition import (
    combined_interval,
    detectable,
    equivalent,
    is_material,
    marginal_range,
    shapley,
    waterfall,
)


def table(players, fn):
    """Metric of every subset, from a function of the subset."""
    import itertools

    return {
        frozenset(c): fn(frozenset(c))
        for r in range(len(players) + 1)
        for c in itertools.combinations(players, r)
    }


# --- Shapley values --------------------------------------------------------------------------


def test_an_additive_game_gives_each_group_its_own_effect_in_any_order():
    gain = {"a": 0.30, "b": 0.10, "c": 0.05}
    v = table(list(gain), lambda s: 0.5 + sum(gain[p] for p in s))
    assert shapley(v, list(gain)) == pytest.approx(gain)
    for p in gain:
        lo, hi = marginal_range(v, list(gain), p)
        assert lo == pytest.approx(gain[p]) and hi == pytest.approx(gain[p])
    assert dict(waterfall(v, list(gain), ["c", "a", "b"])) == pytest.approx(gain)


def test_two_groups_doing_the_same_job_share_the_credit_and_the_waterfall_hides_it():
    # a and b are redundant (either one gives 0.3); c adds 0.1. Whoever is removed first looks useless.
    v = table(["a", "b", "c"], lambda s: (0.3 if s & {"a", "b"} else 0.0) + (0.1 if "c" in s else 0.0))
    phi = shapley(v, ["a", "b", "c"])
    assert phi == pytest.approx({"a": 0.15, "b": 0.15, "c": 0.10})

    a_first = dict(waterfall(v, ["a", "b", "c"], ["a", "b", "c"]))
    assert a_first["a"] == pytest.approx(0.0) and a_first["b"] == pytest.approx(0.3)
    b_first = dict(waterfall(v, ["a", "b", "c"], ["b", "a", "c"]))
    assert b_first["b"] == pytest.approx(0.0) and b_first["a"] == pytest.approx(0.3)

    assert marginal_range(v, ["a", "b", "c"], "a") == pytest.approx((0.0, 0.3))
    assert marginal_range(v, ["a", "b", "c"], "c") == pytest.approx((0.1, 0.1))


def test_three_interchangeable_groups_where_any_one_suffices_get_a_third_each():
    # Uniform weights over subsets give 1/4 each and do not add up to the total; Shapley weights
    # (|S|! (n-|S|-1)! / n!) give 1/3, and the three credits sum to the full effect of 1.
    v = table(["a", "b", "c"], lambda s: 1.0 if s else 0.0)
    phi = shapley(v, ["a", "b", "c"])
    assert phi == pytest.approx({"a": 1 / 3, "b": 1 / 3, "c": 1 / 3})
    assert sum(phi.values()) == pytest.approx(1.0)
    assert marginal_range(v, ["a", "b", "c"], "a") == pytest.approx((0.0, 1.0))


def test_a_complementary_pair_splits_the_joint_effect():
    v = table(["a", "b"], lambda s: 1.0 if s == {"a", "b"} else 0.0)
    assert shapley(v, ["a", "b"]) == pytest.approx({"a": 0.5, "b": 0.5})
    assert marginal_range(v, ["a", "b"], "a") == pytest.approx((0.0, 1.0))


def test_shapley_values_add_up_to_full_minus_empty():
    v = table(["a", "b", "c"], lambda s: len(s) ** 2 + (0.7 if "a" in s else 0.0))
    phi = shapley(v, ["a", "b", "c"])
    assert sum(phi.values()) == pytest.approx(v[frozenset("abc")] - v[frozenset()])
    # Symmetric b and c get the same credit; a gets the same plus its own 0.7.
    assert phi["b"] == pytest.approx(phi["c"]) and phi["a"] == pytest.approx(phi["b"] + 0.7)


def test_a_table_with_a_hole_is_refused_by_name():
    v = table(["a", "b"], lambda s: float(len(s)))
    del v[frozenset({"b"})]
    with pytest.raises(KeyError, match=r"1 subsets, e\.g\. \{b\}"):
        shapley(v, ["a", "b"])


def test_player_list_checks():
    with pytest.raises(ValueError, match="duplicate"):
        shapley({}, ["a", "a"])
    with pytest.raises(ValueError, match="merge groups"):
        shapley({}, [f"g{i}" for i in range(13)])
    v = table(["a", "b"], lambda s: float(len(s)))
    with pytest.raises(ValueError, match="distinct groups"):
        waterfall(v, ["a", "b"], ["a", "z"])
    with pytest.raises(ValueError, match="distinct groups"):
        waterfall(v, ["a", "b"], ["a", "a"])


# --- decision rules --------------------------------------------------------------------------


def test_combined_interval_adds_partition_spread_in_quadrature():
    low, high, se = combined_interval(0.05, 0.0, 0.0392, partition_sd=0.02)
    assert se == pytest.approx(math.sqrt(0.01**2 + 0.02**2))  # bootstrap se is 0.0392 / 3.92 = 0.01
    assert (low, high) == pytest.approx((0.05 - 1.96 * se, 0.05 + 1.96 * se))
    # With no spread across partitions the interval is the bootstrap width around the point.
    _, _, se0 = combined_interval(0.05, 0.0, 0.0392, partition_sd=0.0)
    assert se0 == pytest.approx(0.01)
    with pytest.raises(ValueError):
        combined_interval(0.0, 0.2, 0.1, 0.0)


def test_is_material_needs_both_an_interval_off_zero_and_a_size():
    assert is_material(0.02, 0.005, 0.035)
    assert is_material(-0.03, -0.05, -0.01)
    assert not is_material(0.02, -0.004, 0.044)  # interval includes zero
    assert not is_material(0.005, 0.001, 0.009)  # off zero but below the 0.01 floor
    assert is_material(0.005, 0.001, 0.009, floor=0.004)


def test_detectable_is_the_project_standard_effect():
    assert detectable(0.01) == pytest.approx(0.028)


def test_equivalence_needs_the_interval_inside_the_margin():
    assert equivalent(-0.03, 0.03, 0.05)
    assert not equivalent(-0.06, 0.02, 0.05)  # cannot rule out a gap larger than the margin
    # A wide interval that straddles zero is not evidence of closeness, though it is 'not significant'.
    assert not equivalent(-0.20, 0.20, 0.05)
    assert not equivalent(-0.05, 0.03, 0.05)  # touching the margin is not inside it
    with pytest.raises(ValueError):
        equivalent(0.1, -0.1, 0.05)
    with pytest.raises(ValueError):
        equivalent(-0.1, 0.1, 0.0)
