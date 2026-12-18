import numpy as np
import pytest

from rdv.prc import average_precision, average_precision_at_prevalence

Y = [1, 0, 1, 0]
S = [0.9, 0.8, 0.7, 0.1]


def test_average_precision_by_hand():
    # Thresholds: after 0.9 -> precision 1, recall 1/2; after 0.8 -> 1/2, 1/2; after 0.7 -> 2/3, 1.
    # AP = 1/2 * 1 + 0 * 1/2 + 1/2 * 2/3 = 5/6.
    assert average_precision(Y, S) == pytest.approx(5 / 6)


def test_perfect_and_worst_rankings():
    assert average_precision([1, 1, 0, 0], [0.9, 0.8, 0.2, 0.1]) == pytest.approx(1.0)
    # Positives last: recall reaches 1/2 at precision 1/3 and 1 at precision 2/4.
    assert average_precision([0, 0, 1, 1], [0.9, 0.8, 0.2, 0.1]) == pytest.approx(0.5 * (1 / 3) + 0.5 * (2 / 4))


def test_tied_scores_form_one_threshold():
    assert average_precision([1, 0], [0.5, 0.5]) == pytest.approx(0.5)


def test_a_weight_acts_like_repeating_the_row():
    weighted = average_precision(Y, S, weight=[1, 2, 1, 1])
    repeated = average_precision([1, 0, 0, 1, 0], [0.9, 0.8, 0.8, 0.7, 0.1])
    assert weighted == pytest.approx(repeated) == pytest.approx(0.75)


def test_inputs_that_cannot_be_ranked_are_refused():
    with pytest.raises(ValueError, match="no positives"):
        average_precision([0, 0], [0.1, 0.2])
    with pytest.raises(ValueError, match="NaN"):
        average_precision([1, 0], [np.nan, 0.2])
    with pytest.raises(ValueError, match="same length"):
        average_precision([1, 0, 1], [0.1, 0.2])
    with pytest.raises(ValueError, match="negative"):
        average_precision([1, 0], [0.9, 0.1], weight=[1, -1])


def test_at_prevalence_by_hand():
    # The set is already half positive, so reading it at 0.5 changes nothing.
    assert average_precision_at_prevalence(Y, S, 0.5) == pytest.approx(5 / 6)
    # At 0.2 each negative weighs 4: after 0.9 precision 1 (recall 1/2); after 0.7 TP 2, FP 4 -> 1/3.
    assert average_precision_at_prevalence(Y, S, 0.2) == pytest.approx(0.5 * 1 + 0.5 * (1 / 3))


def test_at_prevalence_argument_checks():
    with pytest.raises(ValueError):
        average_precision_at_prevalence(Y, S, 0.0)
    with pytest.raises(ValueError):
        average_precision_at_prevalence(Y, S, 1.0)
    with pytest.raises(ValueError, match="both classes"):
        average_precision_at_prevalence([1, 1], [0.5, 0.4], 0.3)


def binormal(prevalence, n, seed):
    """Scores with AUROC 0.90 whatever the prevalence (d' = sqrt(2) * z(0.90))."""
    rng = np.random.default_rng(seed)
    y = (rng.random(n) < prevalence).astype(int)
    return y, rng.normal(1.8124 * y, 1.0)


def test_at_prevalence_removes_the_dependence_on_the_class_mix():
    y_lo, s_lo = binormal(0.15, 300_000, 1)
    y_hi, s_hi = binormal(0.70, 300_000, 2)
    # The fixture bites: plain AUPRC differs a lot between two sets the scorer ranks equally well.
    assert average_precision(y_hi, s_hi) - average_precision(y_lo, s_lo) > 0.2
    # Read at the same prevalence, the two agree.
    a = average_precision_at_prevalence(y_lo, s_lo, 0.30)
    b = average_precision_at_prevalence(y_hi, s_hi, 0.30)
    assert abs(a - b) < 0.01
    # And that value is what a set that really is 30% positive gives.
    y_mid, s_mid = binormal(0.30, 300_000, 3)
    assert abs(a - average_precision(y_mid, s_mid)) < 0.01
