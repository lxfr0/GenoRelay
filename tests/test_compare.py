"""Tests for compare.py: the paired comparison and its statistics.

Purpose
    Checks the Wilson interval against a published value, its symmetry, and its exact
    behaviour at zero and full counts; the sign test against hand-computed values; and the
    paired comparison on patients carrying one route only, and with tied patients, which
    are counted but left out of the sign test.

Inputs
    Frames and counts built in the test file.

Outputs
    pytest results. 12 tests.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

import numpy as np
import pandas as pd
import pytest

from genorelay.compare import compare_pairs, sign_test, wilson_interval
from genorelay.io import prepare_routes


def test_wilson_interval_matches_a_published_value():
    # 0 successes in 49: the interval must stay inside [0, 1] and exclude 0.5.
    low, high = wilson_interval(0, 49)
    assert low == 0.0
    assert 0.06 < high < 0.08


def test_wilson_interval_is_symmetric_about_a_half():
    low, high = wilson_interval(5, 10)
    assert pytest.approx(low + high, abs=1e-12) == 1.0


def test_wilson_interval_of_an_empty_sample_is_nan():
    low, high = wilson_interval(0, 0)
    assert np.isnan(low) and np.isnan(high)


@pytest.mark.parametrize(
    "successes,total,expected",
    [
        (10, 10, 2 / 1024),       # every patient agreeing, 10 of 10
        (5, 10, 1.0),             # an even split
        (0, 10, 2 / 1024),        # every patient disagreeing
        (8, 10, 2 * 56 / 1024),   # 0 + 1 + 2 tail = 1 + 10 + 45 = 56
    ],
)
def test_sign_test_against_hand_computed_values(successes, total, expected):
    assert sign_test(successes, total) == pytest.approx(expected)


def test_sign_test_of_213_of_213_is_tiny_but_positive():
    p = sign_test(213, 213)
    assert 0 < p < 1e-60


def _pair_cohort(pattern):
    """pattern: list of (patient, score_a, score_b); NaN means the route is absent."""
    rows = []
    for patient, score_a, score_b in pattern:
        filler = [0.3, 0.6]
        for index, score in enumerate(filler):
            rows.append(dict(patient=patient, ligand=f"L{index}", receptor=f"R{index}",
                             ligand_props=0.5, receptor_props=0.5, ligand_means=1.0,
                             receptor_means=1.0, specificity_rank=score))
        if score_a is not None:
            rows.append(dict(patient=patient, ligand="CXCL12", receptor="CXCR4",
                             ligand_props=0.5, receptor_props=0.5, ligand_means=1.0,
                             receptor_means=1.0, specificity_rank=score_a))
        if score_b is not None:
            rows.append(dict(patient=patient, ligand="APP", receptor="CD74",
                             ligand_props=0.9, receptor_props=0.9, ligand_means=2.0,
                             receptor_means=2.0, specificity_rank=score_b))
    return prepare_routes(pd.DataFrame(rows))


def test_unanimous_comparison_is_counted_and_tested():
    cohort = _pair_cohort([(f"P{i}", 0.01, 0.95) for i in range(12)])
    result = compare_pairs(cohort, "CXCL12_CXCR4", "APP_CD74")
    assert result["patients_with_both"] == 12
    assert result["patients_a_more_distinctive"] == 12
    assert result["fraction"] == 1.0
    assert result["sign_test_p"] == pytest.approx(2 / 4096)
    assert result["median_placement_a"] < result["median_placement_b"]


def test_only_patients_carrying_both_routes_are_compared():
    cohort = _pair_cohort(
        [("P0", 0.01, 0.95), ("P1", 0.01, None), ("P2", None, 0.95), ("P3", 0.01, 0.95)]
    )
    result = compare_pairs(cohort, "CXCL12_CXCR4", "APP_CD74")
    assert result["patients_with_both"] == 2
    assert result["patients_with_a_only"] == 1
    assert result["patients_with_b_only"] == 1


def test_a_split_result_is_not_called_unanimous():
    pattern = [(f"P{i}", 0.01, 0.95) for i in range(6)] + [(f"Q{i}", 0.95, 0.01) for i in range(6)]
    result = compare_pairs(_pair_cohort(pattern), "CXCL12_CXCR4", "APP_CD74")
    assert result["patients_a_more_distinctive"] == 6
    assert result["sign_test_p"] == 1.0
    assert result["wilson_low"] < 0.5 < result["wilson_high"]


def test_comparison_on_the_example_cohort_is_unanimous(example_routes):
    result = compare_pairs(example_routes, "CXCL12_CXCR4", "APP_CD74")
    assert result["patients_with_both"] == 30
    assert result["patients_a_more_distinctive"] == 30


def _tied_cohort(a_values, b_values):
    """Patients in which routes A and B take the given placements, plus a third route."""
    rows = []
    for i, (a, b) in enumerate(zip(a_values, b_values)):
        for name, value in (("A", a), ("B", b), ("C", 0.9)):
            rows.append(
                {
                    "patient": f"P{i:02d}",
                    "ligand": name,
                    "receptor": "R",
                    "ligand_props": 0.5,
                    "receptor_props": 0.5,
                    "ligand_means": 1.0,
                    "receptor_means": 1.0,
                    "specificity_rank": value,
                }
            )
    return prepare_routes(pd.DataFrame(rows))


def test_a_fully_tied_comparison_has_no_p_value_in_either_direction():
    routes = _tied_cohort([0.2] * 30, [0.2] * 30)
    for first, second in (("A_R", "B_R"), ("B_R", "A_R")):
        result = compare_pairs(routes, first, second)
        assert result["patients_with_both"] == 30
        assert result["patients_tied"] == 30
        assert result["patients_a_more_distinctive"] == 0
        assert result["patients_b_more_distinctive"] == 0
        assert result["informative_pairs"] == 0
        assert np.isnan(result["sign_test_p"])


def test_ties_are_left_out_of_the_sign_test():
    # 6 wins, 1 loss and 5 ties: the test is 6 of 7, not 6 of 12.
    a = [0.1] * 6 + [0.5] + [0.3] * 5
    b = [0.4] * 6 + [0.2] + [0.3] * 5
    result = compare_pairs(_tied_cohort(a, b), "A_R", "B_R")
    assert (result["patients_a_more_distinctive"], result["patients_b_more_distinctive"]) == (6, 1)
    assert result["patients_tied"] == 5 and result["informative_pairs"] == 7
    assert result["sign_test_p"] == pytest.approx(sign_test(6, 7))
    assert result["fraction"] == pytest.approx(6 / 12)


def test_reversing_the_routes_swaps_wins_and_losses_and_keeps_the_p_value():
    a = [0.1] * 6 + [0.5] + [0.3] * 5
    b = [0.4] * 6 + [0.2] + [0.3] * 5
    routes = _tied_cohort(a, b)
    forward, reverse = compare_pairs(routes, "A_R", "B_R"), compare_pairs(routes, "B_R", "A_R")
    assert forward["patients_a_more_distinctive"] == reverse["patients_b_more_distinctive"] == 6
    assert forward["patients_b_more_distinctive"] == reverse["patients_a_more_distinctive"] == 1
    assert forward["sign_test_p"] == pytest.approx(reverse["sign_test_p"])
