"""Tests for placement.py: the within-patient measure.

Purpose
    Checks the ends of the scale, that ties are averaged, that the direction can be
    reversed, and that a patient whose scores carry no ordering returns a missing value
    rather than a middle one.

Inputs
    Frames built in the test file, with placements computed by hand for comparison.

Outputs
    pytest results. 7 tests.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

import numpy as np
import pandas as pd

from genorelay.io import prepare_routes
from genorelay.placement import add_placement, detection_table


def test_best_and_worst_are_zero_and_one(tiny):
    placed = add_placement(tiny)
    patient_a = placed.loc[placed.patient.eq("A")].sort_values("specificity_rank")
    assert patient_a["specificity_rank_placement"].iloc[0] == 0.0
    assert patient_a["specificity_rank_placement"].iloc[-1] == 1.0


def test_ties_are_averaged(tiny):
    placed = add_placement(tiny)
    tied = placed.loc[placed.patient.eq("B")].sort_values("specificity_rank")
    # scores 0.2, 0.2, 0.5, 0.8 -> ranks 1.5, 1.5, 3, 4 -> placements 1/6, 1/6, 2/3, 1
    assert tied["specificity_rank_placement"].round(4).tolist() == [0.1667, 0.1667, 0.6667, 1.0]


def test_descending_reverses_the_order(tiny):
    placed = add_placement(tiny, ascending=False)
    patient_a = placed.loc[placed.patient.eq("A")].sort_values("specificity_rank")
    assert patient_a["specificity_rank_placement"].iloc[0] == 1.0


def test_patient_with_no_ordering_gets_nan():
    rows = [
        {
            "patient": "A",
            "ligand": f"L{i}",
            "receptor": f"R{i}",
            "ligand_props": 0.5,
            "receptor_props": 0.5,
            "ligand_means": 1.0,
            "receptor_means": 1.0,
            "specificity_rank": 0.5,
        }
        for i in range(3)
    ]
    placed = add_placement(prepare_routes(pd.DataFrame(rows)))
    assert placed["specificity_rank_placement"].isna().all()


def test_placement_is_computed_within_each_patient(tiny):
    """Each patient is ranked on its own, so the worst route in every patient is 1.0.

    The minimum is not asserted to be 0.0: with averaged ties the best placement can be
    above zero, as it is for patient B.
    """
    placed = add_placement(tiny)
    for _, block in placed.groupby("patient"):
        assert np.isclose(block["specificity_rank_placement"].max(), 1.0)
        assert block["specificity_rank_placement"].min() >= 0.0
        best = block.loc[block["specificity_rank"].idxmin(), "specificity_rank_placement"]
        assert best == block["specificity_rank_placement"].min()


def test_detection_table_counts_patients(example_routes):
    table = detection_table(example_routes)
    assert table.loc["APP_CD74", "patients_detected"] == 30
    assert table.loc["APP_CD74", "detection_rate"] == 1.0


def test_detection_rate_uses_given_denominator(example_routes):
    table = detection_table(example_routes, n_patients=60)
    assert table.loc["APP_CD74", "detection_rate"] == 0.5
