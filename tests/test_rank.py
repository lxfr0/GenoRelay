"""Tests for rank.py: the decision table.

Purpose
    Checks that recurrence and distinctiveness are allowed to disagree, that the two
    planted routes of the example cohort are separated, and above all that a patient where
    no fair comparison could be built is counted as unknown and never as a failure.

Inputs
    Frames built in the test file, including the planted pair.

Outputs
    pytest results. 9 tests.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

import numpy as np
import pandas as pd
import pytest

from genorelay.io import prepare_routes
from genorelay.rank import decision_table, joint_support, recurrence_table


def test_recurrence_and_specificity_can_disagree(example_routes):
    """The whole point of the package: the two orderings are not the same.

    In the example cohort APP_CD74 is detected in every patient, so it is first on
    recurrence, and it is the least distinctive route, so it is last on specificity.
    """
    table = recurrence_table(example_routes)
    assert table.loc["APP_CD74", "recurrence_rank"] == 1
    assert table.loc["APP_CD74", "specificity_position"] == len(table)
    assert table.loc["CXCL12_CXCR4", "specificity_position"] == 1


def test_recurrence_table_counts_top_fifth_patients(example_routes):
    table = recurrence_table(example_routes)
    assert table.loc["CXCL12_CXCR4", "patients_top_fifth"] == 30
    assert table.loc["APP_CD74", "patients_top_fifth"] == 0


def test_joint_support_separates_the_two_planted_routes(example_routes):
    support = joint_support(example_routes, ["CXCL12_CXCR4", "APP_CD74"])
    assert support.loc["CXCL12_CXCR4", "patients_supported"] == 30
    assert support.loc["APP_CD74", "patients_supported"] == 0
    assert support.loc["APP_CD74", "wilson_high"] < 0.12


def test_unknown_patients_are_not_counted_as_failures():
    """A patient with too few matchable references must widen the bounds, not lower the count."""
    rows = []
    for index in range(10):
        patient = f"P{index:02d}"
        rows.append(dict(patient=patient, ligand="CXCL12", receptor="CXCR4", ligand_props=0.5,
                         receptor_props=0.5, ligand_means=1.0, receptor_means=1.0,
                         specificity_rank=0.01))
        # only two possible references, below min_references
        for filler in range(2):
            rows.append(dict(patient=patient, ligand=f"L{filler}", receptor=f"R{filler}",
                             ligand_props=0.5, receptor_props=0.5, ligand_means=1.0,
                             receptor_means=1.0, specificity_rank=0.5))
    support = joint_support(prepare_routes(pd.DataFrame(rows)), ["CXCL12_CXCR4"], min_references=5)
    row = support.loc["CXCL12_CXCR4"]
    assert row["patients_detected"] == 10
    assert row["patients_unknown"] == 10
    assert row["patients_supported"] == 0
    assert row["rate_low"] == 0.0
    assert row["rate_high"] == 1.0          # the unknowns could all have been successes
    assert np.isnan(row["support_rate_of_decided"])


def test_bounds_meet_when_nothing_is_unknown(example_routes):
    support = joint_support(example_routes, ["CXCL12_CXCR4"])
    row = support.loc["CXCL12_CXCR4"]
    assert row["patients_unknown"] == 0
    assert row["rate_low"] == row["rate_high"]


def test_cutoff_changes_the_count(example_routes):
    strict = joint_support(example_routes, ["CXCL12_CXCR4"], cutoff=0.0)
    lenient = joint_support(example_routes, ["CXCL12_CXCR4"], cutoff=0.5)
    assert strict.loc["CXCL12_CXCR4", "patients_supported"] <= lenient.loc["CXCL12_CXCR4", "patients_supported"]


def test_decision_table_keeps_both_orderings_and_does_not_blend_them(example_routes):
    table = decision_table(example_routes, ["CXCL12_CXCR4", "APP_CD74"])
    assert list(table.index) == ["CXCL12_CXCR4", "APP_CD74"]
    for column in ("recurrence_rank", "specificity_position", "patients_supported", "rate_low", "rate_high"):
        assert column in table.columns
    assert not any("score" in c or "combined" in c for c in table.columns)


def test_decision_table_marks_a_route_nobody_detected(example_routes):
    table = decision_table(example_routes, ["CXCL12_CXCR4", "GHOST_ROUTE"])
    assert table.loc["GHOST_ROUTE", "note"] == "not detected in any patient"
    assert pd.isna(table.loc["GHOST_ROUTE", "patients_detected"])


def test_panel_members_do_not_serve_as_each_others_references(example_routes):
    """With the panel excluded, APP_CD74 cannot be propped up by CXCL12_CXCR4 and vice versa."""
    included = joint_support(example_routes, ["CXCL12_CXCR4", "APP_CD74"], exclude_panel=False)
    excluded = joint_support(example_routes, ["CXCL12_CXCR4", "APP_CD74"], exclude_panel=True)
    assert excluded.loc["APP_CD74", "patients_supported"] == 0
    assert included.loc["APP_CD74", "patients_supported"] == 0
