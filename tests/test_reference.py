"""Tests for reference.py: the matched control.

Purpose
    Checks that references never share a gene with the route they judge, including through
    complex members, that they really are the nearest rows on the matching columns, that
    panel members are kept out of each other's reference sets, and that ties take half
    credit.

Inputs
    Frames built in the test file with references placed at known distances.

Outputs
    pytest results. 10 tests.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

import numpy as np
import pandas as pd

from genorelay.io import prepare_routes
from genorelay.reference import MatchScales, matched_placement, matched_references


def _cohort(rows):
    return prepare_routes(pd.DataFrame(rows))


def _row(patient, lig, rec, props, means, score):
    return {
        "patient": patient,
        "ligand": lig,
        "receptor": rec,
        "ligand_props": props,
        "receptor_props": props,
        "ligand_means": means,
        "receptor_means": means,
        "specificity_rank": score,
    }


def test_references_never_share_a_gene_with_the_target():
    frame = _cohort(
        [
            _row("A", "CXCL12", "CXCR4", 0.5, 1.0, 0.01),
            _row("A", "CXCL12", "ACKR3", 0.5, 1.0, 0.02),   # shares the ligand
            _row("A", "CXCL14", "CXCR4", 0.5, 1.0, 0.03),   # shares the receptor
            _row("A", "VCAN", "SELL", 0.5, 1.0, 0.04),      # shares nothing
        ]
    )
    refs = matched_references(frame, "CXCL12_CXCR4", n_references=10)
    assert refs["route"].tolist() == ["VCAN_SELL"]


def test_complex_members_count_as_shared_genes():
    frame = _cohort(
        [
            _row("A", "COL1A1", "ITGA1_ITGB1", 0.5, 1.0, 0.01),
            _row("A", "LAMA1", "ITGB1_ITGA7", 0.5, 1.0, 0.02),  # shares ITGB1
            _row("A", "VCAN", "SELL", 0.5, 1.0, 0.03),
        ]
    )
    refs = matched_references(frame, "COL1A1_ITGA1_ITGB1", n_references=10)
    assert refs["route"].tolist() == ["VCAN_SELL"]


def test_references_are_the_nearest_on_the_matching_columns():
    frame = _cohort(
        [
            _row("A", "T", "T", 0.50, 1.0, 0.01),
            _row("A", "NEAR", "NEAR", 0.52, 1.0, 0.50),
            _row("A", "MID", "MID", 0.70, 1.0, 0.50),
            _row("A", "FAR", "FAR", 0.95, 1.0, 0.50),
        ]
    )
    refs = matched_references(frame, "T_T", n_references=2)
    assert refs["route"].tolist() == ["NEAR_NEAR", "MID_MID"]


def test_panel_members_can_be_excluded_from_each_others_references():
    frame = _cohort(
        [
            _row("A", "CXCL12", "CXCR4", 0.5, 1.0, 0.01),
            _row("A", "APP", "CD74", 0.5, 1.0, 0.90),
            _row("A", "VCAN", "SELL", 0.5, 1.0, 0.50),
        ]
    )
    refs = matched_references(frame, "CXCL12_CXCR4", n_references=10, exclude={"APP_CD74"})
    assert refs["route"].tolist() == ["VCAN_SELL"]


def test_placement_is_zero_when_the_route_beats_every_reference():
    rows = [_row("A", "T", "T", 0.5, 1.0, 0.01)]
    rows += [_row("A", f"L{i}", f"R{i}", 0.5, 1.0, 0.5) for i in range(10)]
    placement, used = matched_placement(_cohort(rows), "T_T")
    assert placement == 0.0
    assert used == 10


def test_placement_is_one_when_every_reference_beats_the_route():
    rows = [_row("A", "T", "T", 0.5, 1.0, 0.99)]
    rows += [_row("A", f"L{i}", f"R{i}", 0.5, 1.0, 0.5) for i in range(10)]
    placement, _ = matched_placement(_cohort(rows), "T_T")
    assert placement == 1.0


def test_placement_counts_the_share_of_better_references():
    rows = [_row("A", "T", "T", 0.5, 1.0, 0.50)]
    rows += [_row("A", f"L{i}", f"R{i}", 0.5, 1.0, 0.1) for i in range(2)]   # better
    rows += [_row("A", f"M{i}", f"S{i}", 0.5, 1.0, 0.9) for i in range(8)]   # worse
    placement, used = matched_placement(_cohort(rows), "T_T", n_references=10)
    assert used == 10
    assert placement == 0.2


def test_too_few_references_is_unknown_not_a_failure():
    rows = [_row("A", "T", "T", 0.5, 1.0, 0.01)]
    rows += [_row("A", f"L{i}", f"R{i}", 0.5, 1.0, 0.5) for i in range(3)]
    placement, used = matched_placement(_cohort(rows), "T_T", min_references=5)
    assert np.isnan(placement)
    assert used == 3


def test_absent_route_gives_no_references():
    frame = _cohort([_row("A", "L", "R", 0.5, 1.0, 0.5)])
    assert matched_references(frame, "NOT_HERE").empty
    placement, used = matched_placement(frame, "NOT_HERE")
    assert np.isnan(placement) and used == 0


def test_match_scales_change_which_references_are_chosen():
    frame = _cohort(
        [
            _row("A", "T", "T", 0.50, 1.00, 0.01),
            {**_row("A", "PROPS", "PROPS", 0.50, 2.00, 0.5)},   # same props, far means
            {**_row("A", "MEANS", "MEANS", 0.80, 1.00, 0.5)},   # far props, same means
        ]
    )
    tight_props = matched_references(frame, "T_T", n_references=1, scales=MatchScales(props=0.01, means=10.0))
    tight_means = matched_references(frame, "T_T", n_references=1, scales=MatchScales(props=10.0, means=0.01))
    assert tight_props["route"].iloc[0] == "PROPS_PROPS"
    assert tight_means["route"].iloc[0] == "MEANS_MEANS"
