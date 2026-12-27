"""Tests for io.py: reading and validating a route table.

Purpose
    Checks that a bad table is rejected with a message that names the problem, and that
    LIANA+ column names and complex columns are handled, including the case where two
    receptor complexes share a member and would otherwise collide into one route, and the
    three input forms: bare symbols only, complex columns only, and both.

Inputs
    Frames built in the test file.

Outputs
    pytest results. 9 tests.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

import pandas as pd
import pytest

from genorelay.io import prepare_routes, resolve_complex_columns, route_key


def _frame(**overrides):
    base = {
        "patient": ["A"],
        "ligand": ["CXCL12"],
        "receptor": ["CXCR4"],
        "ligand_props": [0.4],
        "receptor_props": [0.3],
        "ligand_means": [1.0],
        "receptor_means": [1.0],
        "specificity_rank": [0.01],
    }
    base.update(overrides)
    return pd.DataFrame(base)


def test_route_key_joins_with_underscore():
    assert route_key(_frame()).tolist() == ["CXCL12_CXCR4"]


def test_liana_column_names_are_renamed():
    frame = _frame().rename(columns={"ligand": "ligand_complex", "receptor": "receptor_complex", "patient": "pid"})
    out = prepare_routes(frame)
    assert out["route"].tolist() == ["CXCL12_CXCR4"]
    assert "patient" in out.columns


def test_missing_column_is_reported_by_name():
    frame = _frame().drop(columns=["ligand_means"])
    with pytest.raises(ValueError, match="ligand_means"):
        prepare_routes(frame)


def test_duplicate_route_in_one_patient_is_rejected():
    frame = pd.concat([_frame(), _frame()], ignore_index=True)
    with pytest.raises(ValueError, match="same route twice"):
        prepare_routes(frame)


def test_same_route_in_two_patients_is_fine():
    frame = pd.concat([_frame(), _frame(patient=["B"])], ignore_index=True)
    assert len(prepare_routes(frame)) == 2


def test_complex_columns_win_over_bare_symbols():
    """Two complexes can share a member, so the bare symbols do not identify a route.

    MIF->CD44_CD74 and MIF->CD74_CXCR4 both have CD74 as the bare receptor. Keyed on the
    bare symbol they collide; keyed on the complex they are two routes, which is correct.
    """
    frame = pd.DataFrame(
        {
            "patient": ["A", "A"],
            "ligand": ["MIF", "MIF"],
            "receptor": ["CD74", "CD74"],
            "ligand_complex": ["MIF", "MIF"],
            "receptor_complex": ["CD44_CD74", "CD74_CXCR4"],
            "ligand_props": [0.5, 0.5],
            "receptor_props": [0.5, 0.5],
            "ligand_means": [1.0, 1.0],
            "receptor_means": [1.0, 1.0],
            "specificity_rank": [1.0, 1.0],
        }
    )
    out = prepare_routes(frame)
    assert out["route"].tolist() == ["MIF_CD44_CD74", "MIF_CD74_CXCR4"]
    assert out["receptor_member"].tolist() == ["CD74", "CD74"]


def test_bare_symbols_are_used_when_no_complex_column_exists():
    out = prepare_routes(_frame())
    assert out["route"].tolist() == ["CXCL12_CXCR4"]
    assert "receptor_member" not in out.columns


def test_complex_columns_alone_are_renamed():
    frame = _frame().rename(columns={"ligand": "ligand_complex", "receptor": "receptor_complex"})
    out = prepare_routes(frame)
    assert out["route"].tolist() == ["CXCL12_CXCR4"]
    assert "ligand_complex" not in out.columns and "receptor_member" not in out.columns


def test_complex_conversion_is_safe_to_apply_twice():
    frame = _frame()
    frame["ligand_complex"] = ["CXCL12"]
    frame["receptor_complex"] = ["ACKR3_CXCR4"]
    once = resolve_complex_columns(frame)
    twice = resolve_complex_columns(once)
    assert list(once.columns) == list(twice.columns)
    assert not once.columns.duplicated().any()
    assert prepare_routes(once)["route"].tolist() == ["CXCL12_ACKR3_CXCR4"]
