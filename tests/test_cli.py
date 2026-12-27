"""Tests for cli.py: the two commands, run as a user runs them.

Purpose
    Runs the installed commands in a subprocess and checks the files they write, including
    that rank records its parameters in settings.json so a table can be traced back to its
    run.

Inputs
    A temporary directory and the example route table.

Outputs
    pytest results. 5 tests.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "example_routes.csv"


def _run(args, **kwargs):
    env = {"PYTHONPATH": str(ROOT / "src")}
    return subprocess.run(
        [sys.executable, "-m", "genorelay.cli", *args],
        capture_output=True, text=True, cwd=ROOT, env={**dict(**kwargs.pop("env", {})), **env},
        check=False, **kwargs,
    )


def test_rank_writes_the_table_and_the_settings(tmp_path):
    result = _run([
        "rank", "--routes", str(EXAMPLE),
        "--panel", "CXCL12_CXCR4,APP_CD74",
        "--out", str(tmp_path),
    ])
    assert result.returncode == 0, result.stderr
    table = pd.read_csv(tmp_path / "decision_table.csv", index_col=0)
    assert table.loc["CXCL12_CXCR4", "patients_supported"] == 30
    assert table.loc["APP_CD74", "patients_supported"] == 0
    settings = json.loads((tmp_path / "settings.json").read_text())
    assert settings["patients"] == 30
    assert settings["cutoff"] == 0.20
    assert settings["panel"] == ["CXCL12_CXCR4", "APP_CD74"]


def test_panel_can_be_given_as_a_file(tmp_path):
    panel = tmp_path / "panel.txt"
    panel.write_text("CXCL12_CXCR4\nAPP_CD74\n")
    result = _run(["rank", "--routes", str(EXAMPLE), "--panel", str(panel), "--out", str(tmp_path / "o")])
    assert result.returncode == 0, result.stderr
    assert len(pd.read_csv(tmp_path / "o" / "decision_table.csv")) == 2


def test_all_routes_flag_writes_every_route(tmp_path):
    result = _run([
        "rank", "--routes", str(EXAMPLE), "--panel", "CXCL12_CXCR4",
        "--out", str(tmp_path), "--all-routes",
    ])
    assert result.returncode == 0, result.stderr
    assert len(pd.read_csv(tmp_path / "all_routes.csv")) == 42


def test_compare_prints_json():
    result = _run(["compare", "--routes", str(EXAMPLE), "--pair-a", "CXCL12_CXCR4", "--pair-b", "APP_CD74"])
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["patients_with_both"] == 30
    assert payload["patients_a_more_distinctive"] == 30
    assert payload["sign_test_p"] < 1e-8


def test_missing_column_fails_with_a_clear_message(tmp_path):
    bad = tmp_path / "bad.csv"
    pd.read_csv(EXAMPLE).drop(columns=["ligand_means"]).to_csv(bad, index=False)
    result = _run(["compare", "--routes", str(bad), "--pair-a", "A_B", "--pair-b", "C_D"])
    assert result.returncode != 0
    assert "ligand_means" in result.stderr
