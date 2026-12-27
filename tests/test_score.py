"""Tests for score.py: the optional wrapper around LIANA+.

Purpose
    Checks that the table returned by ``score_patient`` has one ``ligand`` and one
    ``receptor`` column holding the complex, whether the scoring engine returns complex
    columns only or complex and bare symbol columns together, and that the result passes
    ``prepare_routes`` unchanged. One test uses a stand-in for the engine so that it runs
    without LIANA+; one runs LIANA+ itself on a small simulated patient and is skipped
    when LIANA+ is not installed.

Inputs
    A stand-in result frame built in the test file, and a simulated count matrix.

Outputs
    pytest results. 3 tests.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

import sys
import types

import numpy as np
import pandas as pd
import pytest

from genorelay import score
from genorelay.io import prepare_routes


def _engine_result(with_bare: bool) -> pd.DataFrame:
    frame = pd.DataFrame(
        {
            "source": ["Myeloid", "Myeloid"],
            "target": ["Treg", "Treg"],
            "ligand_complex": ["MIF", "MIF"],
            "receptor_complex": ["CD44_CD74", "CD74_CXCR4"],
            "ligand_props": [0.5, 0.5],
            "receptor_props": [0.4, 0.3],
            "ligand_means": [1.0, 1.0],
            "receptor_means": [0.8, 0.6],
            "specificity_rank": [0.01, 0.2],
            "magnitude_rank": [0.02, 0.3],
        }
    )
    if with_bare:
        frame.insert(2, "ligand", ["MIF", "MIF"])
        frame.insert(3, "receptor", ["CD74", "CD74"])
    return frame


@pytest.mark.parametrize("with_bare", [False, True])
def test_score_patient_returns_one_ligand_and_one_receptor_column(monkeypatch, with_bare):
    fake = types.ModuleType("liana")
    fake.mt = types.SimpleNamespace(rank_aggregate=lambda adata, **kwargs: _engine_result(with_bare))
    monkeypatch.setitem(sys.modules, "liana", fake)
    table = score.score_patient(object(), groupby="group", patient="P1", source="Myeloid", target="Treg")
    assert not table.columns.duplicated().any()
    assert table["receptor"].tolist() == ["CD44_CD74", "CD74_CXCR4"]
    assert ("receptor_member" in table.columns) == with_bare
    prepared = prepare_routes(table)
    assert prepared["route"].tolist() == ["MIF_CD44_CD74", "MIF_CD74_CXCR4"]


def test_score_patient_on_a_real_liana_run():
    pytest.importorskip("liana")
    anndata = pytest.importorskip("anndata")
    import liana

    resource = liana.rs.select_resource("consensus")
    genes = sorted({g for column in ("ligand", "receptor") for name in resource[column] for g in name.split("_")})
    rng = np.random.default_rng(0)
    counts = rng.poisson(1.0, size=(120, len(genes))).astype(np.float32)
    adata = anndata.AnnData(counts, obs=pd.DataFrame({"group": ["Myeloid"] * 60 + ["Treg"] * 60},
                                                    index=[f"c{i}" for i in range(120)]),
                            var=pd.DataFrame(index=genes))
    adata = score.normalise(adata)
    table = score.score_patient(adata, groupby="group", patient="P1", source="Myeloid", target="Treg",
                                n_perms=10)
    assert len(table) > 0
    assert not table.columns.duplicated().any()
    prepared = prepare_routes(table)
    assert prepared["patient"].eq("P1").all()
    assert prepared["route"].is_unique
