import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from genorelay.io import prepare_routes  # noqa: E402


@pytest.fixture
def example_routes() -> pd.DataFrame:
    """The shipped synthetic cohort, 30 patients."""
    return prepare_routes(pd.read_csv(ROOT / "examples" / "example_routes.csv"))


@pytest.fixture
def tiny() -> pd.DataFrame:
    """A four-route, two-patient table with scores chosen by hand."""
    rows = []
    for patient, scores in (("A", [0.1, 0.4, 0.7, 0.9]), ("B", [0.2, 0.2, 0.5, 0.8])):
        for index, score in enumerate(scores):
            rows.append(
                {
                    "patient": patient,
                    "ligand": f"L{index}",
                    "receptor": f"R{index}",
                    "ligand_props": 0.5,
                    "receptor_props": 0.5,
                    "ligand_means": 1.0,
                    "receptor_means": 1.0,
                    "specificity_rank": score,
                }
            )
    return prepare_routes(pd.DataFrame(rows))
