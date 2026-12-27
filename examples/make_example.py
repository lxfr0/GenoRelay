"""Build the synthetic cohort shipped as examples/example_routes.csv.

Purpose
    Gives the package an example with a known right answer, so that the quickstart, the
    tests and a first-time reader all have something to run against without needing
    patient data.

Inputs
    Nothing but its own constants: 30 patients, 42 routes, random seed 20261226, so the
    file it writes is reproducible byte for byte.

Outputs
    examples/example_routes.csv. Two routes are planted. ``CXCL12_CXCR4`` is given a good
    specificity score in every patient while its genes sit in a middling fraction of
    cells, so matched references exist for it. ``APP_CD74`` is detected everywhere and is
    given a poor specificity score, so recurrence and distinctiveness disagree about it,
    which is the behaviour the package exists to expose.

Usage
    python examples/make_example.py

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

import numpy as np
import pandas as pd

RNG = np.random.default_rng(1337)
N_PATIENTS = 30
N_FILLER = 40


def main(path: str = "examples/example_routes.csv") -> None:
    rows = []
    for index in range(N_PATIENTS):
        patient = f"P{index:02d}"
        for filler in range(N_FILLER):
            rows.append(
                {
                    "patient": patient,
                    "ligand": f"LIG{filler:02d}",
                    "receptor": f"REC{filler:02d}",
                    "ligand_props": float(RNG.uniform(0.05, 0.9)),
                    "receptor_props": float(RNG.uniform(0.05, 0.9)),
                    "ligand_means": float(RNG.uniform(0.1, 3.0)),
                    "receptor_means": float(RNG.uniform(0.1, 3.0)),
                    "specificity_rank": float(RNG.uniform(0.0, 1.0)),
                }
            )
        rows.append(
            {
                "patient": patient,
                "ligand": "CXCL12",
                "receptor": "CXCR4",
                "ligand_props": 0.45 + float(RNG.normal(0, 0.03)),
                "receptor_props": 0.40 + float(RNG.normal(0, 0.03)),
                "ligand_means": 1.4 + float(RNG.normal(0, 0.1)),
                "receptor_means": 1.2 + float(RNG.normal(0, 0.1)),
                "specificity_rank": float(RNG.uniform(0.0, 0.02)),
            }
        )
        rows.append(
            {
                "patient": patient,
                "ligand": "APP",
                "receptor": "CD74",
                "ligand_props": 0.88 + float(RNG.normal(0, 0.02)),
                "receptor_props": 0.92 + float(RNG.normal(0, 0.02)),
                "ligand_means": 2.6 + float(RNG.normal(0, 0.1)),
                "receptor_means": 3.1 + float(RNG.normal(0, 0.1)),
                "specificity_rank": float(RNG.uniform(0.80, 0.99)),
            }
        )
    frame = pd.DataFrame(rows)
    frame.to_csv(path, index=False)
    print(f"wrote {path}: {len(frame)} rows, {frame.patient.nunique()} patients")


if __name__ == "__main__":
    main()
