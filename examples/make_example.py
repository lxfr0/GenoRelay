"""Build the small synthetic cohort shipped in examples/example_routes.csv.

Two routes are planted with a known answer so the example has something to show:

* ``CXCL12_CXCR4`` is given a good specificity score in every patient, and its genes are
  detected in a middling fraction of cells, so matched references can be found for it;
* ``APP_CD74`` is detected in every patient and in a large fraction of cells, but its
  specificity score is poor, so it should lose the paired comparison in every patient.

Everything else is filler drawn from a fixed seed. Nothing here is real data.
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
