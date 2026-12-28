# Analysis scripts

The scoring runs behind the paper, archived as they were run. They are not part of the package and
nothing in the package imports them.

| Script | What it produced |
|---|---|
| `scoring/run_ext.py` | Per-donor LIANA+ ranking, myeloid to regulatory T cell, 34 donors in five lung cohorts (Sections 3.2 to 3.9). |
| `scoring/run_cd8.py` | The same in the myeloid to CD8 T-cell direction, 38 donors. |
| `scoring/run_cellchat.py` | The CellChat and CellPhoneDB scores of the same donors, through the same LIANA+ call pattern. |
| `scoring/run_shuffled.py` | The same ranking with the cell-type labels shuffled within each donor, the diagnostic of Section 3.10. |
| `scoring/compare_old_new.py` | The comparison that checked the plasmacytoid dendritic cell grouping against the plan. |
| `calibration/run_shuffled.py`, `calibration/analyse_calib.py` | The shuffled-label calibration of the plan in `../plans/calibration_shuffled_2026-12-26/`. |

Their outputs are the tables in `../figures/data/`, so the figures and the numbers can be checked
without running them again.

## Running them

They read the cohort files named in the paper's data availability statement. Those files are large
and are not redistributed here; the path at the top of each script is the path it had on the machine
it ran on, and must be pointed at your own copy. They need `liana`, `anndata`, `scanpy`, `scipy`,
`numpy` and `pandas`; the versions used are in Supplementary Table 7.

The external validation of Section 3.12 is not here. Its code was hashed together with its plan
before the cohorts were scored and is kept under `../plans/external_validation_2026-12-27/code/`,
with `PLAN.sha256` and a guide to running it.

One line was changed after the fact: the docstring of four scripts named the digest of a plan file
that was later edited, so it now names that plan's timestamp instead. No code was changed.
