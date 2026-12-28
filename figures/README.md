# Figures

The scripts that draw the seven figures of the paper, with the tables they read.

```
python3 make_figs_corrected.py          # Figure 1, Figure 3, Figure 4
python3 make_fig2_new.py                # Figure 2
python3 make_fig_head2head_corrected.py # Figure 5
python3 make_fig6_corrected.py          # Figure 6
python3 make_fig7_validation.py         # Figure 7
```

Each writes PNG and PDF into `out/`. They need `matplotlib`, `pandas`, `numpy` and this package
(`pip install -e ..`, or they add `../src` to the path themselves). Run from this directory, or
from anywhere: every path is relative to the script.

Rerunning all five reproduces the figures in the paper pixel for pixel.

## The tables in `data/`

| File | What it is |
|---|---|
| `treg_routes.csv.gz`, `treg_all_routes.csv`, `treg_panel.csv` | Per-donor LIANA+ scores, route summaries and the six-route panel, myeloid to regulatory T cell, 34 donors in five cohorts. |
| `cd8_all_routes.csv` | The same summary for the myeloid to CD8 T-cell direction, 38 donors. |
| `shuffled_routes.csv.gz` | The same scoring with the cell-type labels shuffled, the diagnostic of Section 3.10. |
| `coverage_table.csv` | Reference coverage and CellChat significance for all 253 routes. |
| `cross_cohort_ranges.csv` | Between-cohort spread of each statistic for the 81 routes detected in all five lung cohorts. |
| `cellchat_vs_genorelay.csv` | The route-by-route comparison of Section 3.7. |
| `german_patients.csv`, `german_joint.csv`, `german_panel_routes_per_patient.csv` | The replication atlas, 343 patients, stromal to T cell. |
| `validation_lung_routes.csv.gz`, `validation_breast_routes.csv.gz` | Per-patient scores of the two external validations, 41 lung and 104 breast patients. |

These are the outputs of the scoring scripts in `../analysis/` and of the locked code in
`../plans/external_validation_2026-12-27/code/`, run on the cohorts listed in the paper's data
availability statement. They are archived here so the figures can be redrawn without rescoring.
