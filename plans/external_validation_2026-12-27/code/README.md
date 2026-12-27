# Running the external validation code

*How to re-run the two external validation analyses of the manuscript (Section 3.12).*
*Author: Alexander Rahman. Licence: MIT.*

The three scripts in this folder are the ones hashed with the plans in `../PLAN.sha256` and are
kept exactly as they were run. This note is not part of the hashed set.

| File | What it does |
|---|---|
| `score.py` | Scores each eligible patient on its own with LIANA+, with the settings of the lung analyses, and writes the myeloid to regulatory T-cell rows. Modes `real`, `shuffled` (seed 2026) and `cellchat`. |
| `analyse.py` | Takes the route table and prints every endpoint of a plan, `--plan breast` or `--plan lung`. Reads no expression data. |
| `fastrefs.py` | The matched and random reference scores used by `analyse.py`. |

## Requirements

Python 3.10 or newer with `genorelay`, `liana` 2.1.2, `anndata`, `scanpy`, `scipy` and `h5py`. The
versions used are listed in Supplementary Table 7 of the manuscript.

## Data

- Breast: the integrated breast cancer atlas at CELLxGENE, collection
  `9432ae97-4803-4b9f-8f64-2b41e42ad3cb`, dataset `de5416ef-bbfa-41f3-99d4-01a3554173f5`, as one
  `.h5ad` file with raw counts.
- Lung: the Leader and UKIM-V studies of the extended lung cancer atlas, CELLxGENE collection
  `edb893ee-4066-4128-9aec-5eb2b03f8287`, exported to a folder holding `counts.npz` (cells by genes,
  raw counts, SciPy sparse), `cells.csv` (one row per cell with the study, donor, preparation and
  cell-type columns of the atlas) and `genes.txt` (one gene symbol per line).

## Commands

Breast, six studies in the primary analysis:

```bash
python score.py --cohort breast --data breast_atlas.h5ad --out breast_real
python score.py --cohort breast --data breast_atlas.h5ad --out breast_shuffled --mode shuffled
python score.py --cohort breast --data breast_atlas.h5ad --out breast_cellchat --mode cellchat
python analyse.py --plan breast --routes breast_real/routes.csv.gz \
    --primary bassez_2021,pal_2021,wu_natgen_2021,qian_2020,tietscher_2023,wang_2024 \
    --shuffled breast_shuffled/routes.csv.gz --cellchat breast_cellchat/routes.csv.gz \
    --out breast_results
```

Lung, two studies:

```bash
python score.py --cohort lung2 --data atlas/ --out lung2_real
python analyse.py --plan lung --routes lung2_real/routes.csv.gz --out lung2_results
```

`score.py --dry-run` reads the cell labels only and prints the eligible patients: 108 in breast
across seven studies, of which the 104 in the six studies with at least ten eligible patients form
the primary analysis, and 41 in lung (29 and 12). `--no-pdc` and `--drop-prep` give the two
sensitivity analyses of the plans.

## Two things to know when re-running

- `score.py` keeps a per-patient cache in its output folder so that an interrupted run can resume.
  Use a new output folder for each cohort and mode, and start a fresh run in an empty folder: after
  a resumed run `donors.csv` lists only the patients scored in the last session, while
  `routes.csv.gz` is complete.
- `analyse.py --plan lung` prints the between-study comparison in its report and does not write it
  to `between_study.csv`; the report is the record for those figures.
