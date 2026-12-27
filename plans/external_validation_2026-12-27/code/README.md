# Reproducing the GenoRelay external validations

*How to re-run the two external validation analyses of the manuscript (Section 3.12), from the public
atlases to the reported numbers.*
*Author: Alexander Rahman. Licence: MIT.*

This guide covers the myeloid-to-regulatory-T-cell analyses in Section 3.12 and Table 8. Set 5 tests whether CD86–CTLA4 ranks in the top 5% within additional lung patients. Set 6 compares the stability of two rankings across breast cancer studies. Its CD86–CTLA4 analysis is a secondary positive control.

Start in an extracted GenoRelay source tree. Use the commands in one Bash session on Linux or WSL. Keep data and outputs outside the checkout. The two plans, score.py, analyse.py and fastrefs.py are covered by the five entries in PLAN.sha256. This guide and prepare_lung.py are later reproducibility aids. Neither changes the frozen analysis.

## 1. Check the source and environment

The original analyses used GenoRelay 0.3.1. Version 0.3.2 adds the validation scripts and two package fixes, with the ranking functions unchanged. Record the exact version and dependency list for any repeat run. The following setup uses a fresh environment and LIANA+ 2.1.2. Supplementary Table 7 lists the original dependency versions. For a direct comparison with the manuscript environment use those versions, including Python 3.13, where available.

```bash
set -euo pipefail
ROOT="$PWD"
PLAN="$ROOT/plans/external_validation_2026-12-27"
CODE="$PLAN/code"
DATA="$HOME/genorelay-data"
mkdir -p "$DATA" "$HOME/genorelay-runs"
RUN="$(mktemp -d "$HOME/genorelay-runs/validation.XXXXXXXX")"
printf 'Run directory: %s\n' "$RUN"
(cd "$PLAN" && sha256sum -c PLAN.sha256)
python3 -m venv "$RUN/venv"
source "$RUN/venv/bin/activate"
python -m pip install '.[score,test]' 'liana==2.1.2' scanpy scipy h5py
python -m pip freeze > "$RUN/environment.txt"
python -m pytest -q | tee "$RUN/tests.txt"
python "$CODE/score.py" --help
python "$CODE/analyse.py" --help
```

Version 0.3.2 has 58 tests. Installing only the test extra can skip the LIANA integration check. The original analysis release had 50 tests. Run the German lung replication and the separate 200-partition analysis using [the validation instructions](../../../validation/README.md).

## 2. Get the exact atlas versions

The H5AD downloads total about 22.8 GB before intermediate files. Check the data terms for each collection. The source code licence applies to code. Keep donor-level inputs and outputs in a private data directory.

| Set | Source | Dataset ID | Pinned H5AD |
|---|---|---|---|
| 5 | [Extended lung atlas](https://cellxgene.cziscience.com/collections/edb893ee-4066-4128-9aec-5eb2b03f8287) | `1e6a6ef9-7ec9-4c90-bbfb-2ad3c3165fd1` | [5b319723, 17,616,543,376 bytes](https://datasets.cellxgene.cziscience.com/5b319723-5f04-40b9-b044-1683e8a913e5.h5ad) |
| 6 | [Integrated breast atlas](https://cellxgene.cziscience.com/collections/9432ae97-4803-4b9f-8f64-2b41e42ad3cb) | `de5416ef-bbfa-41f3-99d4-01a3554173f5` | [0fbf6fa3, 5,168,188,774 bytes](https://datasets.cellxgene.cziscience.com/0fbf6fa3-8463-46ab-bda8-9703848b58db.h5ad) |

If these files are already present under the names below, skip their downloads. To resume an incomplete download, use the same command.

```bash
curl -fL --retry 3 -C - -o "$DATA/lung.h5ad" https://datasets.cellxgene.cziscience.com/5b319723-5f04-40b9-b044-1683e8a913e5.h5ad
curl -fL --retry 3 -C - -o "$DATA/breast.h5ad" https://datasets.cellxgene.cziscience.com/0fbf6fa3-8463-46ab-bda8-9703848b58db.h5ad
test "$(stat -c %s "$DATA/lung.h5ad")" = 17616543376
test "$(stat -c %s "$DATA/breast.h5ad")" = 5168188774
(cd "$DATA" && echo '2e187a5bcbff98f892321bdc13fd894923ccfe5108622f2998427aabeaf6b952  breast.h5ad' | sha256sum -c -)
```

## 3. Prepare lung counts and verify the labels

The helper retains single cells from primary lung adenocarcinomas in Leader_Merad_2021 and UKIM-V. It preserves source row order, reads integer counts from raw/X and takes gene names from raw/var/feature_name. It maps study, donor_id, ann_coarse, ann_fine and dataset to the cohort, donor, group, label and dataset fields needed by the scorer. The original row number is included for auditing. The scorer separates the fine label “T cell regulatory” from the broad T-cell group and pools samples by donor.

Expected outputs are counts.npz, cells.csv and genes.txt with 160,101 cells, 17,764 genes and 203,832,609 stored counts. If an equivalent verified extraction already exists, point LUNG to it and skip the preparation command. Breast scoring reads the original H5AD directly, using cell_type, author_cell_type, donor_id and batch. The CD4_Treg annotation overrides the broader label.

```bash
LUNG="$RUN/lung_input"
BREAST="$DATA/breast.h5ad"
python "$CODE/prepare_lung.py" --h5ad "$DATA/lung.h5ad" --out "$LUNG"
python "$CODE/score.py" --cohort lung2 --data "$LUNG" --out "$RUN/check_lung" --dry-run
python "$CODE/score.py" --cohort lung2 --data "$LUNG" --out "$RUN/check_lung_drop" --drop-prep --dry-run
python "$CODE/score.py" --cohort breast --data "$BREAST" --out "$RUN/check_breast" --dry-run
```

Eligibility requires at least ten myeloid and ten regulatory T cells in the same patient. Lung should give 41 of 42 donors, 29 Leader and 12 UKIM-V. Removing sorted and CD2-enriched preparations gives 37, split 25 and 12. Breast should give 108 eligible donors from seven studies. Six studies contribute 104 to the primary analysis. Retain the four Liu donors for sensitivity analysis.

## 4. Run the lung analysis and sensitivity

Each scoring configuration has a separate directory. The scripts write a per-donor cache and routes.csv.gz. Save console output with tee. The frozen lung analysis prints the between-study estimates to standard output and leaves between_study.csv empty. Use the saved log for this comparison.

```bash
python "$CODE/score.py" --cohort lung2 --data "$LUNG" --out "$RUN/lung_real"
python "$CODE/analyse.py" --plan lung --eligible 41 --routes "$RUN/lung_real/routes.csv.gz" --out "$RUN/lung_results" | tee "$RUN/lung_results.txt"
python "$CODE/score.py" --cohort lung2 --data "$LUNG" --drop-prep --out "$RUN/lung_drop"
python "$CODE/analyse.py" --plan lung --eligible 37 --routes "$RUN/lung_drop/routes.csv.gz" --out "$RUN/lung_drop_results" | tee "$RUN/lung_drop_results.txt"
```

## 5. Run the breast analysis and sensitivity

Score all eligible patients first. Pass the six study names in the order below when analyzing the primary cohort. The bootstrap processes the studies in this order. Omitting the study list changes the comparison. The script also evaluates all seven studies and leaves each primary study out in turn.

```bash
SIX=bassez_2021,pal_2021,wu_natgen_2021,qian_2020,tietscher_2023,wang_2024
python "$CODE/score.py" --cohort breast --data "$BREAST" --mode real --out "$RUN/breast_real"
python "$CODE/score.py" --cohort breast --data "$BREAST" --mode shuffled --out "$RUN/breast_shuffle"
python "$CODE/score.py" --cohort breast --data "$BREAST" --mode cellchat --out "$RUN/breast_cellchat"
python "$CODE/analyse.py" --plan breast --primary "$SIX" --eligible 104 \
    --routes "$RUN/breast_real/routes.csv.gz" --shuffled "$RUN/breast_shuffle/routes.csv.gz" \
    --cellchat "$RUN/breast_cellchat/routes.csv.gz" --out "$RUN/breast_results" | tee "$RUN/breast_results.txt"
python "$CODE/score.py" --cohort breast --data "$BREAST" --no-pdc --out "$RUN/breast_no_pdc"
python "$CODE/analyse.py" --plan breast --primary "$SIX" --eligible 104 \
    --routes "$RUN/breast_no_pdc/routes.csv.gz" --out "$RUN/breast_no_pdc_results" | tee "$RUN/breast_no_pdc_results.txt"
```

## 6. Check the results

| Run | Patients and route rows in analysis | Expected result |
|---|---|---|
| Lung primary | 41 and 5,294 | CD86–CTLA4 in the top 5% for 35/41. Among 40 detecting both pairs, 40 favored CD86–CTLA4 over APP–CD74. |
| Lung without sorted or enriched preparations | 37 and 4,912 | 32/37 in the top 5%. |
| Breast primary | 104 and 13,150 | 99 orderable routes. Placement minus raw spread −0.0105, 95% interval −0.0370 to +0.0240. Inconclusive. |
| Breast full list | Same 104 | 125 shared routes. Difference −0.0120, 95% interval −0.0223 to +0.0225. |
| Breast positive control | 100 detecting among 104 | CD86–CTLA4 in the top 5% for 85/100. |
| Breast without plasmacytoid dendritic cells | 104 and 13,215 | 98 orderable routes. Difference −0.0154. Positive control 86/101. |

Keep both analysis logs and panel_support.csv files. For breast, between_study.csv includes the differences, limits and invalid bootstrap counts. The recorded main and full-list results excluded 23 and 18 invalid draws respectively out of 2,000. Keep the default 200 reference draws. The CellPhoneDB statistic comes from the LIANA+ output.

If a job stops, resume only with the identical input, configuration and folder. Cached rows are keyed by donor. Reusing a folder across modes can mix analyses. On resume, donors.csv can contain only newly processed donors. Check donor_cells.csv and unique patient counts in routes.csv.gz. A fresh empty output directory produces complete metadata. If the eligibility checks differ, resolve the data version or annotation mismatch before using the fixed denominators.
