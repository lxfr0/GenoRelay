# Supplementary Data Sheet 6: cross-cancer route scores

`Data_Sheet_6_cross_cancer_scores.csv.gz` holds one row per patient and route for nine analysis
panels in six cancers, 74,248 rows, with the two scores that Section 3.13 compares.

| column | meaning |
|---|---|
| `panel` | analysis panel (see below) |
| `patient` | de-identified patient index within the panel; regions for the pancreatic panel |
| `study` | contributing study within the panel |
| `route` | ligand complex and receptor complex, joined by an underscore |
| `specificity_rank` | LIANA+ 2.1.2 aggregate specificity score, lower is more specific |
| `cellchat_probability` | LIANA+ implementation of the CellChat communication probability, higher is stronger |

Panels: `Lung` (34 patients, 5 studies), `Breast` (104, 6), `Colorectal` (61, 1), `Colorectal (wider mapping)` (61, 1;
a cell-label sensitivity analysis), `Head and neck` (40, 5), `Ovarian discovery` (30, 1),
`Ovarian validation` (16, 4), `Ovarian extension` (10, 1), `Pancreas by region` (58 regions from 17
patients). The breast rows are the 104 patients of the six studies that carry at least ten
eligible patients each, the panel of Section 3.12.

## Reproducing Section 3.13 and Table 9

    python3 regenerate_section_3_13.py

No arguments, no third-party packages, about one minute. It recomputes within-patient placement from
`specificity_rank` and from `cellchat_probability` independently, then prints every number in
Section 3.13 and Table 9. `REGENERATION_OUTPUT.txt` is its output as of the submitted version.

Conventions, identical to Sections 2.5 and 3.8: a route enters a cohort summary when it is detected
in at least 10 per cent of the panel's patients; placement is the average rank of a route among that
patient's own routes, expressed as (rank - 1) / (number of routes - 1); "top 5 per cent" means a
placement at or below 0.05; cohort summaries use the median placement, the median aggregate score
and the mean communication probability; between-study quantiles are the average rank divided by the
number of routes ranked in that study; equal cohort values take the first occupied position.

The script reproduces the lung values already printed in Table 6 and Section 3.8, 0.307 for placement,
0.299 for the aggregate and 0.378 for the communication probability, from this sheet alone.


---

# Supplementary Data Sheet 7: the six harmonised panels of Table 9

`Data_Sheet_7_six_cancer_scores.csv.gz` holds one row per patient and route for the six panels that
Table 9 compares, 57,014 rows from 28 studies in six cancers, with the same six columns as Data Sheet
6. Here `patient` carries the depositing study's own public sample identifier rather than an index.

Panels: `Lung` (34 patients, 5 studies), `Breast` (104, 6), `Head and neck` (40, 5), `Ovarian` (16,
4), `Colorectal` (105, 4) and `Pancreatic` (52, 4). The colorectal and pancreatic panels are patient
sets 11 and 12 of the paper, which draw on four studies each so that both rows rest on more than one
study; the single-study colorectal and pancreatic analyses are in Data Sheet 6, under the panel names
`Colorectal` and `Pancreas by region`, and are reported separately in the paper under their own
mappings and their own units.

## Reproducing Table 9, the tie decomposition and the new Table 10 rows

    python3 regenerate_table_9.py

No arguments, no third-party packages, a few seconds. It prints all thirty-six values of Table 9, the
direction on the orderable subset for each panel, the tie decomposition behind Section 3.13, the two
four-study rows of Table 10 and the per-study patient counts of Supplementary Table 10.
`TABLE_9_OUTPUT.txt` is its output as of the submitted version. As a check on the convention it
reproduces the lung values already printed in Table 6, 0.307, 0.299 and 0.378.

Two conventions matter when reading the script. The between-study quantile is `rank / k` over the
panel-eligible routes that the study detects, as in Section 3.8, not `(rank - 1) / (k - 1)` and not
over the shared set. The two "most distinctive 5 per cent" counts are taken over each patient's whole
detected route list, which is what Section 2.5 defines, not over the panel-eligible subset.

The breast values here are a reanalysis on the common scale of Table 9 and differ from the
prespecified between-study endpoint of Table 8, 0.2127 for placement and 0.2247 for the aggregate
score, which ranks each study's list in a different order and is reported unchanged there.
