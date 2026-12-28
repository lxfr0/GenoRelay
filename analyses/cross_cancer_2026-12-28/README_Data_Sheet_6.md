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
