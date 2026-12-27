# Reproducing the German lung cohort result

*How to re-run the check that this package still reproduces the 343-patient result
reported in the manuscript.*
*Author: Alexander Rahman. Licence: MIT.*

`reproduce_german_cohort.py` checks that this package returns the same numbers as the
one-off analysis scripts it replaces, on 343 patients of the LuCaS+ lung atlas
(Zenodo record 22755373).

Run it against a per-patient route table for stromal-to-T-cell routes:

```bash
python reproduce_german_cohort.py --routes all_stromal_to_T_routes_10pct.csv.gz \
    --patients out_patients.csv
```

## What it should print

| check | expected |
|---|---|
| route key matches the original `pair` column | all 43,444 rows |
| placement recomputed from the score | identical in all 27,464 adenocarcinoma rows |
| CXCL12_CXCR4 more distinctive than APP_CD74 | 213 of 213 patients carrying both |
| exact sign-test p | 1.52e-64 |
| median placements | 0.055 and 0.864 |
| matched support, CXCL12_CXCR4 | 186 of 215 |
| matched support, CXCL14_CXCR4 | 22 of 215 |
| matched support, APP_CD74 | 0 of 215 |
| median close references | 10, 9 and 9 |
| specificity position among routes in at least a tenth of patients | 8th and 211th of 222 |

All of these were reproduced on 2026-12-26 with genorelay 0.3.0; the method is unchanged since.

The route table itself is not in this repository: it is derived from controlled-access
patient data. Build an equivalent table from the atlas with `genorelay.score`, or from any
LIANA+ rank-aggregation output, using the columns listed in the main README.
