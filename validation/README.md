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

## Component analysis

`component_analysis.py` regenerates the component analysis of the manuscript (Table 7 and
Supplementary Table 3) from the same route table: 200 random five-way partitions of the
patients, seeds 0 to 199, with the spread of each statistic's ranking across the five groups.

```bash
python component_analysis.py --routes all_stromal_to_T_routes_10pct.csv.gz --out out/
```

It needs SciPy in addition to the package (`python -m pip install scipy`) and takes under a
minute. Every setting is fixed in the script and described in its header: the group
assignment, the two eligibility floors, the reference count, the seed of the random
reference draws and the tie rules. On the 343-patient table it prints, for the 10 percent
floor:

| statistic | all 217 routes | 151 orderable routes |
|---|---:|---:|
| recurrence count | 0.0967 | 0.0902 |
| raw specificity score | 0.0811 | 0.1274 |
| placement within the patient | 0.0955 | 0.1127 |
| matched placement, continuous | 0.1106 | 0.1377 |
| random-reference placement, continuous | 0.1159 | 0.1350 |
| support rate, matched references | 0.1404 | 0.1582 |
| support rate, random references | 0.1310 | 0.1758 |

The matched placement has the smaller spread of the two reference statistics in 91 percent
of partitions at the 10 percent floor and in 96 percent at the 25 percent floor. Top-ten
overlap between groups is 78.8 percent for the raw score and 82.7 percent for placement
(90.5 and 95.6 percent at the 25 percent floor).

