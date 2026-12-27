# Examples

*A worked example with a known right answer, so the package can be tried without patient
data.*
*Author: Alexander Rahman. Licence: MIT.*

| File | What it is |
|---|---|
| `example_routes.csv` | The cohort itself: 30 synthetic patients, 42 routes, 1,260 rows. Columns are `patient`, `ligand`, `receptor`, `ligand_props`, `receptor_props`, `ligand_means`, `receptor_means`, `specificity_rank`. Two routes are planted: `CXCL12_CXCR4` is distinctive in every patient, `APP_CD74` is detected everywhere and is not distinctive, so recurrence and distinctiveness disagree about it. A data file cannot carry a header comment, so it is described here. |
| `make_example.py` | Rebuilds that file. Random seed 20261226, so the output is reproducible byte for byte. |
| `genorelay_quickstart.ipynb` | The whole method on that cohort, one step per cell, with what each number means. Stored with its outputs, so it reads on GitHub without being run. |

## Run it

```bash
genorelay compare --routes examples/example_routes.csv \
    --pair-a CXCL12_CXCR4 --pair-b APP_CD74
```

Expected: 30 of 30 patients favour `CXCL12_CXCR4`, sign test p = 1.9e-09, median placements
0.00 against 0.88.
