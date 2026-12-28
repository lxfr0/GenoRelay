# GenoRelay

*Author: Alexander Rahman. Licence: MIT. Archived at Zenodo, DOI 10.5281/zenodo.25655056.*

Rank cell-to-cell signals in single-cell data by two things at once, and keep them apart:

* **recurrence** — in how many patients a ligand–receptor route is detected at all;
* **distinctiveness** — how the route's specificity score compares, *inside the same
  patient*, against reference routes matched on how widely and how strongly their genes
  are expressed.

Ranking candidate signals by recurrence alone is common and can pick a route that is
detected everywhere precisely because its genes are everywhere. GenoRelay reports both
numbers side by side, with the coverage of the matched comparison and bounds for the
patients where it could not be made, and never blends them into one score.

## What is in this repository

Every file carries a header saying what it is for, what it takes and what it produces. The
two data files that cannot carry a comment, `examples/example_routes.csv` and the JSON
metadata, are described in `examples/README.md` and below.

| Path | What it is |
|---|---|
| `src/genorelay/io.py` | Reads and validates a route table. The single door into the package. |
| `src/genorelay/placement.py` | **The core measure.** Where a route sits among the other routes of the same patient. |
| `src/genorelay/reference.py` | **The control.** The 20 expression-matched reference routes a route is judged against. |
| `src/genorelay/rank.py` | Builds the decision table: recurrence, distinctiveness and matched support side by side. |
| `src/genorelay/compare.py` | Paired within-patient comparison of two routes, with a sign test over wins and losses (ties counted and left out) and a Wilson interval. |
| `src/genorelay/cli.py` | The `genorelay rank` and `genorelay compare` commands. |
| `src/genorelay/score.py` | Optional. Builds a route table from an AnnData with LIANA+. Not imported by the rest. |
| `tests/` | 58 tests, one file per module. `test_rank.py` holds the one that matters most: a patient where no fair comparison exists is *unknown*, never a failure. |
| `examples/` | A 30-patient synthetic cohort with a planted answer, the script that builds it, and the quickstart notebook. See `examples/README.md`. |
| `validation/` | Re-runs thirteen of the manuscript's headline numbers against the raw route table and fails if any has moved, and regenerates the component analysis (200 random partitions). |
| `plans/` | The analysis plans, each recorded before the results of the analysis it governs were examined, with their timestamps and the SHA-256 digests printed in the manuscript. The two external validation plans are hashed together with their analysis code. |
| `figures/` | The five scripts that draw the seven figures of the paper, with the tables they read. Rerunning them reproduces the published figures pixel for pixel. See `figures/README.md`. |
| `analysis/` | The scoring runs behind the paper, archived as they were run. They read the cohort files named in the paper's data availability statement. See `analysis/README.md`. |
| `discovery_panel/` | The archived per-donor tables of the 49-donor discovery panel, the cohort accessions, and a script that recomputes the values the paper quotes from them. See `discovery_panel/README.md`. |
| `Dockerfile` | Run it with nothing installed. The build runs the tests. |
| `.github/workflows/ci.yml` | Tests on Python 3.10 and 3.12, plus the Docker build, on every push. |
| `pyproject.toml`, `CITATION.cff`, `codemeta.json`, `.zenodo.json` | Packaging and citation metadata. `codemeta.json` and `.zenodo.json` are JSON and cannot hold comments; both name Alexander Rahman as author and are read by Zenodo and by reference managers. |

### If you are reviewing this

Read in this order: this file, then `examples/genorelay_quickstart.ipynb` for what the
method does on data with a known answer, then `src/genorelay/placement.py` and
`src/genorelay/reference.py`, which are the measure and its control. `plans/` holds the
pre-specified analysis plans and `validation/` the script that regenerates the published
numbers.

## Install

From PyPI:

```bash
# ranking from an existing route table
python -m pip install genorelay
# also build route tables with LIANA+
python -m pip install "genorelay[score]"
# also the quickstart notebook and its plot
python -m pip install "genorelay[notebook]"
```

To pin the exact revision a paper cites, install from its release tag instead:

```bash
python -m pip install https://github.com/lxfr0/GenoRelay/archive/refs/tags/v0.3.4.zip
```

Python 3.10 or newer. The ranking half needs only numpy and pandas.

### Nothing to install: run it in Docker

```bash
docker build -t genorelay .
docker run --rm genorelay compare --routes examples/example_routes.csv \
    --pair-a CXCL12_CXCR4 --pair-b APP_CD74
```

The image installs the package, runs the test suite while building, and ships the
example cohort, so a successful build is itself a check that the tool works on your
machine. To use your own data, mount the folder that holds it:

```bash
docker run --rm -v "$PWD":/data genorelay rank --routes /data/my_routes.csv \
    --panel CXCL12_CXCR4 --out /data/decisions.csv
```

To open the notebook from the image instead:

```bash
docker run --rm -p 8888:8888 --entrypoint jupyter genorelay \
    lab --ip 0.0.0.0 --allow-root --no-browser
```

### Five minutes, no command line

[`examples/genorelay_quickstart.ipynb`](examples/genorelay_quickstart.ipynb) runs the whole
method on the example cohort, one step per cell, and explains what each number means. It is
stored with its outputs, so you can read it on GitHub without running anything.

## Quickstart

The repository ships a small synthetic cohort with a known answer:

```bash
genorelay compare --routes examples/example_routes.csv \
    --pair-a CXCL12_CXCR4 --pair-b APP_CD74
```

```json
{
  "patients_with_both": 30,
  "patients_a_more_distinctive": 30,
  "sign_test_p": 1.8626451492309570e-09,
  "median_placement_a": 0.0,
  "median_placement_b": 0.8780487804878049
}
```

And the table to report:

```bash
genorelay rank --routes examples/example_routes.csv \
    --panel CXCL12_CXCR4,APP_CD74 --out out/
```

| route | patients_detected | recurrence_rank | median_placement | specificity_position | patients_supported |
|---|---|---|---|---|---|
| CXCL12_CXCR4 | 30 | 1 | 0.000 | 1 of 42 | 30 |
| APP_CD74 | 30 | 1 | 0.878 | 42 of 42 | 0 |

Both routes are detected in every patient. One of them is distinctive in every patient
and the other in none. That disagreement is the output, not a problem with it.

## From Python

```python
import genorelay as gr

routes = gr.load_routes("routes.csv.gz")
routes = gr.add_placement(routes)

table = gr.decision_table(routes, panel=["CXCL12_CXCR4", "APP_CD74"])
pair  = gr.compare_pairs(routes, "CXCL12_CXCR4", "APP_CD74")
```

## Input

One row per route per patient, with these columns:

| column | meaning |
|---|---|
| `patient` | patient or donor identifier |
| `ligand`, `receptor` | gene symbols; complex members joined by `_` |
| `ligand_props`, `receptor_props` | fraction of cells in which each is detected |
| `ligand_means`, `receptor_means` | mean expression of each |
| `specificity_rank` | the score to rank on; smaller means more distinctive |

LIANA+ column names (`ligand_complex`, `receptor_complex`, `pid`) are accepted and
renamed. A row's presence means the route passed the detection rule in that patient, so
the package counts rows as detections. Any other score column works via `--score`; pass
`--descending` when a larger value means more distinctive.

To build such a table from single-cell data, see `genorelay.score`, which wraps LIANA+
rank aggregation one patient at a time. Patients are never pooled, because pooling lets
the largest samples set the ranking for everyone.

## What the numbers mean

**Placement.** A route's `(rank - 1) / (n - 1)` among the routes that patient has, ties
averaged. 0 is the most distinctive route in that patient, 1 the least. A patient whose
scores are all equal gets `NaN`, not a middle value.

**Matched references.** For each route in each patient, up to 20 other routes from the
same patient, sharing neither gene with it, nearest on the four expression columns after
dividing differences by `--props-scale` (0.20) and `--means-scale` (0.75). Panel members
are excluded from each other's references by default, so two candidates cannot prop each
other up.

**Matched placement and support.** The share of a route's references that beat it, so 0
means it beats all of them. A patient supports the route when it is detected there and
its matched placement is at or below `--cutoff` (0.20). A patient where fewer than
`--min-references` references could be matched is **unknown**, never a failure;
`rate_low` treats every unknown as a failure and `rate_high` as a success, so the pair of
bounds shows what the unknowns could do. Report the count, the rate, the unknowns and the
bounds together.

## What this does not do

It does not show that a highly ranked route matters clinically. Nothing here was trained
on, or tested against, treatment outcomes. In this project's own work, four pre-specified
spatial tests of whether these rankings predict where cells sit went against the method,
and a benchmark of approved against failed drug targets was too small to settle anything.
Distinctiveness within a patient is what the method measures; usefulness is a separate
question that these outputs do not answer.

## Reproducibility

`plans/` holds the analysis plans that governed the published runs, each with the UTC timestamp
taken **before** the results of the analysis it governs were examined, and SHA-256 digests where offered. Check one with
`cd plans/external_validation_2026-12-27 && sha256sum -c PLAN.sha256`. `plans/README.md` lists every plan and its digest. Two plans returned an
inconclusive primary endpoint, the CD8 plan and the breast plan's comparison of placement with the raw
score; both are kept as written.

`validation/reproduce_german_cohort.py` recomputes, from raw route tables, all thirteen headline
numbers of the 343-patient replication, and exits non-zero if any of them has moved.

## Development

```bash
git clone https://github.com/lxfr0/GenoRelay
cd GenoRelay
pip install -e ".[test]"
pytest            # 58 tests
```

## Software details

| | |
|---|---|
| DOI | 10.5281/zenodo.25655056 (all versions); 10.5281/zenodo.25710843 (version 0.3.4) |
| Project link | https://github.com/lxfr0/GenoRelay |
| Package index | https://pypi.org/project/genorelay/ |
| Programming language | Python, 3.10 or newer |
| Operating system | Platform independent; tested on Linux, macOS and Windows |
| Dependencies | numpy >= 1.24, pandas >= 2.0; LIANA+, anndata, scipy and h5py only for the optional `score` extra |
| Licence | MIT |
| Restrictions for non-academic use | None. The MIT licence places no restriction on commercial or non-academic use. |
| Machine-readable metadata | `codemeta.json` (schema.org / CodeMeta 2.0), `CITATION.cff` |

## Citing

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25655056.svg)](https://doi.org/10.5281/zenodo.25655056)

Archived at Zenodo: <https://doi.org/10.5281/zenodo.25655056>. See `CITATION.cff` for the
machine-readable citation; a DOI is minted for each release.

## Licence

MIT. See `LICENSE`.
