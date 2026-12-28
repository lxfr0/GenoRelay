# Changelog

*What changed in each release, newest first. Versions follow the release tags and the
Zenodo archive.*
*Author: Alexander Rahman. Licence: MIT.*

## 0.3.4 - 2026-12-28

Adds `analyses/cross_cancer_2026-12-28/`: two per-patient score tables and the scripts that read
them, each with the LIANA+ aggregate specificity score and the CellChat communication probability for
every patient and route. `Data_Sheet_6_cross_cancer_scores.csv.gz` covers nine analysis panels in six
cancers, 74,248 rows, and `Data_Sheet_7_six_cancer_scores.csv.gz` the six harmonised panels of Table
9 on one common scale, 57,014 rows in six cancers from 28 studies. Between them the scripts reprint
every value of Section 3.13 and of Tables 9 and 10 of the paper, the tie decomposition over the
424,545 within-study route comparisons, and the orderable-route comparison, with the standard library
alone. The package itself is unchanged from 0.3.3.

This is the first release on PyPI: `pip install genorelay`. A workflow builds the wheel and the
source distribution and uploads them through PyPI Trusted Publishing when a release is published.

## 0.3.3 - 2026-12-28

Adds the figure scripts, the scoring scripts and the archived per-donor tables of the discovery
panel, so every figure of the paper can be redrawn here and every value it quotes has a table
behind it. No change to the method or to any number.

### Added

- `figures/`: the five scripts that draw the seven figures of the paper, with the tables they
  read. Rerunning them reproduces the published figures pixel for pixel.
- `analysis/`: the scoring runs behind the paper, archived as they were run, with the cohort files
  they need named in the paper's data availability statement.
- `discovery_panel/`: the archived per-donor results of the 49-donor discovery panel across
  8 lung adenocarcinoma cohorts, with the cohort accessions and
  `verify_discovery_panel.py`, which recomputes the values the manuscript quotes from the
  tables using the standard library alone. These are archived outputs; `genorelay` does not
  regenerate them.

- `plans/external_validation_2026-12-27/code/prepare_lung.py`: rebuilds the two-study lung input of the
  external validation from the public atlas file, with checks on the file version and on the
  expected numbers of cells, genes and counts.
- The run guide beside it now gives the pinned atlas files, the environment, every command and the
  expected results.

## 0.3.2 - 2026-12-27

External validation plans, two corrections to the package, and corrections to the
documentation. No change to the method or to any number in the manuscript.

### Fixed

- `compare_pairs` computed its sign test over all paired patients, so patients in which the
  two routes were tied counted against the first route, and a comparison tied in every
  patient returned a small p-value. The test now uses wins and losses only; ties are
  counted and reported (`patients_tied`, with the new `patients_b_more_distinctive` and
  `informative_pairs`), and a comparison with no informative pair returns no p-value.
  Comparisons without ties are unchanged.
- `score_patient` returned two `ligand` and two `receptor` columns when LIANA+ reported
  both the complex and the bare symbol, as LIANA+ 2.1.2 does. It now uses the same
  conversion as `load_routes`: the complex is the route's identity and the bare symbol is
  kept as `ligand_member` / `receptor_member`.

### Added

- `plans/external_validation_2026-12-27/`: the two external validation plans of the
  manuscript, `PLAN_lung.md` (41 patients from two lung studies outside the original
  cohorts) and `PLAN_breast.md` (104 breast cancer patients from six studies), with the
  analysis code in `code/`. Plans and code were hashed together at 2026-12-27T09:08:40Z,
  before any score existed in those patients; `sha256sum -c PLAN.sha256` verifies all five
  files.

- `validation/component_analysis.py`: regenerates the component analysis of the manuscript
  (200 random five-way partitions of the 343 patients) with every setting and seed fixed in
  the script.
- `plans/external_validation_2026-12-27/code/README.md`: how to re-run the two external
  validation analyses.
- Eight tests: tied and partly tied comparisons in both directions, the three forms of
  complex and bare symbol input, and the scoring wrapper against a stand-in and against a
  real LIANA+ run. 58 tests in all.

### Changed

- Install instructions in `README.md` and the quickstart notebook now install from the
  release archive on GitHub, since the package is not on PyPI.
- `genorelay.__version__` now matches the distribution version.
- `plans/german_replication_2026-12-25/`, `plans/ctla4_treg_2026-12-26/` and
  `plans/cd8_direction_2026-12-26/` are provided with their timestamps only, as `plans/README.md` explains; the CTLA-4 endpoint is repeated
  under the hashed external lung plan.
- `plans/README.md`: corrected the date of the replication plan's timestamp to that in its
  `PLAN.time`.

## 0.3.1 - 2026-12-26

Usability, plus two changes under `plans/`. No change to the method or to any result.

### Added

- A `Dockerfile`, so the tool can be run with nothing installed beyond Docker. The image
  installs the package and runs the 50 tests while building, so a successful build is a
  check that it works on that machine.
- `examples/genorelay_quickstart.ipynb`, a notebook that runs the whole method on the
  example cohort one step per cell and explains each number. Stored with its outputs, so it
  can be read on GitHub without running anything.
- A `notebook` extra (`pip install "genorelay[notebook]"`) for JupyterLab and matplotlib.
- Continuous integration: the test suite on Python 3.10 and 3.12, and a Docker image build,
  on every push.
- A header at the top of every file saying what it is for, what it takes and what it
  produces, and naming the author. The two data and metadata files that cannot carry a
  comment are described in `examples/README.md` and in the repository map.
- `examples/README.md`, and a "What is in this repository" map in `README.md` with a reading
  order for reviewers.
- `plans/calibration_shuffled_2026-12-26/`, the shuffled-label calibration plan behind
  Section 3.10 of the manuscript, hashed at 2026-12-26T10:46:46Z and labelled post hoc, so
  all four hashed plans the manuscript refers to are in the repository. `sha256sum -c`
  verifies it.

### Changed

- `plans/ctla4_treg_2026-12-26/PLAN.md`: a sentence naming the document's drafter was
  removed. Its digest and timestamp were left as taken rather than recomputed, so
  `sha256sum -c` reports a mismatch for that one file, and `plans/README.md` records which
  plan it is and why. The question, the eligibility rule, the endpoints and the decision
  rule are unchanged.

## 0.3.0 - 2026-12-26

First packaged release. The method had existed since 2026-12-17 as analysis scripts; this
turns it into an installable library with a command-line interface and tests.

### Added
- `genorelay.io`: route-table loading with validation and LIANA+ column handling.
- `genorelay.placement`: within-patient placement, with averaged ties and `NaN` for a
  patient that carries no ordering.
- `genorelay.reference`: matched reference routes, matched placement, and
  `close_references`, which counts how many of the chosen references are genuinely close
  rather than merely nearest.
- `genorelay.rank`: `recurrence_table`, `joint_support` and `decision_table`, which report
  recurrence and distinctiveness side by side and never combine them.
- `genorelay.compare`: paired within-patient comparison with an exact sign test and Wilson
  intervals.
- `genorelay.score`: optional LIANA+ wrapper, one patient at a time.
- `genorelay` command with `rank` and `compare`.
- 50 tests, a synthetic example cohort, and `validation/` reproducing the 343-patient
  German lung cohort result.

### Fixed, relative to the scripts this replaces
- **Complex columns now identify a route.** The scripts keyed some tables on the bare
  symbol columns, where two different receptor complexes can collide: in the German cohort
  MIF->CD44_CD74 and MIF->CD74_CXCR4 both read as MIF->CD74. The complex is now the
  identity and the bare symbol is kept as `receptor_member`.
- Wilson intervals are exactly 0 and 1 at zero and full counts, instead of a value about
  1e-18 away from them.

### Known limits
- Nothing here shows that a highly ranked route matters clinically; see the main README.
