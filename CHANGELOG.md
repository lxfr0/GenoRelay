# Changelog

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
