# Calibration of GenoRelay under shuffled compartment labels

Written before the shuffled run exists. Post hoc relative to the manuscript's
pre-specified endpoints: this is a property-of-the-method check added after
results were seen, and will be labelled post hoc wherever it appears.

## Question
If the biological assignment of cells to the myeloid and regulatory T-cell
compartments carries no information, does GenoRelay still return distinctive
routes? A measure that reports distinctiveness must lose it when the labels
that define the two compartments are destroyed.

## Design
Identical to run_ext.py (sha256 fd15b0e8..., 2026-12-26T07:18:56Z) in every
respect except one: within each eligible donor, the `comp` label is randomly
permuted across the cells of that donor before scoring, with numpy seed 2026.
Permuting preserves each compartment's size exactly, so the number of cells per
group, the detection rule, min_cells, expr_prop, the resource, the permutation
count and the LIANA seed are unchanged. Only which cell carries which label
changes.

Cohorts, donors and eligibility are those already fixed by the original run:
34 donors across He_CRA001963, Lambrechts_EMTAB6149, Laughney_GSE123902,
Wu_GSE148071 and Histologic_LUAD_CXG.

## Endpoints, fixed before the run
1. PRIMARY. The number of donors in which CD86_CTLA4 places in the most
   distinctive 5% of that donor's myeloid-to-Treg routes, among donors still
   detecting it. In the real labels this was 31 of 34.
2. SECONDARY. The matched-reference support rate pooled over every route
   detected in at least a tenth of donors, where support means matched
   placement <= 0.20.
3. SECONDARY. The median within-patient placement of CD86_CTLA4.

## Decision rule, fixed before the run
CALIBRATED if, under shuffled labels:
  (a) the count in endpoint 1 is not significant against Binomial(n, 0.05) at
      one-sided P = 0.05, where n is the number of donors still detecting the
      route, AND
  (b) the pooled support rate of endpoint 2 lies between 0.15 and 0.25, the
      chance level being 0.20 by construction.
NOT CALIBRATED if either fails. Any other outcome is reported as it falls.
A route may fail to be detected at all under shuffling; donors not detecting
it are excluded from endpoint 1 and the count of them is reported.

## What this cannot show
It does not show the measure is useful. It shows only that the measure is not
returning distinctiveness from structure that survives destroying the labels.
