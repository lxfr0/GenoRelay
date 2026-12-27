# Pre-specified plan: does the CTLA-4 result repeat in two lung studies outside the original cohorts?

Written and hashed before any score was computed in these patients. The digest and time are recorded
beside this file.

## Why this test exists

The pre-specified myeloid-to-Treg endpoint was met in 34 donors: CD86_CTLA4 was in the most distinctive
5% of its donor's routes in 31. The count was re-verified after the dendritic-cell label correction
of 2026-12-27 and did not change. Those donors come from studies
that also supplied the original 49-donor panel. This plan repeats the same endpoint, under the same rule, in patients from two
studies that contributed nothing to any earlier ranking.

The size and shape of this cohort suit the replication of one specific observation. They do not suit a
comparison of scoring layers, which is the subject of the breast plan. A rehearsal on the lung data
(below) shows that comparison cannot be resolved with 41 patients in two studies.

## What has been seen, and what has not

These patients have been analysed in this project for other questions: regulatory T-cell share and
macrophage, monocyte and myeloid gene programmes (2026-12-25), a myeloid low-oxygen programme against
regulatory T-cell share (2026-12-25), and an earlier AGRN analysis. None of those computed a
ligand-receptor score or a route ranking, and no file in the project holds one for these patients.
For this plan only donor identifiers, sample and preparation labels and cell-type labels were read.
The list was compiled from the project's analysis folders on 2026-12-27.

## Data

Extended lung cancer atlas, CELLxGENE collection `edb893ee-4066-4128-9aec-5eb2b03f8287`, version
`5b319723-5f04-40b9-b044-1683e8a913e5`: singlets from primary tumours of patients with lung
adenocarcinoma in the studies Leader_Merad_2021 and UKIM-V, as extracted on 2026-12-25 (160,101 cells,
17,764 genes, integer counts). Samples of one patient are pooled. The annotation is the atlas's own
and is shared with the original cohorts.

Compartments are the saved `group` column, with the label "T cell regulatory" split out as Treg.
Myeloid therefore holds macrophages, alveolar macrophages, classical and non-classical monocytes,
neutrophils, cDC1, cDC2, mature and plasmacytoid dendritic cells and dividing myeloid cells; mast
cells are their own compartment. This is the rule written in the original plan.

## Eligibility, fixed before any score

A donor is eligible with at least 10 myeloid cells and at least 10 regulatory T cells. Counted from
labels alone: Leader 29 of 30, UKIM-V 12 of 12, 41 donors in all. No study or donor is dropped later.

## Method, identical to the original run

LIANA+ 2.1.2 `rank_aggregate`, consensus resource, `expr_prop` 0.10, `min_cells` 10, 100 cell-label
permutations, seed 1337, RRA aggregation, counts scaled to 10,000 per cell then log1p. Each donor is
scored alone. Every compartment with at least 10 cells is scored and the myeloid-to-Treg direction is
extracted afterwards. Placement of a route in a donor is (rank - 1) / (n - 1) of `specificity_rank`
among that donor's myeloid-to-Treg routes, ties averaged. Matched references and support are computed
with GenoRelay 0.3.1 unchanged, with the original six-route panel excluded as references: CD86_CTLA4,
CD80_CTLA4, APP_CD74, SPP1_CD44, CD274_PDCD1, NECTIN2_TIGIT.

## PRIMARY ENDPOINT, declared now

**CD86_CTLA4 lands in the top 5% of its donor's myeloid-to-Treg routes** (placement <= 0.05).
Null: an arbitrary route does so with probability 0.05 in each donor, so the count follows
Binomial(n, 0.05) over the donors detecting the route.

**Decision rule, word for word that of the original plan:**
- REPEATS if the one-sided binomial P is below 0.05 and the route is detected in at least half of the
  eligible donors.
- INCONCLUSIVE if the route is detected in fewer than half of the eligible donors.
- DOES NOT REPEAT in every other case.

The pooled result over the 41 donors is the endpoint. Donors not detecting the route are left out of n
and counted. Placement uses averaged ranks for ties and the 5% rule is applied to that value.

This rule is the historical benchmark and it is not demanding: if all 41 donors detect the route, six
in the top 5% meet it (P = 0.016) and five do not (P = 0.053). REPEATS therefore says only that the
benchmark was met. How closely the result resembles the original is the first secondary endpoint.

## Secondary endpoints, also declared now

1. **Size of the effect.** Eligible donors, detecting donors, and the count and proportion in the top
   5% with an exact 95% interval, for each study and pooled. The result is described as comparable to
   the original only if the lower limit of the pooled interval is above 0.5 (28 or more of 41 when all
   detect); otherwise as meeting the rule at a lower rate. Success in each study alone is reported
   and is not required.
2. CD80_CTLA4, same rule as the primary, reported separately.
3. Among donors detecting both, CD86_CTLA4 is more distinctive than APP_CD74: one-sided exact sign
   test, equal placements dropped and counted, NOT EVALUABLE with fewer than ten usable pairs. The raw
   score gives the same ordering within a donor, so this replicates the observation and is not
   evidence for the placement step.
4. Matched support with intervals, unknowns and close references for the six panel routes, beside
   the pooled support rate over all eligible routes in the same donors. Descriptive: no
   route-specific null is assumed.
5. The positions of CD86_CTLA4 and APP_CD74 by median placement and by detection count, among routes
   detected in at least 10% of donors; and, among routes detected in at least 90% of donors, the span
   between the most and least distinctive position.
6. The scoring layers (raw score, placement, matched placement, random references), compared by the
   difference in a route's position between the two studies exactly as defined in the breast plan.
   Reported as estimates with bootstrap intervals. No decision rule.
7. Sensitivity: the primary endpoint with cells from sorted or CD2-enriched preparations removed
   (the `dataset` column of the saved extraction, labels ending `_sort` or `_CD2`), eligibility
   recomputed.
8. The CellPhoneDB permutation p-value returned by the same LIANA+ run, summarised as in secondary 9
   of the breast plan. Descriptive, no decision rule.

## Fixed in advance

- The 5% cutoff, the detection rule and the panel are not changed after the run. A result just outside
  a rule is reported as outside it.
- The primary result is reported whatever it is. Deviations are listed. Anything not named above is
  labelled exploratory wherever it appears.
- The analysis code is run on data already analysed before this plan is locked, and is archived and
  hashed together with it.

## Rehearsal, on the earlier lung data only

The German lung atlas (stromal-to-T direction) was cut to 41 patients in random groups of 29 and 12,
300 times, with the bootstrap of the breast plan on 80 draws. Placement was more consistent than the
raw score on orderable routes in 86% of draws, but the interval excluded zero in only 8%. Matched
against random references came out in the expected direction in about half. That is why the layer
comparison is secondary here and carries no decision rule.

## What a result would and would not mean

REPEATS would mean the historical benchmark was met in 41 patients from two studies outside the
original cohorts; the first secondary endpoint says whether the effect is of the original size. It would not show that the tool predicts drug success, and it would not show that
any scoring layer improves on the engine's own score.
