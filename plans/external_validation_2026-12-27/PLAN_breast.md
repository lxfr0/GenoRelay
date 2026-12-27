# Pre-specified plan: does the placement step improve between-study consistency in breast cancer?

Written and hashed before any score was computed in these patients. The digest and time are recorded
beside this file.

## Why this test exists

In 343 lung patients, re-expressing the engine's specificity score as a position within each patient
(the placement step) made a route's position more consistent between groups of patients, on the routes
the raw score can order. That comparison was made after the lung results were known. This plan tests
the same claim in a second tissue, in patients the method has never been run on, with the endpoint,
the route set, the handling of ties and the decision rule fixed first.

## What has been seen, and what has not

Seen on 2026-12-27, to count eligibility: donor identifiers, source-study labels, cell-type labels,
disease and assay labels, and the storage layout of the count matrix (to confirm that integer counts
are present). Not seen: the expression of any gene, any ligand-receptor score, or any route ranking in
any of these patients. No breast data set has been analysed in this project before; the earlier
cross-cancer work covered lung, colorectal, pancreatic and melanoma tumours.
This statement rests on a search of the project's analysis folders on 2026-12-27.
Every design choice below was rehearsed on lung data only (see Rehearsal).

## Data

Integrated breast cancer atlas (doi:10.1093/nargab/lqaf217), CELLxGENE collection
`9432ae97-4803-4b9f-8f64-2b41e42ad3cb`, dataset `de5416ef-bbfa-41f3-99d4-01a3554173f5`, version
`0fbf6fa3-8463-46ab-bda8-9703848b58db`. File of 5,168,188,774 bytes, SHA-256
`2e187a5bcbff98f892321bdc13fd894923ccfe5108622f2998427aabeaf6b952`. 621,200 cells, 138 donors, eight
source studies; no donor identifier occurs in two studies. Integer counts are read from `raw/X` and
gene symbols from `feature_name`; duplicate symbols are summed.

## Compartments, frozen

| compartment | atlas `cell_type` |
|---|---|
| Myeloid | macrophage; cycling macrophage; conventional dendritic cell; myeloid dendritic cell; plasmacytoid dendritic cell |
| Treg | `author_cell_type` equal to CD4_Treg |
| T | CD4-positive helper T cell; T follicular helper cell; effector memory CD4-positive, alpha-beta T cell; effector memory CD8-positive, alpha-beta T cell; exhausted T cell; naive T cell; cycling T cell; CD8-positive, alpha-beta regulatory T cell |
| NK | natural killer cell |
| B_plasma | memory B cell; IgG plasma cell |
| Mast | mast cell |
| Endothelial | endothelial cell; capillary endothelial cell; endothelial cell of artery; endothelial cell of vascular tree; vein endothelial cell |
| Epithelial | malignant cell |
| Stromal | fibroblast; myofibroblast cell; pericyte; vascular associated smooth muscle cell; cycling stromal cell |

Plasmacytoid dendritic cells are myeloid, the rule written in the lung plan. The atlas label
"CD8-positive, alpha-beta regulatory T cell" (author label CD8_Isg) is not a regulatory T cell here.

## Eligibility, fixed before any score

A donor is eligible with at least 10 myeloid cells and at least 10 regulatory T cells. A study enters
the primary analysis with at least 10 eligible donors. Counted from labels alone:

| study | donors | eligible | in primary analysis |
|---|---:|---:|---|
| Bassez 2021 | 31 | 24 | yes |
| Pal 2021 | 33 | 23 | yes |
| Wu 2021 | 26 | 24 | yes |
| Qian 2020 | 14 | 12 | yes |
| Tietscher 2023 | 12 | 11 | yes |
| Wang 2024 | 14 | 10 | yes |
| Liu 2023 | 4 | 4 | sensitivity only |
| Gao 2021 | 4 | 0 | no |

Six studies, 104 donors. The study-size rule was set after seeing cell counts and before any score.
Cell counts are not an outcome. No further cell or donor filter is applied.

## Method, identical to the lung analyses

LIANA+ 2.1.2 `rank_aggregate`, consensus resource, `expr_prop` 0.10, `min_cells` 10, 100 cell-label
permutations, seed 1337, RRA aggregation, counts scaled to 10,000 per cell then log1p. Each donor is
scored alone and donors are never pooled. Every compartment with at least 10 cells is scored and the
myeloid-to-Treg direction is extracted afterwards. A route is identified by its full ligand complex
and receptor complex. Placement, matched references and support are computed with GenoRelay 0.3.1
unchanged: 20 nearest references sharing no gene, matched on the two detection fractions (scale 0.20)
and the two mean expressions (scale 0.75), at least five references, ties at half credit, panel
members excluded as references. Panel, as in the lung analysis: CD86_CTLA4, CD80_CTLA4, APP_CD74,
SPP1_CD44, CD274_PDCD1, NECTIN2_TIGIT.

## Definitions

- **Eligible route**: detected in at least 10% of the donors analysed, pooled over studies.
- **Study summary** of a score for a route: its median over that study's donors that detect the route.
- **Position** in a study: rank of the study summary among the routes analysed, ties averaged, as
  (rank - 1) / (n - 1).
- **Routes analysed**: eligible routes detected by at least one donor in every study. For the primary
  endpoint only the raw score and placement decide this; a missing reference score never removes a
  route from the primary comparison.
- **Orderable routes**: routes analysed whose pooled median raw specificity score, over all donors
  detecting the route, is below 1.0. Both scores are re-ranked within this set in each study. The
  restriction reduces the influence of the large group of ties at the upper limit of the engine's
  score. It was chosen after exploratory analyses of lung data and before any breast score was seen.
  A route at the limit is not held still by the tie: its position still moves between studies as the
  size of the tied group changes. The same comparison over all routes analysed is reported beside the
  restricted one with equal prominence, including if the two disagree.
- **Between-study range** of a route: the largest minus the smallest of its positions across studies.

## PRIMARY ENDPOINT, declared now

**D = mean between-study range under placement minus mean between-study range under the raw
specificity score, over the orderable routes, across the six studies.** Negative favours placement.

Uncertainty: 2,000 bootstrap replicates, seed 20261227. In each replicate donors are resampled with
replacement within each study, the same draw serving both scores; eligibility, the orderable set,
study summaries and positions are recomputed. A replicate with fewer than 30 orderable routes is
invalid; invalid replicates are counted and left out, and if they exceed 5% the interval is reported
as not interpretable. The interval is the 2.5th to 97.5th percentile. It expresses uncertainty from
the donors sampled within these six studies, not from the choice of studies.

The claim a SUPPORTED result licenses is limited to the orderable routes. Whether placement improves
on the raw score over every route is answered by the full-list comparison (secondary 6), which is
reported with the same prominence.

**Decision rule, fixed:**
- SUPPORTED if the whole interval is below zero.
- CONTRADICTED if the whole interval is above zero.
- INCONCLUSIVE otherwise. The estimate, its direction and the interval are reported.
- NOT EVALUABLE if fewer than 30 routes are orderable.

## Secondary endpoints, also declared now

1. **Positive control in a second tissue.** CD86_CTLA4 lands in the top 5% of its donor's
   myeloid-to-Treg routes (placement <= 0.05), judged exactly as in the lung plan: REPEATS if the
   one-sided binomial P against Binomial(n, 0.05) is below 0.05 and the route is detected in at least
   half of the eligible donors; INCONCLUSIVE if detected in fewer than half; DOES NOT REPEAT otherwise.
   The raw score gives the same ordering within a donor, so this tests transfer of the observation,
   not the placement step.
2. **Recurrence against distinctiveness.** Among the highly recurrent routes, those detected in at
   least 90% of donors, the span between the most and least distinctive position on the full list.
   REPEATS if the span is at least 0.5; NOT EVALUABLE with fewer than five such routes. The routes
   detected in every donor, which are exactly tied on recurrence, are listed with their positions.
   The Spearman correlation between detection count and median placement is reported without a rule.
3. **Matched references.** Support counts with intervals, unknowns and close references for the six
   panel routes, beside the pooled support rate over all eligible routes in the same donors as the
   reference level. Descriptive: no route-specific null is assumed.
4. **Expression matching against random references.** Mean between-study range of the continuous
   matched placement minus that of the same score built on random references, over routes analysed
   that have both scores in every study. For this comparison every route is scored the same way: 20
   references sharing no gene with it, panel members not excluded, at least five required, otherwise
   missing. Random references are drawn without replacement from the same gene-disjoint candidates,
   as many as the matched set holds. The statistic is computed for each of 200 independent draws
   (seeds 20261227 to 20261426) and averaged; scores are never averaged within a donor. In the donor
   bootstrap, replicate i uses draw i modulo 200, so the interval carries both the sampling of donors
   and the sampling of references. Reported as an estimate with its interval. No decision rule: the rehearsal shows this difference cannot be
   resolved at this size.
5. **Shortlists.** Overlap of the top 5, 10 and 20 between studies, as the exact expected value under
   independent uniform tie-breaking (a tied route enters with probability open places divided by
   number tied), averaged over the 15 study pairs, for placement and for the raw score, with the
   number tied at each boundary. No decision rule.
6. **Full list and 25% floor.** D recomputed over all routes analysed, with the same bootstrap and
   reported with the same prominence as the primary; and D with a 25% eligibility floor. In the
   rehearsal the raw score was the more consistent of the two on the full list.
7. **Coverage.** Share of route-donor pairs with fewer than five close references, and median close
   references for the panel.
8. **Shuffled-label diagnostic.** One rerun with compartment labels permuted within each donor (numpy
   seed 2026), all else unchanged. Reported: the CD86_CTLA4 top-5% count with its binomial P against
   Binomial(n, 0.05), the pooled support rate, and routes per donor. One shuffle is a diagnostic; a
   clean result does not establish calibration.
9. **CellChat summaries**, scored on the same donors with the LIANA+ implementation and the settings
   of the lung comparison: D against each of its two cohort summaries on the same routes. The same
   comparison is made for the CellPhoneDB permutation p-value returned by the same LIANA+ run (column
   `cellphone_pvals`; study summary: the share of a study's detecting donors with p at most 0.05),
   together with the median share of a donor's routes with p at most 0.05, the number of detecting
   donors in which each panel route is significant, and the number of eligible routes significant in
   every detecting donor. No decision rule.
10. **Sensitivities.** D with each study left out in turn; seven studies including Liu 2023;
    plasmacytoid dendritic cells removed from the myeloid compartment.

## Fixed in advance

- No study or donor is dropped after scoring. Per-study numbers are reported for all six.
- No threshold, route set, seed or rule above is changed after the run. A result just outside a rule
  is reported as outside it.
- The primary result is reported whatever its direction. Deviations are listed. Anything not named
  above is labelled exploratory wherever it appears.
- A route listed in very few of the engine's resources is not reported as a finding.
- The analysis code is run on data already analysed before this plan is locked, and is archived and
  hashed together with it.

## Rehearsal, on lung data only

The German lung atlas (stromal-to-T direction, 343 patients) was cut to 104 patients in six random
groups of 24, 24, 23, 12, 11 and 10, 300 times, with the definitions above and the bootstrap above
(300 replicates) on 80 of those draws.

| comparison | placement better | interval wholly below zero | wholly above | straddles zero |
|---|---:|---:|---:|---:|
| orderable routes (the primary) | 100% of draws | 90% | 0% | 10% |
| all routes analysed | 14% of draws | 0% | 1% | 99% |

Random groups of one cohort differ less than separate studies do. With the cohort's four real groups
instead (two hospitals by two histologies), 24 patients from each, placement was better on orderable
routes in 98% of draws and the interval was wholly below zero in 62%; four random groups of 24 gave
98% and 68%. Matched against random references came out in the expected direction in 54% of draws
with every interval straddling zero.

These are frequencies in one lung cohort and one direction. They are not the probability of any
outcome in six breast studies, which differ in biology, laboratory and chemistry.

## What a result would and would not mean

SUPPORTED would mean the placement step makes rankings more reproducible between independent studies
in a second tissue, under an analysis fixed in advance. It would not mean the tool finds better drug
targets, and it says nothing about the expression matching, which this cohort cannot test.
INCONCLUSIVE or CONTRADICTED will be reported with the same prominence.
