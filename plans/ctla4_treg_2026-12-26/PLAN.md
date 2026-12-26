# Pre-specified plan: does the CTLA-4 axis rank near the top of myeloid-to-regulatory-T routes in independent cohorts?

Written before any ranking is computed in these cohorts. No myeloid-to-Treg LIANA+ output exists for
any of them at the time of writing.

## Why this test exists

On 2026-12-25 a worked example in 218 patients of the German LuCaS+ atlas put CD86-CTLA4 third and
CD80-CTLA4 sixth of 608 myeloid-to-Treg routes, while ranking the same routes by how many patients
detect them put APP-CD74 first and CD86-CTLA4 only 42nd. That observation was made AFTER looking at
the ranking, so it is post hoc, and the German atlas is spent for this question. This plan tests the
same claim in cohorts where the myeloid-to-Treg direction has never been examined.

## Data

External multi-cohort panel of the discovery analysis, cohorts that carry an explicit regulatory
T-cell label. The discovery analysis treated T cells as a single "T" compartment, so the
myeloid-to-Treg direction is unopened in all of them.

| cohort | source | status |
|---|---|---|
| He_CRA001963 | counts.h5ad from the benchmark folder | staged |
| Lambrechts_EMTAB6149 | same | staged |
| Laughney_GSE123902 | same | staged |
| Wu_GSE148071 | same | staged |
| Histologic_LUAD_CXG | CELLxGENE 229e74ee-9b3e-4ab2-bddb-9eccbac85b48 | included only if the download finishes before the run; labels mapped with the project's own label_mapping.csv |

Kim_GSE131907 is EXCLUDED because it is the cohort used for discovery. Guo, Maroni, Yang
and Zilionis are excluded because they carry no regulatory T-cell label.

## Eligibility, fixed before the run

A donor is eligible when it has at least 10 myeloid cells and at least 10 regulatory T cells.
Counted before this plan was written: 16 donors qualify across the four staged cohorts
(He 5, Lambrechts 3, Laughney 4, Wu 4), median 610 to 1,836 myeloid and 20 to 457 Tregs per cohort.
Cell counts are not an outcome. No ranking has been computed.

## Method, identical to the German run

LIANA+ 2.1.2, `rank_aggregate`, consensus resource (4,620 pairs), `expr_prop` 0.10, `min_cells` 10,
100 cell-label permutations, seed 1337, RRA aggregation, counts scaled to 10,000 per cell then log1p.
Each donor is scored on its own and donors are never pooled. Compartments: Myeloid = Macrophage,
Macrophage alveolar, Monocyte, DC mature, cDC1, cDC2, pDC, Neutrophils; Treg = T cell regulatory;
remaining labels map to Stromal, T, NK, B_plasma, Mast, Endothelial, Epithelial as in the project's
label_mapping.csv; "other" is dropped. The myeloid-to-Treg direction is extracted after all eligible
sender-receiver groups have been scored.

Placement of a route in a donor = (rank - 1) / (n - 1) of `specificity_rank` among that donor's
expression-eligible myeloid-to-Treg routes, ties averaged. Lower is more distinctive.

## PRIMARY ENDPOINT, declared now

**CD86_CTLA4 lands in the top 5% of its donor's myeloid-to-Treg routes** (placement <= 0.05).

Null: a pre-specified arbitrary route lands in the top 5% with probability 0.05 in each donor, so the
count follows Binomial(n, 0.05) over the donors in which the route is detected.

**Decision rule, fixed:**
- REPEATS if the one-sided binomial p-value against that null is below 0.05 AND the route is detected
  in at least half of the eligible donors.
- INCONCLUSIVE if the route is detected in fewer than half of the eligible donors, whatever the
  placements are. Poor detection is not evidence against the claim and will not be reported as such.
- DOES NOT REPEAT in every other case.

## Secondary endpoints, also declared now

1. CD80_CTLA4, same rule, reported separately and never pooled with CD86_CTLA4.
2. The position of CD86_CTLA4 by median placement among all myeloid-to-Treg routes detected in at
   least a tenth of eligible donors, against its position when the same routes are ranked by how many
   donors detect them. The German contrast was 3rd of 608 against 42nd of 608.
3. APP_CD74's position on both orderings, as the comparator from the discovery analysis.
4. SPP1_CD44's placement. In the German data it was 140th of 608, against my prediction that it would
   lead. Reported whatever it shows.

## Fixed in advance, to prevent later drift

- No other route will be promoted to a finding. Anything else interesting is labelled exploratory and
  reported as such, in the same message.
- Cohorts will not be dropped after seeing results. Per-cohort numbers are reported for all of them.
- The 5% cutoff and the detection rule will not be changed after the run. If CD86_CTLA4 lands just
  outside 5%, that is a failure of this endpoint and will be reported as one.
- Curation will be checked before anything is claimed: a route listed in very few of LIANA's 16
  resources will not be reported as a finding, as SPP1_CCR8 was not on 2026-12-25.
- This is a local analysis record, not a public preregistration.

## What a positive result would and would not mean

It would mean a ranking method with no access to drug or outcome information places the one approved
T-cell-suppression axis in lung cancer besides PD-1 near the top of the myeloid-to-Treg direction, in
cohorts it has never seen, while recurrence ranking does not. It would NOT mean the method predicts
drug success, and it would not identify a new target. Sixteen donors is a small cohort and will be
stated as such.
