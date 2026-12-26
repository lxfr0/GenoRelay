# Pre-specified plan: does the PD-1 axis rank near the top of myeloid-to-CD8-T-cell routes?

Written 2026-12-26 before any myeloid-to-CD8 ranking exists in these cohorts. No such output exists
for any of them at the time of writing. Companion to the myeloid-to-Treg plan hashed at
2026-12-26T07:18:56Z (fd15b0e8...), whose primary endpoint repeated.

## Why this test exists

The myeloid-to-Treg test put the CTLA-4 axis first of 257 routes in 34 donors. A reviewer will
immediately ask about the OTHER approved axis in lung cancer, PD-L1 to PD-1. In the Treg direction it
was detected in only 2 of 34 donors with median placement 0.557, which is unsurprising because PD-1 is
carried mainly by exhausted CD8 T cells, not by regulatory T cells. The axis should be tested in the
direction where its receptor actually lives. That direction has never been ranked in these cohorts.

## Data, identical to the companion run

He_CRA001963, Lambrechts_EMTAB6149, Laughney_GSE123902, Wu_GSE148071 (project benchmark folder) and
Histologic_LUAD_CXG (CELLxGENE 229e74ee-9b3e-4ab2-bddb-9eccbac85b48). Kim_GSE131907 excluded as the
cohort used for discovery.

CD8 compartment: "T cell CD8" in the four staged cohorts; "CD8-positive, alpha-beta T cell",
"CD8-positive, alpha-beta cytotoxic T cell" and "naive thymus-derived CD8-positive, alpha-beta T cell"
in the CELLxGENE cohort. Myeloid as before. A donor is eligible with at least 10 myeloid and 10 CD8
cells. Eligible donors are counted before the ranking and the count is not an outcome.

## Method

Unchanged from the companion run: LIANA+ 2.1.2 rank_aggregate, consensus resource, expr_prop 0.10,
min_cells 10, 100 permutations, seed 1337, RRA, counts to 10,000 per cell then log1p, each donor
scored alone. Placement = (rank - 1) / (n - 1) of specificity_rank among that donor's
myeloid-to-CD8 routes, ties averaged.

## PRIMARY ENDPOINT, declared now

**CD274_PDCD1 (PD-L1 to PD-1) lands in the top 5% of its donor's myeloid-to-CD8 routes.**

Null: Binomial(n, 0.05) over the donors in which the route is detected.

Decision rule, fixed:
- REPEATS if the one-sided binomial p-value is below 0.05 AND the route is detected in at least half
  of the eligible donors.
- INCONCLUSIVE if detected in fewer than half, whatever the placements. In the Treg direction it was
  detected in 2 of 34, so poor detection here is a real possibility and will be reported as
  inconclusive, never as a positive and never as a negative.
- DOES NOT REPEAT in every other case.

## Secondary endpoints, declared now

1. PDCD1LG2_PDCD1 (PD-L2 to PD-1), same rule, reported separately.
2. The position of CD274_PDCD1 by median placement among routes detected in at least a tenth of
   eligible donors, against its position by how many donors detect it.
3. Matched-reference support for CD274_PDCD1: donors where it is detected AND its matched placement
   is at most 0.20 against up to 20 expression-matched references from the same donor sharing neither
   gene, at least 5 references required or the donor is unknown.
4. LGALS9_HAVCR2 (TIM-3, failed phase 3 in lung) and NECTIN2_TIGIT (TIGIT, failed phase 3 in lung),
   same measures, reported as the FAILED-target comparison whatever they show.

## Fixed in advance

- If PD-L1 to PD-1 is detected too rarely to test, that is reported as a limitation of the data, and
  the paper will say the method could not be tested on the PD-1 axis. It will not be spun as support.
- If TIGIT or TIM-3 rank highly, that is reported as evidence AGAINST the idea that high placement
  tracks clinical success. This is the counterweight and it will appear in the paper.
- Curation is checked before any claim.
- No other route is promoted to a finding; anything else is labelled exploratory.
- This is a local analysis record, not a public preregistration.
