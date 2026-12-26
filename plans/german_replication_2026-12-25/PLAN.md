# Plan: does GenoRelay's central result repeat in the German lung atlas?

Fixed before any signal result from the German atlas was looked at. One patient (LC289) was run only to time the code;
I read its cell counts and run time, not its signal rows.

## Claim under test (49 donors, 8 cohorts)
In stromal-to-T-cell signalling, APP-CD74 is the most widely detected pair but is not specific, while CXCL12-CXCR4 is specific.
Original numbers at the 10% detection rule: CXCL12-CXCR4 better than APP-CD74 on LIANA specificity in 42 of 42 donors;
median placement 0.064 against 0.823; detected in 42 of 49 against 49 of 49. CXCL14-CXCR4 median 0.133.
GenoRelay v2 joint support: 39, 26 and 0 of 49.

## Data
German atlas (LuCaS+, Zenodo 22755373), Berlin and Cologne, 365 patients with the authors' cell labels. Never used for this question.
Histology and hospital from the paper's Extended Data table.

## Method: the original pipeline, unchanged where possible
Same as analysis_v2/scripts/50_liana_consensus.py: LIANA+ 2.1.2 rank aggregation per patient, consensus resource, 10% detection rule,
at least 10 cells per group, 100 label permutations, seed 1337, counts scaled to 10,000 and log-transformed.
Placement = (rank - 1) / (n - 1) of the LIANA specificity rank among that patient's expression-eligible stromal-to-T routes. Lower is more specific.
Cell groups mapped to the original compartments:
Stromal = fibroblasts (all CAF types), pericytes, other stromal cells; T = all T-cell labels; NK; B_plasma; Myeloid; Mast;
Endothelial = all endothelial labels; Epithelial = tumour and normal epithelial cells. Cells labelled "Mixed" are left out.
Eligible patient: at least 10 stromal and 10 T cells.

Declared differences from the original: authors' labels instead of GenoRefine labels; a probe-based platform; squamous tumours exist in this
cohort (the discovery analysis was adenocarcinoma only); some patients had treatment before surgery.

## Primary test (adenocarcinoma patients, as in the discovery analysis)
Among patients where both pairs pass the detection rule: the share in which CXCL12-CXCR4 has the lower specificity placement than APP-CD74.
- REPEATS: share at least 0.80, lower 95% bound (Wilson) above 0.50, and median placement of APP-CD74 at least 0.50 and above that of CXCL12-CXCR4.
- DOES NOT REPEAT: share 0.50 or less, or two-sided sign test P of 0.05 or more.
- Anything else: PARTLY.

## Secondary (all reported; no further pass rules except where stated)
1. Detection: share of eligible adenocarcinoma patients in which each pair passes the 10% rule. "APP-CD74 is the more widely detected" repeats if its share is the higher.
2. CXCL14-CXCR4 against APP-CD74, same paired comparison (original 32 of 32).
3. GenoRelay v2 joint support with matched references, as in genorelay_v2 analysis_plan.md: up to 20 nearest non-panel stromal-to-T routes in the same
   patient, no shared gene, matched on the two detection proportions (scale 0.20) and two mean expressions (scale 0.75); supported if detected and
   matched placement at or below 0.20; fewer than 5 references = unknown. Repeats if the order is CXCL12-CXCR4 > CXCL14-CXCR4 > APP-CD74 and APP-CD74 is at or below 5% of eligible patients.
4. The same primary comparison in squamous patients, in all patients, and in Berlin and Cologne separately.
5. The 5% detection rule (original 47 of 47).
6. LIANA magnitude rank, same comparison (original: no clear difference, 25 against 17).
7. The frozen panel of 16 pairs: detection count and median specificity placement per pair, and their rank correlation over pairs scored in at least 5 patients (original +0.245 over 11 pairs).
8. Descriptive, labelled exploratory: across all stromal-to-T routes detected in at least 10% of eligible adenocarcinoma patients, the rank correlation between
   how many patients show a route and its median specificity placement, and where CXCL12-CXCR4 sits.

## What will be said
The primary verdict as written above, whichever it is. A repeat is a replication of the earlier result, not new biology.
