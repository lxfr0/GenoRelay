# Discovery panel (set 1)

This folder holds the archived per-donor results of the discovery panel, the 49 lung
adenocarcinoma donors across 8 cohorts in which the disagreement between recurrence and
within-patient distinctiveness was first observed. The paper quotes these values as obtained;
they are kept here so that every number in the paper has a table behind it in this repository.

These are archived outputs. They were produced before GenoRelay existed, by the stromal-to-T-cell
scoring described in the paper's Methods, and `genorelay` does not regenerate them. Every other
analysis in the paper is reproduced by the package and by `validation/`.

## Files, all in `data/`

| File | What it holds |
|---|---|
| `paired_donor_scores.csv` | One row per donor and detection threshold, carrying CXCL12-CXCR4 and APP-CD74 side by side with every score family, its rank and its placement. 49 donors. |
| `focal_donor_scores.csv` | The same values with one route per row. |
| `matched_control_comparison.csv` | The expression-matched control comparison for both routes. |
| `candidate_meta_analysis.csv` | Pooled recurrence, between-cohort spread and intervals for every candidate, including CXCL14-CXCR4. |
| `leave_one_cohort_out.csv` | The same fits with each cohort omitted in turn. |
| `cohort_accessions.csv` | The 8 cohorts and their public accessions. |

## Checking the numbers

```
python3 -I verify_discovery_panel.py
```

It uses only the standard library and recomputes, at the 10 percent detection rule, the values
the paper quotes for this panel: 49 donors in 8 cohorts; 42 carrying both routes; CXCL12-CXCR4
more distinctive than APP-CD74 in 42 of 42; CXCL12-CXCR4 detected in 42 of 49 and APP-CD74 in
49 of 49; median placements 0.064 and 0.823.
