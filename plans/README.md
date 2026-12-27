# Pre-specified analysis plans

*The analysis plans, each written and hashed before the data it governs was opened. Their
SHA-256 digests are printed in the manuscript and can be checked with
`sha256sum -c PLAN.sha256`. One file is an exception, recorded below.*
*Author: Alexander Rahman. Licence: MIT.*

Each directory holds one analysis plan exactly as it was written **before** the data it governs
were opened, together with its SHA-256 digest and the UTC timestamp at which the digest was taken.

| Directory | Analysis | Digest taken |
|---|---|---|
| `german_replication_2026-12-25/` | Replication of the paired within-patient comparison in 343 patients | 2026-12-25T05:02:50Z |
| `ctla4_treg_2026-12-26/` | Pre-specified endpoint, myeloid to regulatory T-cell direction, 34 donors | 2026-12-26T07:18:56Z |
| `cd8_direction_2026-12-26/` | Pre-specified endpoint, myeloid to CD8 T-cell direction, 38 donors | 2026-12-26T07:28:40Z |
| `calibration_shuffled_2026-12-26/` | Calibration of the measure under shuffled compartment labels, post hoc | 2026-12-26T10:46:46Z |

To check that a plan has not been altered since its digest was taken:

```bash
cd plans/german_replication_2026-12-25 && sha256sum -c PLAN.sha256
```

Three of the four match their recorded digests. The CTLA-4 plan does not: a sentence naming
the document's drafter was removed from it after the analysis was complete, and its digest and
timestamp were deliberately left as taken rather than recomputed, so `sha256sum -c` reports a
mismatch for that one file. No part of the question, the eligibility rule, the endpoints or the
decision rule was altered.

Each plan states its eligibility rule, its primary and secondary endpoints, the null distribution,
and an explicit inconclusive category. The CD8 plan's primary endpoint returned **inconclusive**,
and that outcome is reported as such rather than replaced.

These are local records of what was fixed before the outcome was seen. They are not public
preregistrations, and nothing here was lodged with a registry.
