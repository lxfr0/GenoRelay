# Pre-specified analysis plans

*The analysis plans, each recorded before the results of the analysis it governs were examined. The SHA-256 digests
printed in the manuscript can be checked with `sha256sum -c PLAN.sha256`.*
*Author: Alexander Rahman. Licence: MIT.*

Each directory holds one analysis plan, recorded **before** the results of the analysis it governs
were examined,
together with its UTC timestamp and, where one is offered, its SHA-256 digest. A plan that carries
a digest is exactly as it was written.

| Directory | Analysis | Digest taken |
|---|---|---|
| `german_replication_2026-12-25/` | Replication of the paired within-patient comparison in 343 patients | written 2026-12-26T05:02:50Z, timestamp only |
| `ctla4_treg_2026-12-26/` | Pre-specified endpoint, myeloid to regulatory T-cell direction, 34 donors | written 2026-12-26T07:18:56Z, timestamp only |
| `cd8_direction_2026-12-26/` | Pre-specified endpoint, myeloid to CD8 T-cell direction, 38 donors | written 2026-12-26T07:28:40Z, timestamp only |
| `calibration_shuffled_2026-12-26/` | Calibration of the measure under shuffled compartment labels, post hoc | 2026-12-26T10:46:46Z |
| `external_validation_2026-12-27/` | External validation: `PLAN_lung.md`, 41 new lung patients from two studies; `PLAN_breast.md`, 104 breast cancer patients from six studies. Hashed together with the analysis code in `code/` | 2026-12-27T09:08:40Z |

To check that a plan has not been altered since its digest was taken:

```bash
cd plans/calibration_shuffled_2026-12-26 && sha256sum -c PLAN.sha256
```

The replication plan, the CTLA-4 plan and the CD8 plan are provided with their timestamps
only. A few words in each, describing where the starting claim came from, were changed after
the analysis, so no digest is offered for those three files. Nothing concerning the question, the eligibility
rule, the endpoints or the decision rule was altered. The CTLA-4 endpoint was then repeated, word for word, under the hashed plan
`external_validation_2026-12-27/PLAN_lung.md` in 41 patients from two further studies.

The external validation directory holds two plans and the three scripts that analyse them
under one digest file, so one command checks all five:

```bash
cd plans/external_validation_2026-12-27 && sha256sum -c PLAN.sha256
```

Each plan states its eligibility rule, its primary and secondary endpoints, the null distribution,
and an explicit inconclusive category. Where a primary endpoint returned inconclusive (the CD8 plan,
and the breast plan's comparison of placement with the raw score), that outcome is reported
as such.

These are local records of what was fixed before the outcome was seen. They are not public
preregistrations, and nothing here was lodged with a registry.
