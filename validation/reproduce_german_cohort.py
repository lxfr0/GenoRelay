"""Check that genorelay reproduces the German lung cohort result of 2026-12-26.

usage:
    python reproduce_german_cohort.py --routes ROUTES.csv.gz --patients PATIENTS.csv

ROUTES is a per-patient route table of stromal-to-T-cell routes (LIANA+ rank-aggregation
output is accepted as written). PATIENTS is a table indexed by patient id with an
``Entity`` column holding the histology, used only to select the adenocarcinoma subset.

Every expected value is listed in validation/README.md. The script exits non-zero if any
of them has moved.
"""

from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd

import genorelay as gr
from genorelay.io import prepare_routes

EXPECTED = {
    "patients_with_both": 213,
    "patients_a_more_distinctive": 213,
    "median_placement_a": 0.0549,
    "median_placement_b": 0.8636,
    "sign_test_p": 1.52e-64,
    "support_cxcl12": 186,
    "support_cxcl14": 22,
    "support_app": 0,
    "position_cxcl12": 8,
    "position_app": 211,
    "routes_compared": 222,
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--routes", required=True)
    parser.add_argument("--patients", required=True)
    parser.add_argument("--entity", default="LUAD", help="histology label to select (default LUAD)")
    args = parser.parse_args(argv)

    failures: list[str] = []

    def check(name: str, got, want, tolerance: float = 0.0) -> None:
        ok = abs(got - want) <= tolerance if tolerance else got == want
        print(f"  {'OK  ' if ok else 'FAIL'} {name:34s} got {got!r:<24} expected {want!r}")
        if not ok:
            failures.append(name)

    raw = pd.read_csv(args.routes)
    patients = pd.read_csv(args.patients, index_col=0)
    routes = prepare_routes(raw)
    selected = list(patients.index[patients["Entity"].eq(args.entity)])
    print(f"route rows {len(routes):,} | patients {routes.patient.nunique()} | {args.entity} {len(selected)}")

    if "pair" in routes.columns:
        agree = int((routes["route"] == routes["pair"]).sum())
        check("route key matches 'pair' column", agree, len(routes))

    subset = routes.loc[routes.patient.isin(selected)].copy()
    before = subset["specificity_rank_placement"].to_numpy() if "specificity_rank_placement" in subset else None
    subset = gr.add_placement(subset)
    if before is not None:
        same = int(np.isclose(subset["specificity_rank_placement"].to_numpy(), before, atol=1e-12, equal_nan=True).sum())
        check("placement recomputed identically", same, len(subset))

    print("\nprimary paired comparison")
    result = gr.compare_pairs(subset, "CXCL12_CXCR4", "APP_CD74")
    check("patients carrying both", result["patients_with_both"], EXPECTED["patients_with_both"])
    check("CXCL12_CXCR4 more distinctive in", result["patients_a_more_distinctive"], EXPECTED["patients_a_more_distinctive"])
    check("median placement CXCL12_CXCR4", round(result["median_placement_a"], 4), EXPECTED["median_placement_a"], 1e-4)
    check("median placement APP_CD74", round(result["median_placement_b"], 4), EXPECTED["median_placement_b"], 1e-4)
    check("sign-test p", result["sign_test_p"], EXPECTED["sign_test_p"], 1e-65)

    print("\nmatched support")
    panel = ["CXCL12_CXCR4", "CXCL14_CXCR4", "APP_CD74"]
    support = gr.joint_support(subset, panel, n_patients=len(selected))
    check("supported, CXCL12_CXCR4", int(support.loc["CXCL12_CXCR4", "patients_supported"]), EXPECTED["support_cxcl12"])
    check("supported, CXCL14_CXCR4", int(support.loc["CXCL14_CXCR4", "patients_supported"]), EXPECTED["support_cxcl14"])
    check("supported, APP_CD74", int(support.loc["APP_CD74", "patients_supported"]), EXPECTED["support_app"])

    print("\nspecificity position among routes seen in at least a tenth of patients")
    floor = int(np.ceil(0.10 * len(selected)))
    table = gr.decision_table(subset, panel, n_patients=len(selected), min_patients=floor)
    check("routes compared", int(table["routes_compared"].iloc[0]), EXPECTED["routes_compared"])
    check("position, CXCL12_CXCR4", int(table.loc["CXCL12_CXCR4", "specificity_position"]), EXPECTED["position_cxcl12"])
    check("position, APP_CD74", int(table.loc["APP_CD74", "specificity_position"]), EXPECTED["position_app"])

    print()
    if failures:
        print(f"{len(failures)} check(s) moved: " + ", ".join(failures))
        return 1
    print(f"all checks reproduced with genorelay {gr.__version__}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
