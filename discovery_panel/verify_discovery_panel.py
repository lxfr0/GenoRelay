"""Recompute the discovery-panel values quoted in the GenoRelay paper.

Usage: python3 -I verify_discovery_panel.py
Reads only the CSV files in data/ and the Python standard library.
"""
import csv
import os
import statistics as st

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def rows(name):
    with open(os.path.join(HERE, name), newline="") as fh:
        return list(csv.DictReader(fh))


def main():
    paired = [r for r in rows("paired_donor_scores.csv") if r["threshold"] == "0.1"]
    donors = {r["donor_id"] for r in paired}
    cohorts = {r["cohort"] for r in paired}
    both = [r for r in paired if r["status_cx"] == "ranked" and r["status_app"] == "ranked"]
    cx = [float(r["specificity_rank_placement_cx"]) for r in both]
    app = [float(r["specificity_rank_placement_app"]) for r in both]
    wins = sum(a < b for a, b in zip(cx, app))

    checks = [
        ("donors in the discovery panel", len(donors), 49),
        ("cohorts", len(cohorts), 8),
        ("donors carrying both routes", len(both), 42),
        ("CXCL12-CXCR4 more distinctive than APP-CD74", wins, 42),
        ("CXCL12-CXCR4 detected", sum(r["status_cx"] == "ranked" for r in paired), 42),
        ("APP-CD74 detected", sum(r["status_app"] == "ranked" for r in paired), 49),
        ("median placement, CXCL12-CXCR4", round(st.median(cx), 3), 0.064),
        ("median placement, APP-CD74", round(st.median(app), 3), 0.823),
    ]
    width = max(len(name) for name, _, _ in checks)
    ok = True
    for name, got, want in checks:
        good = got == want
        ok = ok and good
        print(f"{name:<{width}}  {got!s:>8}  expected {want!s:>8}  {'OK' if good else 'MISMATCH'}")
    print("\nAll checks passed." if ok else "\nSome checks did not match.")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
