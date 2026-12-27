"""Command line: ``genorelay rank`` and ``genorelay compare``.

Purpose
    The whole workflow without writing Python, for users who want to run the method on a
    route table they already have.

Inputs
    ``genorelay rank --routes ROUTES.csv --panel A_B[,C_D|panel.txt] [--out OUT.csv]``
    and ``genorelay compare --routes ROUTES.csv --pair-a A_B --pair-b C_D``. Both accept
    ``--score``, ``--descending``, ``--min-patients``, ``--references`` and the matching
    scales.

Outputs
    ``rank`` writes the decision table as CSV, or prints it, and alongside it a
    ``settings.json`` recording every parameter used, so that a table can always be traced
    back to the run that produced it. ``compare`` prints the paired comparison as JSON.
    Exit status 0 on success, non-zero with a message on a bad input.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

from . import __version__
from .io import load_routes
from .placement import add_placement
from .rank import decision_table, recurrence_table
from .reference import MatchScales


def _read_panel(value: str) -> list[str]:
    """A panel is either a comma-separated list or a file with one route per line."""
    path = Path(value)
    if path.exists():
        return [line.strip() for line in path.read_text().splitlines() if line.strip()]
    return [item.strip() for item in value.split(",") if item.strip()]


def _common(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--routes", required=True, help="per-patient route table (CSV, .gz allowed)")
    parser.add_argument("--score", default="specificity_rank", help="score column (default: specificity_rank)")
    parser.add_argument(
        "--descending",
        action="store_true",
        help="a LARGER score means more distinctive (default: smaller, as LIANA+ reports)",
    )
    parser.add_argument("--n-patients", type=int, default=None, help="eligible patients, if more than appear in the table")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="genorelay",
        description="Rank cell-to-cell signals by recurrence and by within-patient distinctiveness.",
    )
    parser.add_argument("--version", action="version", version=f"genorelay {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    rank = sub.add_parser("rank", help="write the decision table for a panel")
    _common(rank)
    rank.add_argument("--panel", required=True, help="comma-separated routes (LIGAND_RECEPTOR) or a file of them")
    rank.add_argument("--out", required=True, help="output directory")
    rank.add_argument("--cutoff", type=float, default=0.20, help="matched placement counted as support (default 0.20)")
    rank.add_argument("--n-references", type=int, default=20, help="references per route per patient (default 20)")
    rank.add_argument("--min-references", type=int, default=5, help="fewer than this is unknown, not a failure (default 5)")
    rank.add_argument("--props-scale", type=float, default=0.20, help="matching scale for detection proportions")
    rank.add_argument("--means-scale", type=float, default=0.75, help="matching scale for mean expression")
    rank.add_argument("--all-routes", action="store_true", help="also write the table for every route")
    rank.add_argument(
        "--min-patients",
        type=int,
        default=1,
        help="count the specificity position only against routes seen in at least this many patients (default 1)",
    )

    compare = sub.add_parser("compare", help="paired within-patient comparison of two routes")
    _common(compare)
    compare.add_argument("--pair-a", required=True)
    compare.add_argument("--pair-b", required=True)
    compare.add_argument("--out", default=None, help="write JSON here instead of standard output")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    ascending = not args.descending
    routes = load_routes(args.routes)
    routes = add_placement(routes, score=args.score, ascending=ascending)

    if args.command == "rank":
        out = Path(args.out)
        out.mkdir(parents=True, exist_ok=True)
        panel = _read_panel(args.panel)
        table = decision_table(
            routes,
            panel,
            score=args.score,
            ascending=ascending,
            cutoff=args.cutoff,
            n_references=args.n_references,
            min_references=args.min_references,
            scales=MatchScales(props=args.props_scale, means=args.means_scale),
            n_patients=args.n_patients,
            min_patients=args.min_patients,
        )
        table.to_csv(out / "decision_table.csv")
        if args.all_routes:
            recurrence_table(
                routes, score=args.score, ascending=ascending, n_patients=args.n_patients
            ).to_csv(out / "all_routes.csv")
        settings = {
            "genorelay_version": __version__,
            "score": args.score,
            "ascending": ascending,
            "cutoff": args.cutoff,
            "n_references": args.n_references,
            "min_references": args.min_references,
            "min_patients": args.min_patients,
            "props_scale": args.props_scale,
            "means_scale": args.means_scale,
            "patients": int(routes["patient"].nunique()),
            "routes": int(routes["route"].nunique()),
            "panel": panel,
        }
        (out / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")
        with pd.option_context("display.width", 200, "display.max_columns", 50):
            print(table.to_string())
        print(f"\nwritten to {out}", file=sys.stderr)
        return 0

    from .compare import compare_pairs

    result = compare_pairs(routes, args.pair_a, args.pair_b, score=args.score, ascending=ascending)
    text = json.dumps(result, indent=2) + "\n"
    if args.out:
        Path(args.out).write_text(text)
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
