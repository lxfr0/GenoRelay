"""GenoRelay: rank cell-cell signalling routes by recurrence and by within-patient
distinctiveness, and keep the two apart.

Purpose
    The package entry point. It re-exports everything a user needs, so that
    ``import genorelay as gr`` is enough for the whole workflow, and it defines the
    package version.

    Two quantities are kept separate throughout and are never blended into one score:
    recurrence, meaning in how many patients a route is detected at all, and
    distinctiveness, meaning how a route's specificity score compares, inside the same
    patient, with reference routes matched on how widely and how strongly their own genes
    are expressed.

Inputs
    Nothing. This module only imports and re-exports.

Outputs
    The public names: load_routes, prepare_routes, route_key, add_placement,
    detection_table, recurrence_table, joint_support, decision_table, matched_references,
    close_references, matched_placement, MatchScales, compare_pairs, sign_test,
    wilson_interval, REQUIRED_COLUMNS.

Read next
    placement.py for the core measure, reference.py for the control it is judged against.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

from .io import load_routes, route_key, REQUIRED_COLUMNS
from .placement import add_placement, detection_table
from .reference import matched_references, matched_placement, close_references, MatchScales
from .rank import joint_support, decision_table, recurrence_table
from .compare import compare_pairs, wilson_interval, sign_test

__version__ = "0.3.2"

__all__ = [
    "load_routes",
    "route_key",
    "REQUIRED_COLUMNS",
    "add_placement",
    "detection_table",
    "matched_references",
    "matched_placement",
    "close_references",
    "MatchScales",
    "joint_support",
    "decision_table",
    "recurrence_table",
    "compare_pairs",
    "wilson_interval",
    "sign_test",
    "__version__",
]
