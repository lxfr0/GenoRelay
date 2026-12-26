"""GenoRelay: rank cell-to-cell signals by recurrence and by within-patient distinctiveness.

The package separates two quantities that are often blended into one score:

* **recurrence** - in how many patients a ligand-receptor route is detected at all;
* **distinctiveness** - how a route's specificity score compares, inside the same patient,
  with reference routes matched on detection and expression.

They are reported side by side with their coverage, never combined, because the project's
own results show they order candidates differently and measure different things.

Typical use::

    import genorelay as gr

    routes = gr.load_routes("routes.csv.gz")          # one row per patient and route
    routes = gr.add_placement(routes)                 # within-patient placement
    table  = gr.decision_table(routes, panel=["CXCL12_CXCR4", "APP_CD74"])
    pair   = gr.compare_pairs(routes, "CXCL12_CXCR4", "APP_CD74")

Nothing here establishes that a highly ranked route matters for treatment.
"""

from .io import load_routes, route_key, REQUIRED_COLUMNS
from .placement import add_placement, detection_table
from .reference import matched_references, matched_placement, close_references, MatchScales
from .rank import joint_support, decision_table, recurrence_table
from .compare import compare_pairs, wilson_interval, sign_test

__version__ = "0.3.0"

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
