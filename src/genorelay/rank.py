"""Put recurrence, distinctiveness and matched support side by side.

Purpose
    Builds the table a user reports. The three columns answer different questions and are
    allowed to disagree; collapsing them into one score would hide exactly the
    disagreement the package is for.

Inputs
    A prepared route table with placement already added, a panel of candidate routes, the
    score column and its direction, and ``min_patients``, which sets the set of routes a
    specificity position is counted against.

Outputs
    ``recurrence_table`` gives per-route detection counts, recurrence rank, median
    placement and specificity position. ``joint_support`` gives, per panel route, the
    number of patients in which it is both detected and more distinctive than at least
    four fifths of its matched references, the number where too few comparable references
    existed to decide, and bounds that treat those unknowns both ways.
    ``decision_table`` joins the two.

Note
    ``min_patients`` changes both the specificity position and ``routes_compared``, so
    report the value used: a route can be 8th of the 222 routes seen in at least a tenth
    of patients and 11th of all 529.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence

import numpy as np
import pandas as pd

from .compare import wilson_interval
from .placement import add_placement
from .reference import MatchScales, close_references, matched_placement, matched_references


def recurrence_table(
    routes: pd.DataFrame,
    score: str = "specificity_rank",
    ascending: bool = True,
    min_patients: int = 1,
    n_patients: int | None = None,
) -> pd.DataFrame:
    """One row per route: how often it is detected and how distinctive it is.

    ``recurrence_rank`` orders by the number of patients, ``specificity_rank_position``
    by the median within-patient placement. The two are reported together, never
    averaged: in the lung data they order routes differently, which is the point.
    """
    placed = routes if f"{score}_placement" in routes.columns else add_placement(
        routes, score=score, ascending=ascending
    )
    total = n_patients if n_patients is not None else placed["patient"].nunique()
    column = f"{score}_placement"

    grouped = placed.groupby("route")
    table = pd.DataFrame(
        {
            "patients_detected": grouped["patient"].nunique(),
            "median_placement": grouped[column].median(),
            "mean_placement": grouped[column].mean(),
            "patients_top_fifth": grouped[column].apply(lambda s: int((s <= 0.20).sum())),
        }
    )
    table["patients_eligible"] = total
    table["detection_rate"] = table["patients_detected"] / total
    table = table.loc[table["patients_detected"] >= min_patients]
    table["recurrence_rank"] = table["patients_detected"].rank(ascending=False, method="min").astype(int)
    table["specificity_position"] = table["median_placement"].rank(ascending=True, method="min").astype("Int64")
    return table.sort_values("median_placement")


def joint_support(
    routes: pd.DataFrame,
    panel: Sequence[str],
    score: str = "specificity_rank",
    ascending: bool = True,
    cutoff: float = 0.20,
    n_references: int = 20,
    min_references: int = 5,
    scales: MatchScales | None = None,
    exclude_panel: bool = True,
    n_patients: int | None = None,
) -> pd.DataFrame:
    """For each panel route, in how many patients it is detected *and* beats its references.

    A patient counts as supporting the route when the route is detected there and its
    matched placement is at or below ``cutoff``. A patient where too few references could
    be matched is counted as *unknown*, never as a failure, and the bounds show what the
    unknowns could do: ``rate_low`` treats every unknown as a failure and ``rate_high``
    as a success. Report count, rate, unknowns and bounds together.
    """
    scales = scales or MatchScales()
    panel = list(panel)
    total = n_patients if n_patients is not None else routes["patient"].nunique()
    blocked = set(panel) if exclude_panel else set()

    rows = []
    by_patient = {pid: block for pid, block in routes.groupby("patient", sort=False)}
    for route in panel:
        detected = supported = unknown = 0
        references_used = []
        close_counts = []
        for block in by_patient.values():
            if route not in set(block["route"]):
                continue
            detected += 1
            references = matched_references(
                block, route, n_references=n_references, scales=scales, exclude=blocked - {route}
            )
            close_counts.append(close_references(block, route, references, scales=scales))
            placement, used = matched_placement(
                block,
                route,
                score=score,
                ascending=ascending,
                n_references=n_references,
                min_references=min_references,
                scales=scales,
                exclude=blocked - {route},
            )
            references_used.append(used)
            if np.isnan(placement):
                unknown += 1
            elif placement <= cutoff:
                supported += 1
        decided = detected - unknown
        low, high = wilson_interval(supported, total) if total else (np.nan, np.nan)
        rows.append(
            {
                "route": route,
                "patients_eligible": total,
                "patients_detected": detected,
                "patients_decided": decided,
                "patients_unknown": unknown,
                "patients_supported": supported,
                "support_rate_of_decided": supported / decided if decided else np.nan,
                "rate_low": supported / total if total else np.nan,
                "rate_high": (supported + unknown) / total if total else np.nan,
                "wilson_low": low,
                "wilson_high": high,
                "median_references": float(np.median(references_used)) if references_used else np.nan,
                "median_close_references": float(np.median(close_counts)) if close_counts else np.nan,
            }
        )
    return pd.DataFrame(rows).set_index("route")


def decision_table(
    routes: pd.DataFrame,
    panel: Iterable[str],
    score: str = "specificity_rank",
    ascending: bool = True,
    min_patients: int = 1,
    **kwargs,
) -> pd.DataFrame:
    """The table to report: recurrence, distinctiveness and matched support per panel route.

    This is deliberately not a single score. Each column answers a different question and
    they disagree; collapsing them would hide the disagreement that the method is for.

    ``min_patients`` sets which routes the specificity position is counted against. It
    changes that position and ``routes_compared``, so state the value you used: a route
    can be 8th of the 222 routes seen in at least a tenth of patients and 11th of all 529.
    """
    panel = list(panel)
    recurrence = recurrence_table(
        routes, score=score, ascending=ascending, min_patients=min_patients,
        n_patients=kwargs.get("n_patients"),
    )
    support = joint_support(routes, panel, score=score, ascending=ascending, **kwargs)
    keep = [
        "patients_detected",
        "patients_eligible",
        "detection_rate",
        "recurrence_rank",
        "median_placement",
        "specificity_position",
    ]
    missing = [r for r in panel if r not in recurrence.index]
    recurrence = pd.concat([recurrence, recurrence.reindex([r for r in missing])]).loc[
        ~pd.Index(list(recurrence.index) + list(missing)).duplicated()
    ] if missing else recurrence
    joined = recurrence.reindex(panel)[keep].join(
        support[
            [
                "patients_supported",
                "patients_unknown",
                "support_rate_of_decided",
                "rate_low",
                "rate_high",
                "median_references",
                "median_close_references",
            ]
        ]
    )
    joined["routes_compared"] = len(recurrence)
    if missing:
        joined.loc[missing, "note"] = "not detected in any patient"
    return joined
