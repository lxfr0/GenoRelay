"""Within-patient placement of a route among that patient's other routes."""

from __future__ import annotations

import numpy as np
import pandas as pd


def add_placement(
    routes: pd.DataFrame,
    score: str = "specificity_rank",
    ascending: bool = True,
    column: str | None = None,
) -> pd.DataFrame:
    """Add the within-patient placement of ``score``.

    Placement is ``(rank - 1) / (n - 1)`` over the routes that patient has, with ties
    averaged, so 0 is the most distinctive route in that patient and 1 the least.
    A patient whose scores are all equal gets ``NaN``, because it carries no ordering.

    ``ascending=True`` means a smaller score is more distinctive, which is how
    LIANA+ reports ``specificity_rank``.
    """
    if score not in routes.columns:
        raise ValueError(f"score column {score!r} is not in the route table")
    out = routes.copy()
    target = column or f"{score}_placement"
    values = out[score].replace([np.inf, -np.inf], np.nan)
    out[target] = np.nan
    for patient, index in out.groupby("patient", sort=False).groups.items():
        block = values.loc[index]
        usable = block.notna().sum()
        if block.nunique(dropna=True) < 2 or usable < 2:
            continue
        rank = block.rank(method="average", ascending=ascending)
        out.loc[index, target] = (rank - 1) / (usable - 1)
    return out


def detection_table(routes: pd.DataFrame, n_patients: int | None = None) -> pd.DataFrame:
    """Count, per route, in how many patients it was detected.

    A row in the route table means the route passed the detection rule in that patient,
    so a count here is a count of patients. ``n_patients`` defaults to the number of
    patients present in the table; pass the number of eligible patients when some
    eligible patient has no row at all.
    """
    total = n_patients if n_patients is not None else routes["patient"].nunique()
    if total <= 0:
        raise ValueError("n_patients must be positive")
    counted = (
        routes.groupby("route")["patient"]
        .nunique()
        .rename("patients_detected")
        .to_frame()
    )
    counted["patients_eligible"] = total
    counted["detection_rate"] = counted["patients_detected"] / total
    return counted.sort_values("patients_detected", ascending=False)
