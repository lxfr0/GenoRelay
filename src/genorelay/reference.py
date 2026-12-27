"""Matched reference routes: the within-patient control the package exists for.

Purpose
    A route can look distinctive merely because its two genes are widely expressed.
    Every route is therefore compared with reference routes drawn from the same patient,
    chosen to resemble it in how widely (``*_props``) and how strongly (``*_means``) their
    genes are expressed, and sharing neither gene with it.

Inputs
    One patient's rows, the route to judge, the number of references to draw, by default
    20, the scales that set how much a difference in each matching column counts, and
    optionally a set of routes to exclude. Panel candidates are excluded from each other's
    reference sets, so that two routes under test cannot validate one another.

Outputs
    ``matched_references`` returns the chosen reference rows. ``matched_placement``
    returns the share of them that are more distinctive than the route, with ties at half
    credit, so a value of 0 means the route beat every reference. ``close_references``
    counts how many of the references are genuinely close on every matching column, which
    is how the package reports when no fair comparison could be built.

Note
    Because panel members are excluded, a route's matched support depends on what was
    nominated alongside it. Score a route alone and inside a panel and the two numbers can
    differ; state which you used.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

#: Columns the matching uses, in order.
MATCH_COLUMNS = ("ligand_props", "receptor_props", "ligand_means", "receptor_means")


@dataclass(frozen=True)
class MatchScales:
    """How much a difference in each matching column counts.

    Distances are divided by these before being combined, so a smaller number makes
    that column matter more. The defaults treat a 0.20 difference in detection
    proportion as comparable with a 0.75 difference in mean expression, which is what
    the lung analyses used.
    """

    props: float = 0.20
    means: float = 0.75

    def as_array(self) -> np.ndarray:
        if self.props <= 0 or self.means <= 0:
            raise ValueError("match scales must be positive")
        return np.array([self.props, self.props, self.means, self.means], float)


def _genes(route_row: pd.Series) -> set[str]:
    """Every gene symbol a route mentions, complexes split on ``_``."""
    out: set[str] = set()
    for field in ("ligand", "receptor"):
        out.update(str(route_row[field]).split("_"))
    return out


def matched_references(
    patient_routes: pd.DataFrame,
    route: str,
    n_references: int = 20,
    scales: MatchScales | None = None,
    exclude: set[str] | None = None,
) -> pd.DataFrame:
    """Return the reference routes for one route in one patient, nearest first.

    ``patient_routes`` must hold a single patient. References exclude the route itself,
    anything in ``exclude`` (pass the rest of the panel, so panel members do not act as
    each other's controls), and any route sharing a gene with the target. Returns an
    empty frame when the route is not present in this patient.
    """
    scales = scales or MatchScales()
    if route not in set(patient_routes["route"]):
        return patient_routes.iloc[0:0]

    target = patient_routes.loc[patient_routes["route"].eq(route)].iloc[0]
    target_genes = _genes(target)
    blocked = set(exclude or set()) | {route}

    pool = patient_routes.loc[~patient_routes["route"].isin(blocked)].copy()
    if pool.empty:
        return pool
    shares_gene = pool.apply(lambda row: bool(_genes(row) & target_genes), axis=1)
    pool = pool.loc[~shares_gene]
    if pool.empty:
        return pool

    weights = scales.as_array()
    here = pool[list(MATCH_COLUMNS)].to_numpy(float)
    there = target[list(MATCH_COLUMNS)].to_numpy(float)
    distance = np.sqrt((((here - there) / weights) ** 2).sum(axis=1))
    pool = pool.assign(match_distance=distance).sort_values("match_distance", kind="mergesort")
    return pool.head(n_references)


def close_references(
    patient_routes: pd.DataFrame,
    route: str,
    references: pd.DataFrame,
    scales: MatchScales | None = None,
) -> int:
    """How many of the chosen references are genuinely close, not merely nearest.

    The nearest 20 routes are always taken, however far away they are. This counts those
    within one scale unit on every matching column, which is the honest measure of whether
    a fair comparison existed in that patient. A low count beside a strong placement is a
    warning, not a result.
    """
    scales = scales or MatchScales()
    if references.empty or route not in set(patient_routes["route"]):
        return 0
    target = patient_routes.loc[patient_routes["route"].eq(route)].iloc[0]
    limits = scales.as_array()
    difference = np.abs(
        references[list(MATCH_COLUMNS)].to_numpy(float) - target[list(MATCH_COLUMNS)].to_numpy(float)
    )
    return int((difference <= limits).all(axis=1).sum())


def matched_placement(
    patient_routes: pd.DataFrame,
    route: str,
    score: str = "specificity_rank",
    ascending: bool = True,
    n_references: int = 20,
    min_references: int = 5,
    scales: MatchScales | None = None,
    exclude: set[str] | None = None,
) -> tuple[float, int]:
    """Where a route sits among its matched references, in one patient.

    Returns ``(placement, n_references_used)``. Placement is the share of references
    that are more distinctive than the route, with ties counted as half, so 0.0 means it
    beats all of them and 1.0 that all of them beat it. Returns ``(nan, k)`` when the
    route is absent or fewer than ``min_references`` references could be matched, which
    is reported as *unknown* rather than counted as a failure.

    Ties take half credit rather than none, so that a route surrounded by references with
    the same score lands in the middle instead of appearing to beat them all.
    """
    references = matched_references(
        patient_routes, route, n_references=n_references, scales=scales, exclude=exclude
    )
    used = int(len(references))
    if used < min_references:
        return float("nan"), used


    target_score = float(patient_routes.loc[patient_routes["route"].eq(route), score].iloc[0])
    reference_scores = references[score].to_numpy(float)
    if not np.isfinite(target_score) or not np.isfinite(reference_scores).any():
        return float("nan"), used
    better = (reference_scores < target_score) if ascending else (reference_scores > target_score)
    tied = reference_scores == target_score
    return float((better.sum() + 0.5 * tied.sum()) / used), used
