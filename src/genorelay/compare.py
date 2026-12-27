"""Paired within-patient comparison of two nominated routes.

Purpose
    When the question is whether route A is more distinctive than route B, this compares
    them inside each patient that carries both, so that differences between patients
    cannot drive the result.

Inputs
    A prepared route table with placement added, and the two route keys.

Outputs
    A dictionary: how many patients carry both routes, in how many A is the more
    distinctive, in how many B is, how many ties, the fraction of all paired patients in
    which A is the more distinctive with a Wilson 95% interval, an exact two-sided sign
    test p-value, and each route's median placement. The sign test uses the informative
    pairs only, that is wins and losses; tied patients are counted and reported but carry
    no information about direction, and a comparison in which every patient is tied
    returns no p-value. ``wilson_interval`` and ``sign_test`` are exposed separately and
    are exact at zero and full counts.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

from __future__ import annotations

from math import comb, sqrt

import numpy as np
import pandas as pd

from .placement import add_placement


def wilson_interval(successes: int, total: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score interval for a proportion, 95% by default.

    Preferred over the normal approximation because the counts here often sit at 0 or at
    the maximum, where the normal interval runs past 0 and 1.
    """
    if total <= 0:
        return float("nan"), float("nan")
    phat = successes / total
    denominator = 1 + z * z / total
    centre = (phat + z * z / (2 * total)) / denominator
    spread = z * sqrt(phat * (1 - phat) / total + z * z / (4 * total * total)) / denominator
    low = 0.0 if successes == 0 else max(0.0, centre - spread)
    high = 1.0 if successes == total else min(1.0, centre + spread)
    return low, high


def sign_test(successes: int, total: int) -> float:
    """Two-sided exact sign-test p-value against a fair coin.

    ``total`` is the number of informative pairs, wins plus losses, with ties left out.
    Computed exactly, because with every patient agreeing the normal approximation is
    meaningless and the exact value is the honest one to report. Returns ``nan`` when
    there is no informative pair.
    """
    if total <= 0:
        return float("nan")
    tail = sum(comb(total, k) for k in range(min(successes, total - successes) + 1))
    return min(1.0, 2 * tail / (2**total))


def compare_pairs(
    routes: pd.DataFrame,
    route_a: str,
    route_b: str,
    score: str = "specificity_rank",
    ascending: bool = True,
) -> dict[str, object]:
    """Compare two routes patient by patient, counting only patients carrying both.

    Returns the counts of wins, losses and ties, the exact sign-test p-value over wins
    and losses, a Wilson interval for the share of all paired patients in which A is the
    more distinctive, and the two median placements. Restricting to patients that carry
    both routes is what makes this paired: an unpaired comparison would confound the
    result with which patients detect which route.
    """
    placed = routes if f"{score}_placement" in routes.columns else add_placement(
        routes, score=score, ascending=ascending
    )
    column = f"{score}_placement"
    wide = (
        placed.loc[placed["route"].isin([route_a, route_b]), ["patient", "route", column]]
        .pivot(index="patient", columns="route", values=column)
    )
    for route in (route_a, route_b):
        if route not in wide.columns:
            wide[route] = np.nan
    both = wide[[route_a, route_b]].dropna()
    n = int(len(both))
    wins = int((both[route_a] < both[route_b]).sum())
    losses = int((both[route_a] > both[route_b]).sum())
    ties = n - wins - losses
    low, high = wilson_interval(wins, n)
    return {
        "route_a": route_a,
        "route_b": route_b,
        "patients_with_both": n,
        "patients_a_more_distinctive": wins,
        "patients_b_more_distinctive": losses,
        "patients_tied": ties,
        "informative_pairs": wins + losses,
        "fraction": wins / n if n else float("nan"),
        "wilson_low": low,
        "wilson_high": high,
        "sign_test_p": sign_test(wins, wins + losses),
        "median_placement_a": float(both[route_a].median()) if n else float("nan"),
        "median_placement_b": float(both[route_b].median()) if n else float("nan"),
        "patients_with_a_only": int(wide[route_a].notna().sum() - n),
        "patients_with_b_only": int(wide[route_b].notna().sum() - n),
    }
