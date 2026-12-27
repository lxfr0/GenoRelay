"""Component analysis: what placement and expression matching each add to the raw score.

Purpose
    Regenerates the component analysis of the manuscript (Table 7 and Supplementary
    Table 3). The patients of a cohort are divided at random into five groups, many
    times. Within each group every statistic is summarised per route, the routes are
    ranked, and the spread of a route's position across the five groups is recorded. A
    smaller spread means a different sample of patients would have returned the same
    ranking. The statistics compared are the recurrence count, the raw specificity score,
    placement within the patient, the matched placement, the same placement against
    references drawn at random, and the two support rates.

Inputs
    --routes      per-patient route table (CSV, optionally gzipped) with the columns
                  listed in the main README. For the manuscript this is the stromal to
                  T-cell table of the 343-patient lung atlas.
    --out         output directory (created if absent).
    --partitions  number of random five-way partitions (default 200, seeds 0 to 199).
    --seed        seed for the random reference draws (default 20261227).

Outputs
    component_analysis.csv         one row per statistic, floor and route set: mean spread
                                   and mean top-ten overlap between groups.
    matched_against_random.csv     per floor: mean spread of the matched and the
                                   random-reference placement, and the share of
                                   partitions in which the matched one is smaller.
    per_patient_references.csv.gz  matched and random-reference placement of every
                                   eligible route in every patient.
    The same tables are printed.

Settings, all fixed in the code below
    Five groups; a patient with sorted rank i in the permutation of seed s goes to group
    permutation[i] mod 5. Eligibility floors: routes detected in at least 10 percent
    (primary) and 25 percent (sensitivity) of patients. References: 20 nearest
    gene-disjoint routes with the package's matching scales, at least 5 for a verdict,
    ties at half credit, support at a matched placement of 0.20 or less. Random
    references: 20 drawn without replacement from the same gene-disjoint candidates.
    Orderable routes: those whose median raw score over all patients is below the
    maximum. Positions within a group: average rank of the group's own eligible routes,
    scaled to run from 0 to 1; the spread is taken over the routes present in all five
    groups. Top ten: the ten leading routes of each group, ties at the boundary broken by
    route name; overlap is the mean over the ten pairs of groups.

    P values across partitions are not computed: the partitions reuse the same patients,
    so they are not independent samples. The matched placement takes few distinct values
    and many routes tie at zero, so its top-ten overlap depends on how ties are broken
    and is not quoted in the manuscript; only its spread is.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

import genorelay as gr
from genorelay.reference import MATCH_COLUMNS, MatchScales, _genes

N_REFERENCES, MIN_REFERENCES, CUTOFF, N_GROUPS = 20, 5, 0.20, 5
FLOORS = ((0.10, "10% floor"), (0.25, "25% floor"))

#: name, per-patient column, how a group summarises it, whether smaller is better
STATISTICS = (
    ("Recurrence count", "specificity_rank", "count", False),
    ("Raw specificity score", "specificity_rank", "median", True),
    ("Placement within the patient", "specificity_rank_placement", "median", True),
    ("Matched placement, continuous", "matched", "median", True),
    ("Random-reference placement, continuous", "random", "median", True),
    ("Support rate, matched references", "support_matched", "mean", False),
    ("Support rate, random references", "support_random", "mean", False),
)


def reference_placements(routes: pd.DataFrame, eligible: set[str], seed: int) -> pd.DataFrame:
    """Matched and random-reference placement of every eligible route in every patient.

    A vectorised equivalent of ``genorelay.matched_references``: the same gene-disjoint
    rule, the same scaled distance and the same stable ordering of the nearest routes.
    """
    scales = MatchScales().as_array()
    columns = list(MATCH_COLUMNS)
    rng = np.random.default_rng(seed)
    rows = []
    for patient, block in routes.groupby("patient", sort=False):
        block = block.reset_index(drop=True)
        names = block["route"].to_numpy()
        genes = [_genes(r) for _, r in block[["ligand", "receptor"]].iterrows()]
        vocabulary = {g: k for k, g in enumerate(sorted(set().union(*genes)))}
        member = np.zeros((len(names), len(vocabulary)), bool)
        for i, gs in enumerate(genes):
            for g in gs:
                member[i, vocabulary[g]] = True
        xy = block[columns].to_numpy(float) / scales
        score = block["specificity_rank"].to_numpy(float)

        def placement(target: float, index: np.ndarray) -> float:
            if len(index) < MIN_REFERENCES:
                return np.nan
            s = score[index]
            return ((s < target).sum() + 0.5 * (s == target).sum()) / len(s)

        for i, name in enumerate(names):
            if name not in eligible:
                continue
            shares = (member @ member[i]).astype(bool)
            shares[i] = True
            candidates = np.flatnonzero(~shares)
            distance = np.sqrt(((xy[candidates] - xy[i]) ** 2).sum(axis=1))
            nearest = candidates[np.argsort(distance, kind="stable")[:N_REFERENCES]]
            drawn = candidates if len(candidates) <= N_REFERENCES else rng.choice(
                candidates, N_REFERENCES, replace=False
            )
            rows.append((name, patient, placement(score[i], nearest), placement(score[i], drawn)))
    return pd.DataFrame(rows, columns=["route", "patient", "matched", "random"])


def group_summary(values: np.ndarray, how: str) -> np.ndarray:
    """Summarise a patients-by-routes block per route; routes absent from the block give NaN."""
    present = np.isfinite(values).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # routes no patient of the block carries
        if how == "count":
            out = present.astype(float)
        elif how == "median":
            out = np.nanmedian(values, axis=0)
        else:
            out = np.nanmean(values, axis=0)
    out[present == 0] = np.nan
    return out


def positions(summary: np.ndarray, ascending: bool) -> np.ndarray:
    """Average rank of the routes a group carries, scaled to 0-1; NaN where it carries none."""
    out = np.full(len(summary), np.nan)
    ok = np.isfinite(summary)
    if ok.sum() > 1:
        ranks = rankdata(summary[ok] if ascending else -summary[ok], method="average")
        out[ok] = (ranks - 1) / (ok.sum() - 1)
    return out


def leading(summary: np.ndarray, ascending: bool, k: int = 10) -> set[int]:
    """Indices of the k leading routes, ties at the boundary broken by column order."""
    ok = np.flatnonzero(np.isfinite(summary))
    order = np.argsort(summary[ok] if ascending else -summary[ok], kind="stable")
    return set(ok[order[:k]])


def analyse(matrices: dict[str, np.ndarray], keep: np.ndarray, n_partitions: int) -> dict[str, dict[str, list[float]]]:
    """Spread and top-ten overlap of every statistic over the random partitions."""
    n_patients = next(iter(matrices.values())).shape[0]
    result = {name: {"spread": [], "top10": []} for name, *_ in STATISTICS}
    pairs = [(a, b) for a in range(N_GROUPS) for b in range(a + 1, N_GROUPS)]
    for seed in range(n_partitions):
        group = np.random.default_rng(seed).permutation(n_patients) % N_GROUPS
        for name, column, how, ascending in STATISTICS:
            block = matrices[column][:, keep]
            summaries = [group_summary(block[group == g], how) for g in range(N_GROUPS)]
            scaled = np.vstack([positions(s, ascending) for s in summaries])
            common = np.isfinite(scaled).all(axis=0)
            spread = scaled[:, common].max(axis=0) - scaled[:, common].min(axis=0)
            result[name]["spread"].append(float(spread.mean()))
            tops = [leading(s, ascending) for s in summaries]
            result[name]["top10"].append(float(np.mean([len(tops[a] & tops[b]) / 10 for a, b in pairs])))
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--routes", required=True)
    parser.add_argument("--out", default="component_analysis_out")
    parser.add_argument("--partitions", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261227)
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    routes = gr.add_placement(gr.load_routes(args.routes))
    patients = sorted(routes["patient"].unique())
    detection = routes.groupby("route")["patient"].nunique() / len(patients)
    eligible_10 = set(detection[detection >= FLOORS[0][0]].index)
    print(f"{len(routes):,} route rows, {len(patients)} patients, {len(eligible_10)} routes at the 10% floor")

    references = reference_placements(routes, eligible_10, args.seed)
    references.to_csv(out / "per_patient_references.csv.gz", index=False)
    table = routes[["route", "patient", "specificity_rank", "specificity_rank_placement"]].merge(
        references, on=["route", "patient"], how="left"
    )
    table["support_matched"] = (table["matched"] <= CUTOFF).astype(float).where(table["matched"].notna())
    table["support_random"] = (table["random"] <= CUTOFF).astype(float).where(table["random"].notna())

    names = sorted(detection.index)
    matrices = {
        column: table.pivot(index="patient", columns="route", values=column).reindex(index=patients, columns=names).to_numpy(float)
        for column in {c for _, c, *_ in STATISTICS}
    }
    detection = detection.reindex(names).to_numpy()
    pooled_raw = np.nanmedian(matrices["specificity_rank"], axis=0)

    rows, contrast = [], []
    for floor, label in FLOORS:
        eligible = detection >= floor
        orderable = eligible & (pooled_raw < np.nanmax(pooled_raw[eligible]))
        for keep, what in ((eligible, "all eligible routes"), (orderable, "orderable routes")):
            result = analyse(matrices, keep, args.partitions)
            for name, *_ in STATISTICS:
                rows.append({"floor": label, "routes": what, "n_routes": int(keep.sum()), "statistic": name,
                             "mean_spread": np.mean(result[name]["spread"]),
                             "top10_overlap_percent": 100 * np.mean(result[name]["top10"])})
            if what == "all eligible routes":
                matched = np.array(result["Matched placement, continuous"]["spread"])
                random = np.array(result["Random-reference placement, continuous"]["spread"])
                contrast.append({"floor": label, "n_routes": int(keep.sum()), "matched": matched.mean(),
                                 "random": random.mean(),
                                 "share_of_partitions_matched_smaller": float((matched < random).mean())})
    summary, contrast = pd.DataFrame(rows), pd.DataFrame(contrast)
    summary.to_csv(out / "component_analysis.csv", index=False)
    contrast.to_csv(out / "matched_against_random.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(summary.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
        print()
        print(contrast.to_string(index=False, float_format=lambda x: f"{x:.4f}"))


if __name__ == "__main__":
    main()
