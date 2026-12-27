"""Optional: build a route table from single-cell data with LIANA+.

Purpose
    Covers the step before the rest of the package, for users who start from an AnnData
    object rather than a route table. It is optional on purpose: the ranking half of
    GenoRelay has no heavy dependencies and never imports this module.

Inputs
    An ``AnnData`` with raw counts, a column naming the patient, a column naming the cell
    type, and the sender and receiver cell types. Requires the extra dependencies:
    ``pip install "genorelay[score]"``.

Outputs
    A route table in the form io.py expects. Each patient is scored on its own and never
    pooled, counts are scaled to 10,000 per cell then log1p transformed, and the LIANA+
    settings used are returned alongside so they can be recorded.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd

#: Defaults used by the lung analyses. Changing any of these changes the numbers.
DEFAULTS = {
    "resource_name": "consensus",
    "expr_prop": 0.10,
    "min_cells": 10,
    "n_perms": 100,
    "seed": 1337,
    "aggregate_method": "rra",
    "target_sum": 10_000,
}


def normalise(counts, target_sum: int = 10_000):
    """Scale each cell's counts to ``target_sum`` and take ``log1p``, in place."""
    import scipy.sparse as sp

    matrix = counts.X
    totals = np.asarray(matrix.sum(axis=1)).ravel()
    totals[totals == 0] = 1.0
    if sp.issparse(matrix):
        scaling = sp.diags(target_sum / totals)
        counts.X = (scaling @ matrix).log1p()
    else:
        counts.X = np.log1p(matrix * (target_sum / totals)[:, None])
    return counts


def score_patient(
    adata,
    groupby: str,
    patient: str,
    source: str | None = None,
    target: str | None = None,
    **overrides,
) -> pd.DataFrame:
    """Run LIANA+ rank aggregation on one patient and return its route table.

    ``adata`` must already be normalised; call :func:`normalise` first if it holds raw
    counts. Pass ``source`` and ``target`` to keep one direction only. The returned frame
    carries the columns this package requires, with ``patient`` filled in.
    """
    import liana as li

    settings = {**DEFAULTS, **overrides}
    target_sum = settings.pop("target_sum")
    del target_sum  # applied by normalise(), not here
    result = li.mt.rank_aggregate(
        adata,
        groupby=groupby,
        use_raw=False,
        inplace=False,
        n_jobs=1,
        verbose=False,
        **settings,
    )
    frame = pd.DataFrame(result)
    if source is not None:
        frame = frame.loc[frame["source"].eq(source)]
    if target is not None:
        frame = frame.loc[frame["target"].eq(target)]
    frame = frame.rename(columns={"ligand_complex": "ligand", "receptor_complex": "receptor"})
    frame.insert(0, "patient", patient)
    return frame.reset_index(drop=True)


def score_cohort(
    patients: Sequence[tuple[str, object]],
    groupby: str,
    source: str | None = None,
    target: str | None = None,
    **overrides,
) -> pd.DataFrame:
    """Run :func:`score_patient` over ``(patient_id, adata)`` pairs and stack the results.

    Patients are scored one at a time and never pooled, because pooling would let the
    largest samples set the ranking for everyone.
    """
    frames = [
        score_patient(adata, groupby=groupby, patient=pid, source=source, target=target, **overrides)
        for pid, adata in patients
    ]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
