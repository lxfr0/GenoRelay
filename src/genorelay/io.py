"""Read a per-patient route table and check that it can be used.

Purpose
    The single door into the package. Every other module assumes a frame that has been
    through ``prepare_routes``, so that no later function has to re-check its input.

Inputs
    A delimited text file, or an in-memory ``pandas.DataFrame``, with one row per route
    per patient and these columns: ``patient``, ``ligand``, ``receptor``,
    ``ligand_props``, ``receptor_props``, ``ligand_means``, ``receptor_means`` and a
    specificity score, by default ``specificity_rank``. LIANA+ column names are accepted
    and renamed; where a complex column is present it wins over the bare gene symbol,
    because two receptor complexes can share a member and would otherwise collide.

Outputs
    A validated frame with a ``route`` column added, which is the ligand and receptor
    joined by an underscore and is the key every other module ranks on. A missing column
    or a route repeated within one patient raises, naming the column or the route.

Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Author: Alexander Rahman. Licence: MIT.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

#: Columns every route table must carry. One row is one route in one patient.
REQUIRED_COLUMNS = (
    "patient",
    "ligand",
    "receptor",
    "ligand_props",
    "receptor_props",
    "ligand_means",
    "receptor_means",
    "specificity_rank",
)

#: Columns used when present, not required.
OPTIONAL_COLUMNS = ("source", "target", "magnitude_rank")

#: Column names written by LIANA+ that this package renames on load.
LIANA_ALIASES = {
    "pid": "patient",
    "donor_id": "patient",
    "sample": "patient",
}

#: Complex columns take priority over the bare symbol columns of the same name.
#:
#: LIANA+ writes both: ``receptor_complex`` is the full complex (``CD74_CXCR4``) while
#: ``receptor`` is only one member of it (``CD74``). Two different complexes can share a
#: member, so the bare symbols do not identify a route: in the German lung cohort
#: MIF->CD44_CD74 and MIF->CD74_CXCR4 both read as MIF->CD74. The complex is the identity,
#: and the bare symbol is kept as ``ligand_member`` / ``receptor_member``.
COMPLEX_COLUMNS = {"ligand_complex": "ligand", "receptor_complex": "receptor"}


def route_key(frame: pd.DataFrame) -> pd.Series:
    """Return the ``LIGAND_RECEPTOR`` label used to name a route."""
    return frame["ligand"].astype(str) + "_" + frame["receptor"].astype(str)


def load_routes(path: str | Path, sep: str | None = None) -> pd.DataFrame:
    """Load a per-patient route table and check it.

    Accepts the column names LIANA+ writes and renames them. Where both a complex column
    and a bare symbol column are present, the complex wins and the bare symbol is kept as
    ``ligand_member`` / ``receptor_member``; see :data:`COMPLEX_COLUMNS` for why.
    Adds a ``route`` column. Raises ``ValueError`` when a required column is missing or
    a patient carries the same route twice.
    """
    path = Path(path)
    read = pd.read_csv(path) if sep is None else pd.read_csv(path, sep=sep)
    return prepare_routes(read)


def resolve_complex_columns(frame: pd.DataFrame) -> pd.DataFrame:
    """Make ``ligand`` and ``receptor`` hold the complex, whatever the input carried.

    Three inputs are handled: bare symbol columns only (left as they are), complex columns
    only (renamed), and both (the complex becomes ``ligand`` / ``receptor`` and the bare
    symbol is kept as ``ligand_member`` / ``receptor_member``). Applying it to a frame it
    has already converted changes nothing, so it is safe to call more than once.
    """
    out = frame.copy()
    for complex_column, bare in COMPLEX_COLUMNS.items():
        if complex_column not in out.columns:
            continue
        if bare in out.columns:
            member = f"{bare}_member"
            if member in out.columns:
                out = out.drop(columns=[bare])
            else:
                out = out.rename(columns={bare: member})
        out = out.rename(columns={complex_column: bare})
    return out


def prepare_routes(frame: pd.DataFrame) -> pd.DataFrame:
    """Rename known aliases, validate, and add the ``route`` column."""
    out = resolve_complex_columns(frame)
    renames = {
        k: v for k, v in LIANA_ALIASES.items() if k in out.columns and v not in out.columns
    }
    out = out.rename(columns=renames)
    missing = [c for c in REQUIRED_COLUMNS if c not in out.columns]
    if missing:
        raise ValueError(
            "route table is missing required column(s): " + ", ".join(missing)
            + ". Expected at least: " + ", ".join(REQUIRED_COLUMNS)
        )
    out["route"] = route_key(out)
    duplicated = out.duplicated(["patient", "route"])
    if duplicated.any():
        example = out.loc[duplicated, ["patient", "route"]].iloc[0].to_dict()
        raise ValueError(f"a patient carries the same route twice, for example {example}")
    return out
