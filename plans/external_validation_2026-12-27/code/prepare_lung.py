"""Author: Alexander Rahman. Licence: MIT. Part of GenoRelay, https://github.com/lxfr0/GenoRelay
Purpose: Recreate the two-study lung input for GenoRelay external validation.
Input: the pinned extended lung atlas H5AD, version 5b319723-5f04-40b9-b044-1683e8a913e5.
Output: a new directory with cells.csv, counts.npz and genes.txt for score.py.

This optional preparation utility is separate from the frozen scoring scripts.
It reads selected raw CSR rows in blocks. It never densifies the count matrix.
"""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

STUDIES = {"Leader_Merad_2021": 30, "UKIM-V": 12}
GROUPS = {
    "T cell": "T", "B cell": "B_plasma", "Plasma cell": "B_plasma",
    "Endothelial cell": "Endothelial", "Epithelial cell": "Epithelial",
    "Mast cell": "Mast", "NK cell": "NK", "Stromal": "Stromal",
    "Macrophage/Monocyte": "Myeloid", "cDC": "Myeloid",
    "pDC": "Myeloid", "Neutrophils": "Myeloid",
}
BYTES = 17_616_543_376
N_CELLS, N_GENES, N_VALUES = 160_101, 17_764, 203_832_609


def require(valid, message):
    if not valid:
        raise ValueError(message)


def column(group, key):
    """Read either a categorical H5AD column or a string vector."""
    field = group[key]
    if isinstance(field, h5py.Group):
        return pd.Categorical.from_codes(
            field["codes"][:], categories=field["categories"].asstr()[:]
        )
    return field.asstr()[:]


def select_rows(atlas):
    """Keep source order so the metadata and count matrix always line up."""
    names = ("study donor_id sample dataset disease tissue origin doublet_status "
             "ann_coarse ann_fine").split()
    obs = pd.DataFrame({key: column(atlas["obs"], key) for key in names})
    keep = (obs["study"].isin(STUDIES) & obs["origin"].eq("tumor_primary")
            & obs["tissue"].eq("lung") & obs["disease"].eq("lung adenocarcinoma")
            & obs["doublet_status"].eq("singlet"))
    cells = obs.loc[keep].copy()
    require(len(cells) == N_CELLS, "Unexpected cell count. Check the H5AD version.")
    require(not cells.isna().any().any(), "Missing metadata in the selected cells.")
    sizes = cells.groupby("study", observed=True)["donor_id"].nunique().to_dict()
    require(sizes == STUDIES, "Unexpected study sizes before cell-count eligibility.")
    for src, target in [("donor_id", "study"), ("sample", "donor_id")]:
        counts = cells.groupby(src, observed=True)[target].nunique()
        require(counts.max() == 1, "Ambiguous atlas identifiers.")
    cells = cells.rename(columns={"study": "cohort", "donor_id": "donor", "ann_fine": "label"})
    # The frozen scorer splits Tregs out of T using the original fine label.
    cells["group"] = cells["ann_coarse"].astype(str).map(GROUPS)
    require(cells["group"].notna().all(), "Unmapped atlas cell group.")
    cells["original_row"] = cells.index
    return cells[["cohort", "donor", "group", "label", "dataset", "original_row"]]


def gene_names(atlas):
    genes = pd.Index(column(atlas["raw/var"], "feature_name"))
    require(len(genes) == N_GENES and genes.is_unique and genes.notna().all(),
            "Expected 17,764 unique feature names in raw/var.")
    return genes


def blocks(atlas, rows):
    """Read adjacent stretches of raw/X, skipping large gaps in the source."""
    m = atlas["raw/X"]
    require(m.attrs["encoding-type"] == "csr_matrix", "Expected raw/X in CSR form.")
    require(m.attrs["shape"][1] == N_GENES, "Unexpected raw gene count.")
    require(np.all(np.diff(rows) > 0), "Selected row indices must be strictly increasing.")
    for region in np.split(rows, np.flatnonzero(np.diff(rows) > 1024) + 1):
        for start in range(int(region[0]), int(region[-1]) + 1, 7000):
            stop = min(int(region[-1]) + 1, start + 7000)
            i, j = np.searchsorted(region, (start, stop))
            if i == j:
                continue
            ptr = m["indptr"][start:stop + 1]
            span = slice(ptr[0], ptr[-1])
            matrix = sparse.csr_matrix(
                (m["data"][span], m["indices"][span], ptr - ptr[0]),
                shape=(stop - start, N_GENES)
            )[region[i:j] - start]
            data = matrix.data
            require(np.isfinite(data).all() and (data >= 0).all()
                    and (data < 2**31).all() and (data == np.floor(data)).all(),
                    "Raw counts must be nonnegative integers.")
            matrix.check_format(full_check=True)
            require((matrix.sum(axis=1, dtype=np.int64).A1 > 0).all(), "Empty library.")
            yield matrix.astype(np.int32, copy=False)


def prepare(source, out):
    """Check the pinned atlas and write only the files needed by the scorer."""
    if out.exists():
        raise FileExistsError(f"Choose a new output directory: {out}")
    require(source.stat().st_size == BYTES, "Use the specified H5AD version and size.")
    with h5py.File(source, "r") as atlas:
        cells = select_rows(atlas)
        genes = gene_names(atlas)
        chunks = list(blocks(atlas, cells["original_row"].to_numpy()))
    x = sparse.vstack(chunks, format="csr")
    del chunks
    require(x.shape == (N_CELLS, N_GENES) and x.nnz == N_VALUES,
            "Unexpected number of cells, genes or stored entries.")
    x.sum_duplicates()
    x.sort_indices()
    out.mkdir(parents=True, exist_ok=False)
    sparse.save_npz(out / "counts.npz", x, compressed=False)
    cells.to_csv(out / "cells.csv", index=False)
    (out / "genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
    print(f"Prepared {x.shape[0]:,} cells, {x.shape[1]:,} genes, {x.nnz:,} stored counts.")
    print("Run score.py with --cohort lung2 and --dry-run to check eligibility.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.h5ad, args.out)
