"""Per-donor LIANA+ scoring for the two external validation plans.

Purpose  Score every eligible donor on its own, exactly as the lung analyses did, and write the
         myeloid-to-Treg rows with `patient` and `study` columns for analyse.py.
Inputs   --cohort  breast | lung2 | lung_histologic (the last is the already-analysed cohort, for tests)
         --data    breast, lung_histologic: a CELLxGENE .h5ad;  lung2: folder with counts.npz,
                   cells.csv and genes.txt
         --mode    real | shuffled | cellchat        --no-pdc   drop plasmacytoid DCs from myeloid
         --donors  optional comma-separated subset   --dry-run  labels and eligibility only
         --drop-prep  lung2 only: remove cells from sorted or CD2-enriched preparations (secondary 7)
Outputs  routes.csv.gz and donors.csv in --out.
"""
import argparse, os, sys, time, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, scipy.sparse as sp, h5py, anndata as ad
from anndata.io import read_elem, sparse_dataset

TARGET, MINC, SEED, THR, NPERM, SHUFFLE_SEED = 10_000, 10, 1337, 0.10, 100, 2026

BREAST = {"Myeloid": ["macrophage", "cycling macrophage", "conventional dendritic cell", "myeloid dendritic cell", "plasmacytoid dendritic cell"],
          "T": ["CD4-positive helper T cell", "T follicular helper cell", "effector memory CD4-positive, alpha-beta T cell",
                "effector memory CD8-positive, alpha-beta T cell", "exhausted T cell", "naive T cell", "cycling T cell",
                "CD8-positive, alpha-beta regulatory T cell"],
          "NK": ["natural killer cell"], "B_plasma": ["memory B cell", "IgG plasma cell"], "Mast": ["mast cell"],
          "Endothelial": ["endothelial cell", "capillary endothelial cell", "endothelial cell of artery", "endothelial cell of vascular tree", "vein endothelial cell"],
          "Epithelial": ["malignant cell"],
          "Stromal": ["fibroblast", "myofibroblast cell", "pericyte", "vascular associated smooth muscle cell", "cycling stromal cell"]}
HISTO_MYE = {"macrophage", "lung macrophage", "CD14-positive monocyte", "CD14-positive, CD16-positive monocyte", "conventional dendritic cell",
             "CD141-positive myeloid dendritic cell", "cycling mononuclear phagocyte", "neutrophil", "plasmacytoid dendritic cell"}
HISTO_MAP = {"fibroblast of lung": "Stromal", "lung pericyte": "Stromal", "CD4-positive, alpha-beta T cell": "T", "CD8-positive, alpha-beta T cell": "T",
             "CD8-positive, alpha-beta cytotoxic T cell": "T", "gamma-delta T cell": "T", "activated CD4-positive, alpha-beta T cell, human": "T",
             "naive thymus-derived CD4-positive, alpha-beta T cell": "T", "naive thymus-derived CD8-positive, alpha-beta T cell": "T",
             "natural killer cell": "NK", "B cell": "B_plasma", "CD38-positive naive B cell": "B_plasma", "plasma cell": "B_plasma", "mast cell": "Mast",
             "endothelial cell": "Endothelial", "epithelial cell of lung": "Epithelial"}
PDC = {"plasmacytoid dendritic cell", "pDC"}


def labels_breast(obs, no_pdc):
    inv = {v: k for k, vs in BREAST.items() for v in vs}
    comp = obs.cell_type.astype(str).map(inv).fillna("Other")
    comp[obs.author_cell_type.astype(str).eq("CD4_Treg")] = "Treg"
    if no_pdc: comp[obs.cell_type.astype(str).isin(PDC)] = "Other"
    return comp, obs.donor_id.astype(str), obs.batch.astype(str)


def labels_histologic(obs, no_pdc):
    ct = obs.cell_type.astype(str)
    comp = ct.map(lambda v: "Myeloid" if v in HISTO_MYE else ("Treg" if v == "CD4-positive, CD25-positive, alpha-beta regulatory T cell" else HISTO_MAP.get(v, "Other")))
    if no_pdc: comp[ct.isin(PDC)] = "Other"
    return comp, obs.donor_id.astype(str), pd.Series("Histologic_LUAD_CXG", index=obs.index)


class CxgSource:
    """A CELLxGENE h5ad read from disk row by row. Counts come from raw/X when present, else X."""
    def __init__(self, path, labeller, no_pdc):
        self.f = h5py.File(path, "r"); o = self.f["obs"]
        cols = [c for c in ("cell_type", "author_cell_type", "donor_id", "batch") if c in o]
        obs = pd.DataFrame({c: np.asarray(read_elem(o[c])).astype(str) for c in cols})
        self.comp, self.donor, self.study = labeller(obs, no_pdc)
        grp = self.f["raw"] if "raw" in self.f else self.f
        self.X = sparse_dataset(grp["X"]); var = grp["var"]
        self.genes = pd.Index(np.asarray(read_elem(var["feature_name"])).astype(str))
    def counts(self, rows):
        return sp.csr_matrix(self.X[np.sort(rows)]), np.sort(rows)


class NpzSource:
    """The saved two-study lung extraction: counts.npz, cells.csv, genes.txt."""
    def __init__(self, folder, no_pdc, drop_prep=False):
        cells = pd.read_csv(os.path.join(folder, "cells.csv"))
        self.comp = cells.group.astype(str).copy(); self.comp[cells.label.astype(str).eq("T cell regulatory")] = "Treg"
        if no_pdc: self.comp[cells.label.astype(str).isin(PDC)] = "Other"
        if drop_prep: self.comp[cells.dataset.astype(str).str.contains(r"(?:_sort|_CD2)$")] = "Other"
        self.donor, self.study = cells.donor.astype(str), cells.cohort.astype(str)
        self.folder, self._M = folder, None
        self.genes = pd.Index([g.strip() for g in open(os.path.join(folder, "genes.txt"))])
    def counts(self, rows):
        if self._M is None: self._M = sp.load_npz(os.path.join(self.folder, "counts.npz")).tocsr()
        return self._M[np.sort(rows)], np.sort(rows)


def prepare(X, genes, comp):
    """Sum duplicate symbols, scale to 10,000 per cell, log1p. Identical to the lung runs."""
    X = sp.csr_matrix(X).astype(np.float64)
    if genes.has_duplicates:
        codes, uniq = pd.factorize(genes)
        X = X @ sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(uniq))); genes = pd.Index(uniq)
    tot = np.asarray(X.sum(axis=1)).ravel(); tot[tot == 0] = 1.0
    X = (sp.diags(TARGET / tot) @ X).log1p()
    a = ad.AnnData(X=sp.csr_matrix(X), obs=pd.DataFrame({"comp": comp.to_numpy()}, index=[str(i) for i in range(X.shape[0])])); a.var_names = genes
    return a


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["breast", "lung2", "lung_histologic"]); ap.add_argument("--data", required=True)
    ap.add_argument("--mode", default="real", choices=["real", "shuffled", "cellchat"]); ap.add_argument("--out", required=True)
    ap.add_argument("--donors", default=""); ap.add_argument("--no-pdc", action="store_true"); ap.add_argument("--dry-run", action="store_true"); ap.add_argument("--drop-prep", action="store_true")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    src = NpzSource(a.data, a.no_pdc, a.drop_prep) if a.cohort == "lung2" else CxgSource(a.data, labels_breast if a.cohort == "breast" else labels_histologic, a.no_pdc)
    comp, donor, study = src.comp.reset_index(drop=True), src.donor.reset_index(drop=True), src.study.reset_index(drop=True)
    cnt = pd.crosstab(donor, comp)
    for c in ("Myeloid", "Treg"):
        if c not in cnt: cnt[c] = 0
    elig = sorted(cnt.index[(cnt.Myeloid >= MINC) & (cnt.Treg >= MINC)]); st = study.groupby(donor).first()
    print(f"{len(comp):,} cells, {donor.nunique()} donors, {len(elig)} eligible"); print(st[elig].value_counts().sort_index().to_string())
    cnt.assign(study=st, eligible=cnt.index.isin(elig)).to_csv(f"{a.out}/donor_cells.csv")
    if a.dry_run: return
    import liana as li
    if a.donors: elig = [d for d in elig if d in set(a.donors.split(","))]
    frames, meta = [], []
    for d in elig:
        done = f"{a.out}/part_{d}.csv.gz"
        if os.path.exists(done): frames.append(pd.read_csv(done)); continue
        t0 = time.time(); rows = np.flatnonzero((donor == d).to_numpy() & (comp != "Other").to_numpy())
        keep = comp[rows].value_counts(); keep = set(keep[keep >= MINC].index); rows = rows[comp[rows].isin(keep).to_numpy()]
        X, rows = src.counts(rows); lab = comp[rows].reset_index(drop=True)
        if a.mode == "shuffled": lab = pd.Series(np.random.default_rng(SHUFFLE_SEED).permutation(lab.to_numpy()))
        nd = prepare(X, src.genes, lab)
        kw = dict(groupby="comp", resource_name="consensus", expr_prop=THR, min_cells=MINC, n_perms=NPERM, seed=SEED, n_jobs=1, use_raw=False, inplace=False, verbose=False)
        res = li.mt.cellchat(nd, **kw) if a.mode == "cellchat" else li.mt.rank_aggregate(nd, aggregate_method="rra", **kw)
        r = pd.DataFrame(res); r = r[r.source.eq("Myeloid") & r.target.eq("Treg")].copy()
        r["patient"] = f"{st[d]}|{d}"; r["study"] = st[d]; r.to_csv(done, index=False); frames.append(pd.read_csv(done))  # read back so the table is the same whether or not a donor was cached
        meta.append({"patient": f"{st[d]}|{d}", "study": st[d], "n_myeloid": int(cnt.loc[d, "Myeloid"]), "n_treg": int(cnt.loc[d, "Treg"]), "n_routes": len(r), "seconds": round(time.time() - t0, 1)})
        print(f"  {d}: {len(r)} routes, {time.time()-t0:.1f}s", flush=True)
    pd.concat(frames, ignore_index=True).to_csv(f"{a.out}/routes.csv.gz", index=False); pd.DataFrame(meta).to_csv(f"{a.out}/donors.csv", index=False)
    print(f"WROTE {sum(len(f) for f in frames):,} rows for {len(frames)} donors")


if __name__ == "__main__":
    main()
