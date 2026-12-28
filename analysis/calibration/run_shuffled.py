"""Calibration run: identical to run_ext.py except compartment labels are shuffled within each donor.

Follows the myeloid direction plan, timestamped 2026-12-26T07:18:56Z, exactly.
usage: python3 run_ext.py OUTDIR [max_seconds]
"""
import sys, os, time, warnings
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, liana as li

OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
MAXSEC = float(sys.argv[2]) if len(sys.argv) > 2 else 1e9
TARGET, MINC, SEED, THR, NPERM = 10_000, 10, 1337, 0.10, 100

STAGED = "/mnt/user-data/uploads/LungProject/results/benchmarks/luad_multicohort_v1"
COHORTS = ["He_CRA001963", "Lambrechts_EMTAB6149", "Laughney_GSE123902", "Wu_GSE148071"]

MYE_STAGED = {'Macrophage','Macrophage alveolar','Monocyte','DC mature','cDC1','cDC2','pDC',
              'Neutrophil','Neutrophils'}
MAP_STAGED = {'Stromal':'Stromal','T cell CD4':'T','T cell CD8':'T','T cell regulatory':'Treg',
              'NK cell':'NK','B cell':'B_plasma','Plasma cell':'B_plasma','Mast cell':'Mast',
              'Endothelial cell':'Endothelial','Tumor cells':'Epithelial',
              'Alveolar cell type 1':'Epithelial','Alveolar cell type 2':'Epithelial',
              'Ciliated':'Epithelial','Club':'Epithelial','transitional club/AT2':'Epithelial'}

MYE_CXG = {'macrophage','lung macrophage','CD14-positive monocyte',
           'CD14-positive, CD16-positive monocyte','conventional dendritic cell',
           'CD141-positive myeloid dendritic cell','cycling mononuclear phagocyte','neutrophil'}
TREG_CXG = 'CD4-positive, CD25-positive, alpha-beta regulatory T cell'
MAP_CXG = {'fibroblast of lung':'Stromal','lung pericyte':'Stromal',
           'CD4-positive, alpha-beta T cell':'T','CD8-positive, alpha-beta T cell':'T',
           'CD8-positive, alpha-beta cytotoxic T cell':'T','gamma-delta T cell':'T',
           'activated CD4-positive, alpha-beta T cell, human':'T',
           'naive thymus-derived CD4-positive, alpha-beta T cell':'T',
           'naive thymus-derived CD8-positive, alpha-beta T cell':'T',
           'natural killer cell':'NK','B cell':'B_plasma','CD38-positive naive B cell':'B_plasma',
           'plasma cell':'B_plasma','plasmacytoid dendritic cell':'B_plasma','mast cell':'Mast',
           'endothelial cell':'Endothelial','epithelial cell of lung':'Epithelial'}


def compartments(labels, cohort):
    if cohort == 'Histologic_LUAD_CXG':
        return labels.map(lambda v: 'Myeloid' if v in MYE_CXG else
                          ('Treg' if v == TREG_CXG else MAP_CXG.get(v, 'Other')))
    return labels.map(lambda v: 'Myeloid' if v in MYE_STAGED else MAP_STAGED.get(v, 'Other'))


def prepare(adata):
    """Collapse duplicate gene symbols, scale to 10k, log1p."""
    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    genes = pd.Index(adata.var_names)
    if genes.has_duplicates:
        codes, uniq = pd.factorize(genes)
        collapse = sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)),
                                 shape=(len(codes), len(uniq)))
        X = X @ collapse
        genes = pd.Index(uniq)
    totals = np.asarray(X.sum(axis=1)).ravel(); totals[totals == 0] = 1.0
    X = (sp.diags(TARGET / totals) @ X).log1p()
    out = ad.AnnData(X=sp.csr_matrix(X), obs=adata.obs.copy())
    out.var_names = genes
    return out


def load(cohort):
    if cohort == 'Histologic_LUAD_CXG':
        a = ad.read_h5ad('/home/user/dl_cxg/cxg_luad.h5ad')
        a.obs['label'] = a.obs['cell_type'].astype(str)
        a.var_names = pd.Index(a.var['feature_name'].astype(str))
    else:
        a = ad.read_h5ad(f"{STAGED}/{cohort}/counts.h5ad")
        a.obs['label'] = a.obs['cell_type_major'].astype(str)
    a.obs['comp'] = compartments(a.obs['label'], cohort)
    return a


started = time.time()
frames, meta = [], []
for cohort in COHORTS + ['Histologic_LUAD_CXG']:
    a = load(cohort)
    counts = a.obs.groupby(['donor_id', 'comp'], observed=True).size().unstack(fill_value=0)
    for col in ('Myeloid', 'Treg'):
        if col not in counts:
            counts[col] = 0
    eligible = sorted(counts.index[(counts['Myeloid'] >= MINC) & (counts['Treg'] >= MINC)])
    print(f"{cohort}: {a.n_obs:,} cells, {len(eligible)} eligible donors", flush=True)
    for donor in eligible:
        if time.time() - started > MAXSEC:
            print("time limit reached", flush=True); break
        t0 = time.time()
        sub = a[(a.obs.donor_id == donor) & (a.obs.comp != 'Other')].to_memory() \
            if a.isbacked else a[(a.obs.donor_id == donor) & (a.obs.comp != 'Other')].copy()
        keep = sub.obs.comp.value_counts()
        keep = keep[keep >= MINC].index
        sub = sub[sub.obs.comp.isin(keep)].copy()
        if 'Myeloid' not in set(sub.obs.comp) or 'Treg' not in set(sub.obs.comp):
            continue
        # THE ONLY CHANGE: destroy the compartment assignment within this donor,
        # preserving every group size exactly.
        rng = np.random.default_rng(2026)
        sub.obs['comp'] = rng.permutation(sub.obs['comp'].to_numpy())
        nd = prepare(sub)
        res = li.mt.rank_aggregate(nd, groupby='comp', resource_name='consensus', expr_prop=THR,
                                   min_cells=MINC, aggregate_method='rra', n_perms=NPERM, seed=SEED,
                                   n_jobs=1, use_raw=False, inplace=False, verbose=False)
        r = pd.DataFrame(res)
        r = r[r.source.eq('Myeloid') & r.target.eq('Treg')].copy()
        r['patient'] = f"{cohort}|{donor}"; r['cohort'] = cohort
        frames.append(r)
        meta.append({'patient': f"{cohort}|{donor}", 'cohort': cohort,
                     'n_myeloid': int(counts.loc[donor, 'Myeloid']),
                     'n_treg': int(counts.loc[donor, 'Treg']),
                     'n_routes': len(r), 'seconds': round(time.time() - t0, 1)})
        print(f"  {donor}: {len(r)} routes, {time.time()-t0:.1f}s", flush=True)
    del a

R = pd.concat(frames, ignore_index=True)
R.to_csv(f"{OUT}/routes.csv.gz", index=False)
pd.DataFrame(meta).to_csv(f"{OUT}/donors.csv", index=False)
print(f"\nWROTE {len(R):,} route rows for {R.patient.nunique()} donors to {OUT}")
