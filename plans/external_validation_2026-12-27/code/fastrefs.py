"""A vectorised equivalent of matched_references, checked against the package."""
import numpy as np, pandas as pd
from genorelay.reference import MATCH_COLUMNS, MatchScales, _genes, matched_references

W = MatchScales().as_array()
COLS = list(MATCH_COLUMNS)

def prepare(block):
    """Per-patient arrays: gene-overlap matrix and scaled coordinates."""
    routes = block["route"].to_numpy()
    genes = [_genes(r) for _, r in block[["ligand", "receptor"]].iterrows()]
    vocab = sorted(set().union(*genes)) if genes else []
    idx = {g: i for i, g in enumerate(vocab)}
    M = np.zeros((len(routes), len(vocab)), bool)
    for i, gs in enumerate(genes):
        for g in gs:
            M[i, idx[g]] = True
    xy = block[COLS].to_numpy(float) / W
    score = block["specificity_rank"].to_numpy(float)
    return routes, M, xy, score

def refs_for(i, routes, M, xy, n):
    """Indices of the n nearest references for row i, matching the package exactly."""
    shares = M @ M[i]
    ok = (~shares.astype(bool))
    ok[i] = False
    if not ok.any():
        return np.array([], int)
    cand = np.flatnonzero(ok)
    d = np.sqrt(((xy[cand] - xy[i]) ** 2).sum(axis=1))
    order = np.argsort(d, kind="stable")      # mergesort, same as the package
    return cand[order[:n]]

def check(L, n=20, trials=40, seed=7):
    rng = np.random.default_rng(seed)
    pats = L["patient"].unique()
    bad = 0
    for _ in range(trials):
        pid = rng.choice(pats)
        block = L[L["patient"].eq(pid)].reset_index(drop=True)
        routes, M, xy, score = prepare(block)
        r = rng.choice(routes)
        i = int(np.flatnonzero(routes == r)[0])
        mine = set(routes[refs_for(i, routes, M, xy, n)])
        theirs = set(matched_references(block, r, n_references=n)["route"])
        if mine != theirs:
            bad += 1
            if bad < 3:
                print("  MISMATCH", pid, r, len(mine ^ theirs))
    return bad
