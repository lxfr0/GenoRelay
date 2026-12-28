"""Every lung number that depends on the myeloid-to-Treg tables, old labels against corrected labels."""
import sys, warnings
sys.path.insert(0, "/home/user/work/genorelay/src"); warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, genorelay as gr
from scipy.stats import spearmanr
from genorelay.reference import matched_references, close_references, matched_placement
A = "/mnt/project-files/analyses/"
SETS = {"old": dict(gr_=A + "genorelay_ctla4_external_2026-12-26/out/routes.csv.gz", cc=A + "genorelay_cellchat_comparison_2026-12-26/out/routes.csv.gz",
                    allr=A + "genorelay_ctla4_external_2026-12-26/out/all_routes.csv"),
        "new": dict(gr_="/home/user/pdc_fix/out_ext/routes.csv.gz", cc="/home/user/pdc_fix/out_cellchat/routes.csv.gz", allr="/home/user/pdc_fix/out_ext/all_routes.csv")}
PANEL6 = ["CD86_CTLA4", "CD80_CTLA4", "APP_CD74", "SPP1_CD44", "CD274_PDCD1", "NECTIN2_TIGIT"]
out = {}
for tag, S in SETS.items():
    o = {}
    g = gr.add_placement(gr.load_routes(S["gr_"]), column="placement"); g["route"] = gr.route_key(g)
    c = pd.read_csv(S["cc"]); c["route"] = c.ligand_complex.astype(str) + "_" + c.receptor_complex.astype(str)
    nd = g.patient.nunique(); det = g.groupby("route").patient.nunique(); panel = sorted(det[det >= np.ceil(0.10 * nd)].index)
    o["route rows"] = len(g); o["eligible routes"] = len(panel)
    # tied block at the ceiling
    med_raw = g[g.route.isin(panel)].groupby("route").specificity_rank.median()
    o["routes with median raw score exactly 1.0"] = int((med_raw == 1.0).sum())
    # routes detected in every donor and their positions
    allr = pd.read_csv(S["allr"]).set_index("route")
    every = allr.index[allr.k == nd]
    o["routes detected in every donor"] = len(every)
    o["  their positions, best to worst"] = f"{int(allr.loc[every, 'spec_pos'].min())} to {int(allr.loc[every, 'spec_pos'].max())}"
    o["  list"] = ", ".join(f"{r} {int(allr.loc[r, 'spec_pos'])}" for r in allr.loc[every].sort_values("spec_pos").index)
    o["Spearman recurrence vs placement (count, median)"] = round(spearmanr(allr.k, allr.med).correlation, 3)
    # tool-to-tool table (Section 3.7)
    cs = c[c.route.isin(panel)].groupby("route").agg(sig=("cellchat_pvals", lambda s: int((s <= 0.05).sum())), n=("patient", "nunique"),
                                                     mean_prob=("lr_probs", "mean"), med_prob=("lr_probs", "median")).reindex(panel)
    cs["pos_sig"] = cs.sort_values(["sig", "mean_prob"], ascending=[False, False]).assign(p=lambda d: np.arange(1, len(d) + 1))["p"]
    cs["pos_str"] = cs.mean_prob.rank(ascending=False, method="first")
    j = cs.join(allr[["k", "med", "spec_pos", "recur_pos"]])
    if tag == "old":
        sv = pd.read_csv(A + "genorelay_cellchat_comparison_2026-12-26/cellchat_vs_genorelay.csv").set_index("route").reindex(j.index)
        o["(check) tool table reproduces the saved one"] = f"significance positions equal {bool((sv.cellchat_pos_significance == j.pos_sig).all())}, strength positions equal {bool((sv.cellchat_pos_strength == j.pos_str).all())}"
    for a, b, name in (("spec_pos", "pos_sig", "GenoRelay vs CellChat significance"), ("spec_pos", "pos_str", "GenoRelay vs CellChat strength"),
                       ("spec_pos", "recur_pos", "GenoRelay vs recurrence"), ("pos_sig", "pos_str", "CellChat significance vs strength")):
        r, p = spearmanr(j[a], j[b]); o["Spearman " + name] = f"{r:.3f} (P {p:.2g})"
    for r in ("CD86_CTLA4", "CD80_CTLA4", "NECTIN2_TIGIT", "SPP1_CD44", "APP_CD74"):
        o[f"positions {r} (recurrence / CC strength / CC significance / GenoRelay)"] = f"{int(j.loc[r, 'recur_pos'])} / {int(j.loc[r, 'pos_str'])} / {int(j.loc[r, 'pos_sig'])} / {int(j.loc[r, 'spec_pos'])}"
    o["routes CellChat calls significant in at least half of detecting donors"] = int((cs.sig / cs.n >= 0.5).sum())
    # cross-cohort ranges (Section 3.8)
    pos = {}
    for coh, gs in g.groupby("cohort"):
        sub = sorted(set(gs.route) & set(panel)); k = len(sub); cc_ = c[c.cohort.eq(coh)]
        gm = gs.groupby("route").placement.median().reindex(sub)
        sg = cc_.assign(t=cc_.cellchat_pvals <= 0.05).groupby("route").t.sum().reindex(sub).fillna(0)
        pr = cc_.groupby("route").lr_probs.mean().reindex(sub).fillna(0)
        pos[coh] = pd.DataFrame({"gr": gm.rank(method="average") / k, "cc_sig": sg.rank(ascending=False, method="average") / k,
                                 "cc_prob": pr.rank(ascending=False, method="average") / k})
    shared = sorted(set.intersection(*[set(d.index) for d in pos.values()]))
    rng = pd.DataFrame({m: pd.concat([pos[cq][m].reindex(shared) for cq in pos], axis=1).pipe(lambda d: d.max(1) - d.min(1)) for m in ("gr", "cc_sig", "cc_prob")})
    o["routes in all five cohorts"] = len(shared)
    o["mean cross-cohort range, all shared (GenoRelay / CC significance / CC strength)"] = " / ".join(f"{rng[m].mean():.3f}" for m in rng)
    if tag == "old":
        sv = pd.read_csv(A + "genorelay_stability_coverage_2026-12-26/cross_cohort_ranges.csv").set_index("route")
        o["(check) saved range table means"] = " / ".join(f"{sv[m].mean():.3f}" for m in ("gr", "cc_sig", "cc_prob")) + f" over {len(sv)} routes"
    gmed = g[g.route.isin(shared)].groupby("route").placement.median()
    top_g = gmed.nsmallest(8).index
    o["  top eight by GenoRelay"] = " / ".join(f"{rng.loc[top_g, m].mean():.3f}" for m in rng)
    top_s = j.loc[shared].sort_values("pos_sig").index[:8]; top_p = j.loc[shared].sort_values("pos_str").index[:8]
    o["  top eight by CellChat significance"] = " / ".join(f"{rng.loc[top_s, m].mean():.3f}" for m in rng)
    o["  top eight by CellChat strength"] = " / ".join(f"{rng.loc[top_p, m].mean():.3f}" for m in rng)
    # close-reference sensitivity, myeloid-to-Treg, two panels
    def strict(excl):
        both = q = a_s = b_s = 0
        for pid, b in g.groupby("patient"):
            if not {"CD86_CTLA4", "APP_CD74"} <= set(b.route): continue
            both += 1; ok = True; sup = {}
            for r in ("CD86_CTLA4", "APP_CD74"):
                ex = set(excl) - {r}
                refs = matched_references(b, r, exclude=ex)
                if close_references(b, r, refs) < 5: ok = False
                mp, _ = matched_placement(b, r, exclude=ex); sup[r] = (mp <= 0.20)
            if ok: q += 1; a_s += int(sup["CD86_CTLA4"]); b_s += int(sup["APP_CD74"])
        return f"{both} detect both; {q} have five or more close references for both; CD86_CTLA4 supported {a_s}/{q}, APP_CD74 {b_s}/{q}"
    o["close-reference check, original six-route panel"] = strict(PANEL6)
    o["close-reference check, two-route panel"] = strict(["CD86_CTLA4", "APP_CD74"])
    out[tag] = o
T = pd.DataFrame(out); T["changed"] = np.where(T.old.astype(str) == T.new.astype(str), "", "CHANGED")
pd.set_option("display.width", 320); pd.set_option("display.max_colwidth", 150); pd.set_option("display.max_rows", 200)
T.to_csv("old_vs_new.csv")
for k, r in T.iterrows():
    print(f"\n{k}  {r.changed}\n   old: {r.old}\n   new: {r.new}")
