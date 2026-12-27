"""Analysis for the two external validation plans (breast, six studies; lung, two studies).

Purpose  Compute every endpoint named in PLAN_breast and PLAN_lung from a per-donor route table.
Inputs   --routes     LIANA+ rank_aggregate rows for one direction, with columns `patient`, `study`
         --plan       breast | lung
         --primary    comma-separated studies in the primary analysis (default: all in the table)
         --shuffled   optional route table from the shuffled-label rerun
         --cellchat   optional CellChat route table for the same donors
         --boot       bootstrap replicates (plan: 2000)   --draws  random-reference draws (plan: 200)
Outputs  A text report on stdout and CSV tables in --out.
Nothing here reads expression data. Scores are taken as given.
"""
import argparse, sys, os, warnings
from math import comb
import numpy as np, pandas as pd
from scipy.stats import rankdata, spearmanr, beta
import genorelay as gr
import fastrefs
warnings.filterwarnings("ignore")

PANEL = ["CD86_CTLA4", "CD80_CTLA4", "APP_CD74", "SPP1_CD44", "CD274_PDCD1", "NECTIN2_TIGIT"]
SEED, FLOOR, MIN_ORDERABLE, NREF, MINREF, CUT = 20261227, 0.10, 30, 20, 5, 0.20


# ---------------------------------------------------------------- loading
def load(path):
    L = gr.add_placement(gr.io.prepare_routes(pd.read_csv(path)))
    L = L.rename(columns={"specificity_rank_placement": "placement"})
    if "study" not in L.columns and "cohort" in L.columns:
        L = L.rename(columns={"cohort": "study"})
    return L


class Grid:
    """Dense donors x routes arrays of each score, NaN where the donor does not detect the route."""
    def __init__(self, L, scores=("specificity_rank", "placement")):
        self.pats = sorted(L.patient.unique()); self.routes = sorted(L.route.unique())
        self.pi = {p: i for i, p in enumerate(self.pats)}; self.ri = {r: i for i, r in enumerate(self.routes)}
        self.rows, self.cols = L.patient.map(self.pi).to_numpy(), L.route.map(self.ri).to_numpy()
        self.A = {}
        for s in scores: self.add(s, L[s].to_numpy(float))
        self.det = ~np.isnan(self.A["specificity_rank"])
        st = L.drop_duplicates("patient").set_index("patient").study
        self.study = np.array([st[p] for p in self.pats])
    def add(self, name, values):
        a = np.full((len(self.pats), len(self.routes)), np.nan); a[self.rows, self.cols] = values; self.A[name] = a
    def groups(self, studies):
        return [np.flatnonzero(self.study == s) for s in studies]


def positions(v):
    r = rankdata(v, method="average"); return (r - 1) / (len(v) - 1)


def between_study(G, groups, a, b, floor=FLOOR, orderable=True, need_both=False):
    """Mean between-study range of score a and of score b over the same routes. None if not evaluable."""
    allp = np.concatenate(groups)
    elig = G.det[allp].sum(0) >= floor * len(allp)
    ok = elig & np.all([G.det[g].any(0) for g in groups], axis=0)
    med = {k: np.vstack([np.nanmedian(G.A[k][g], axis=0) for g in groups]) for k in (a, b)}
    if need_both:
        for k in (a, b): ok &= ~np.isnan(med[k]).any(0)
    if orderable:
        ok &= np.nanmedian(G.A["specificity_rank"][allp], axis=0) < 1.0
        if ok.sum() < MIN_ORDERABLE: return None
    elif ok.sum() < MIN_ORDERABLE: return None
    out = {"n_routes": int(ok.sum())}
    for k in (a, b):
        P = np.vstack([positions(med[k][i][ok]) for i in range(len(groups))])
        out[k] = float((P.max(0) - P.min(0)).mean())
    out["D"] = out[a] - out[b]
    return out


def bootstrap(G, groups, a, b, reps, rng, per_rep=None, **kw):
    d, bad = [], 0
    for i in range(reps):
        if per_rep: per_rep(i)
        o = between_study(G, [g[rng.integers(0, len(g), len(g))] for g in groups], a, b, **kw)
        if o is None: bad += 1
        else: d.append(o["D"])
    lo, hi = (np.percentile(d, [2.5, 97.5]) if d else (np.nan, np.nan))
    return float(lo), float(hi), bad


def verdict(lo, hi, bad, reps):
    if bad > 0.05 * reps: return "INTERVAL NOT INTERPRETABLE"
    return "SUPPORTED" if hi < 0 else ("CONTRADICTED" if lo > 0 else "INCONCLUSIVE")


def report_D(G, studies, a, b, reps, seed, label, rule=False, **kw):
    groups = G.groups(studies); o = between_study(G, groups, a, b, **kw)
    if o is None:
        print(f"  {label}: NOT EVALUABLE (fewer than {MIN_ORDERABLE} routes)"); return None
    lo, hi, bad = bootstrap(G, groups, a, b, reps, np.random.default_rng(seed), **kw)
    v = f" | {verdict(lo, hi, bad, reps)}" if rule else ""
    print(f"  {label}: {o['n_routes']} routes | {a} {o[a]:.4f} vs {b} {o[b]:.4f} | D = {o['D']:+.4f}, "
          f"95% interval {lo:+.4f} to {hi:+.4f} ({bad} invalid of {reps}){v}")
    return {"label": label, **o, "lo": lo, "hi": hi, "invalid": bad}


# ---------------------------------------------------------------- reference-based scores
def reference_scores(L, G, draws, seed=SEED):
    """Continuous matched placement and `draws` random-reference placements for every route-donor pair.
    Every route scored the same way: gene-disjoint references, no panel exclusion, >= MINREF or missing."""
    matched = np.full(len(L), np.nan); rand = np.full((draws, len(L)), np.nan); close = np.full(len(L), np.nan)
    rngs = [np.random.default_rng(seed + d) for d in range(draws)]
    Lr = L.reset_index(drop=True); lim = 1.0
    for pid, block in Lr.groupby("patient", sort=False):
        ix = block.index.to_numpy(); b = block.reset_index(drop=True)
        routes, M, xy, score = fastrefs.prepare(b)
        for i in range(len(routes)):
            t = score[i]; mi = fastrefs.refs_for(i, routes, M, xy, NREF)
            if len(mi) < MINREF: continue
            s = score[mi]; matched[ix[i]] = ((s < t).sum() + 0.5 * (s == t).sum()) / len(s)
            close[ix[i]] = int((np.abs(xy[mi] - xy[i]) <= lim).all(axis=1).sum())
            shares = (M @ M[i]).astype(bool); shares[i] = True; cand = np.flatnonzero(~shares); k = len(mi)
            for d in range(draws):
                q = rngs[d].choice(cand, k, replace=False); s = score[q]
                rand[d, ix[i]] = ((s < t).sum() + 0.5 * (s == t).sum()) / k
    return matched, rand, close


# ---------------------------------------------------------------- shortlists
def inclusion(v, k):
    """Probability that each route enters the top k under uniform tie-breaking (lower is better)."""
    order = np.sort(v); cut = order[k - 1]; p = (v < cut).astype(float)
    tied = v == cut; p[tied] = (k - (v < cut).sum()) / tied.sum()
    return p, int(tied.sum())


def shortlist(G, studies, score, ks=(5, 10, 20)):
    groups = G.groups(studies); allp = np.concatenate(groups)
    ok = (G.det[allp].sum(0) >= FLOOR * len(allp)) & np.all([G.det[g].any(0) for g in groups], axis=0)
    med = [np.nanmedian(G.A[score][g], axis=0)[ok] for g in groups]; out = {}
    for k in ks:
        inc = [inclusion(m, k) for m in med]
        ov = [float((inc[i][0] * inc[j][0]).sum()) / k for i in range(len(inc)) for j in range(i + 1, len(inc))]
        out[k] = (float(np.mean(ov)), max(t for _, t in inc))
    return out


# ---------------------------------------------------------------- single-route endpoints
def binom_upper(k, n, p=0.05):
    return sum(comb(n, i) * p**i * (1 - p)**(n - i) for i in range(k, n + 1))


def exact_ci(k, n, level=0.95):
    a = (1 - level) / 2
    return (0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1)), 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k)))


def top5_endpoint(L, route, n_eligible, name):
    s = L[L.route.eq(route)]; n = s.patient.nunique(); k = int((s.placement <= 0.05).sum())
    print(f"\n{name}: {route}\n  eligible donors {n_eligible} | detecting {n} | in the top 5%: {k}")
    if n == 0: print("  VERDICT BY RULE: INCONCLUSIVE (not detected)"); return k, n
    p = binom_upper(k, n); lo, hi = exact_ci(k, n)
    print(f"  proportion {k/n:.3f}, exact 95% interval {lo:.3f} to {hi:.3f} | median placement {s.placement.median():.3f} | binomial P(X>={k}) = {p:.3g}")
    for st, b in s.groupby("study"):
        kk, nn = int((b.placement <= 0.05).sum()), len(b); l2, h2 = exact_ci(kk, nn)
        print(f"    {st}: {kk} of {nn} ({l2:.2f} to {h2:.2f})")
    v = "INCONCLUSIVE" if n < n_eligible / 2 else ("REPEATS" if p < 0.05 else "DOES NOT REPEAT")
    print(f"  VERDICT BY RULE: {v}")
    if v == "REPEATS": print("  size: " + ("comparable to the original (lower limit above 0.5)" if lo > 0.5 else "meets the rule at a lower rate than the original"))
    return k, n


def paired(L, a, b):
    w = L[L.route.isin([a, b])].pivot_table(index="patient", columns="route", values="placement").dropna()
    lt, gt, eq = int((w[a] < w[b]).sum()), int((w[a] > w[b]).sum()), int((w[a] == w[b]).sum()); n = lt + gt
    print(f"\n{a} more distinctive than {b}: {lt} of {n} usable pairs ({eq} equal, dropped)")
    if n < 10: print("  NOT EVALUABLE (fewer than ten usable pairs)")
    else: print(f"  one-sided exact sign test P = {binom_upper(lt, n, 0.5):.3g}")


def recurrence(L, n_don):
    cnt = L.groupby("route").patient.nunique(); el = cnt[cnt >= FLOOR * n_don].index
    med = L[L.route.isin(el)].groupby("route").placement.median(); pos = pd.Series(positions(med.to_numpy()), index=med.index)
    hi = cnt[el][cnt[el] >= 0.90 * n_don].index; every = cnt[el][cnt[el] == n_don].index
    print(f"\nRecurrence against distinctiveness: {len(el)} eligible routes")
    if len(hi) < 5: print("  NOT EVALUABLE (fewer than five highly recurrent routes)")
    else:
        span = pos[hi].max() - pos[hi].min()
        print(f"  highly recurrent (>=90% of donors): {len(hi)} routes, positions {pos[hi].min():.3f} to {pos[hi].max():.3f}, span {span:.3f} | "
              + ("REPEATS" if span >= 0.5 else "DOES NOT REPEAT"))
    rk = pd.Series(rankdata(med.to_numpy(), method="min"), index=med.index).astype(int)
    print(f"  detected in every donor: {len(every)} routes" + (": " + ", ".join(f"{r} {rk[r]}" for r in rk[every].sort_values().index) if len(every) else ""))
    print(f"  Spearman, detection count against median placement: {spearmanr(cnt[med.index], med).correlation:+.3f}")
    for r in ("CD86_CTLA4", "APP_CD74"):
        if r in rk.index:
            print(f"  {r}: {rk[r]} of {len(rk)} by median placement; {int(rankdata(-cnt[med.index], method='min')[list(med.index).index(r)])} of {len(rk)} by detection count; detected in {cnt[r]}")
    return el


def support(L, n_don):
    d = gr.decision_table(L.rename(columns={"placement": "specificity_rank_placement"}), panel=PANEL, min_patients=1)
    cols = ["patients_detected", "patients_unknown", "patients_supported", "median_references", "median_close_references"]
    print("\nMatched support, six-route panel (panel members excluded as references):")
    for r in PANEL:
        if r not in d.index or not np.isfinite(d.loc[r].patients_detected) or d.loc[r].patients_detected == 0:
            print(f"  {r}: not detected"); continue
        x = d.loc[r]; n = int(x.patients_detected - x.patients_unknown); k = int(x.patients_supported); lo, hi = exact_ci(k, n) if n else (np.nan, np.nan)
        print(f"  {r}: supported {k} of {n} decided ({lo:.2f} to {hi:.2f}), unknown {int(x.patients_unknown)}, median close references {x.median_close_references:.1f}")
    return d


# ---------------------------------------------------------------- main
def cellphonedb(Lp, G, studies, n_don):
    """CellPhoneDB's permutation p-value, a column of the same LIANA+ run. Descriptive, no decision rule."""
    print("\n=== CellPhoneDB permutation test from the same run (descriptive)")
    g = Lp.groupby("patient").cellphone_pvals
    print(f"  share of a donor's routes with p <= 0.05, median over donors: {g.apply(lambda x: (x <= 0.05).mean()).median():.3f}"
          f" | with p = 0: {g.apply(lambda x: (x == 0).mean()).median():.3f} | distinct p values per donor, median: {g.nunique().median():.0f}")
    cnt = Lp.groupby("route").patient.nunique(); el = cnt[cnt >= FLOOR * n_don].index; E = Lp[Lp.route.isin(el)]
    sig = E.assign(s=E.cellphone_pvals <= 0.05).groupby("route").s.agg(["sum", "size"])
    print(f"  eligible routes {len(sig)}; significant in every detecting donor: {int((sig['sum'] == sig['size']).sum())}")
    for r in PANEL:
        if r in sig.index: print(f"  {r}: significant in {int(sig.loc[r, 'sum'])} of {int(sig.loc[r, 'size'])} detecting donors")
        else: print(f"  {r}: not among eligible routes")
    G.add("cpdb", -(Lp.cellphone_pvals <= 0.05).to_numpy(float))
    groups = G.groups(studies); allp = np.concatenate(groups)
    ok = (G.det[allp].sum(0) >= FLOOR * len(allp)) & np.all([G.det[g].any(0) for g in groups], axis=0)
    def rng_of(name, f):
        P = np.vstack([positions(f(G.A[name][g], axis=0)[ok]) for g in groups]); return float((P.max(0) - P.min(0)).mean())
    print(f"  between-study range, all routes analysed ({int(ok.sum())}): placement {rng_of('placement', np.nanmedian):.4f} | raw {rng_of('specificity_rank', np.nanmedian):.4f} | "
          f"CellPhoneDB share significant {rng_of('cpdb', np.nanmean):.4f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--routes", required=True); ap.add_argument("--plan", choices=["breast", "lung"], required=True)
    ap.add_argument("--primary", default=""); ap.add_argument("--shuffled", default=""); ap.add_argument("--cellchat", default="")
    ap.add_argument("--boot", type=int, default=2000); ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--eligible", type=int, default=0, help="eligible donors, if some detect no route"); ap.add_argument("--out", default="out")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    L = load(a.routes); every_study = sorted(L.study.unique())
    studies = [s for s in a.primary.split(",") if s] or every_study
    Lp = L[L.study.isin(studies)].copy(); G = Grid(Lp); n_don = a.eligible or len(G.pats)
    print(f"plan {a.plan} | studies {studies} | donors {len(G.pats)} | route rows {len(Lp):,} | routes {len(G.routes)}")
    print("donors per study:", {s: int((G.study == s).sum()) for s in studies})
    raw, pl = "specificity_rank", "placement"

    if a.plan == "breast":
        print("\n=== PRIMARY: D = placement minus raw, orderable routes")
        res = [report_D(G, studies, pl, raw, a.boot, SEED, "primary, orderable routes", rule=True)]
        print("\n=== Secondary 6: the same over all routes analysed, and at a 25% floor")
        res.append(report_D(G, studies, pl, raw, a.boot, SEED, "all routes analysed", orderable=False))
        res.append(report_D(G, studies, pl, raw, a.boot, SEED, "orderable, 25% floor", floor=0.25))
        res.append(report_D(G, studies, pl, raw, a.boot, SEED, "all routes, 25% floor", floor=0.25, orderable=False))
        print("\n=== Secondary 10: each study left out in turn")
        for s in studies:
            if len(studies) > 2: res.append(report_D(G, [x for x in studies if x != s], pl, raw, a.boot, SEED, f"without {s}"))
        if set(every_study) - set(studies):
            Ga = Grid(L); print("\n=== Secondary 10: all studies in the table")
            res.append(report_D(Ga, every_study, pl, raw, a.boot, SEED, "all studies"))
        top5_endpoint(Lp, "CD86_CTLA4", n_don, "=== Secondary 1 (positive control)")
    else:
        top5_endpoint(Lp, "CD86_CTLA4", n_don, "=== PRIMARY and secondary 1")
        top5_endpoint(Lp, "CD80_CTLA4", n_don, "=== Secondary 2")
        paired(Lp, "CD86_CTLA4", "APP_CD74")
        res = []
    recurrence(Lp, n_don); sup = support(Lp, n_don); sup.to_csv(f"{a.out}/panel_support.csv")

    print("\n=== Scoring layers: matched against random references")
    m, r, close = reference_scores(Lp, G, a.draws)
    Lp["matched"], Lp["close"] = m, close; G.add("matched", m); G.add("random", r[0])
    dec = Lp.dropna(subset=["matched"]); el = Lp.groupby("route").patient.nunique(); el = el[el >= FLOOR * n_don].index; de = dec[dec.route.isin(el)]
    print(f"  pooled support rate over eligible routes: {(de.matched <= CUT).mean():.3f} ({len(de):,} decided pairs, {int(Lp.matched.isna().sum()):,} without five references)")
    print(f"  coverage: {100*(Lp[Lp.route.isin(el)].close < 5).mean():.1f}% of route-donor pairs have fewer than five close references")
    groups = G.groups(studies); per = []
    for d in range(a.draws):
        G.add("random", r[d]); o = between_study(G, groups, "matched", "random", orderable=False, need_both=True)
        if o: per.append((o["matched"], o["random"], o["D"]))
    per = np.array(per)
    def swap(i): G.add("random", r[i % a.draws])
    lo, hi, bad = bootstrap(G, groups, "matched", "random", a.boot, np.random.default_rng(SEED), per_rep=swap, orderable=False, need_both=True)
    if len(per): print(f"  matched {per[:,0].mean():.4f} vs random {per[:,1].mean():.4f} (mean of {len(per)} draws); D = {per[:,2].mean():+.4f}, 95% interval {lo:+.4f} to {hi:+.4f}; matched better in {100*(per[:,2]<0).mean():.0f}% of draws. No decision rule.")
    for x, y, lab in ((pl, raw, "placement against raw"), ("matched", raw, "matched against raw")):
        if a.plan == "lung": report_D(G, studies, x, y, a.boot, SEED, lab + ", orderable"); report_D(G, studies, x, y, a.boot, SEED, lab + ", all routes", orderable=False)

    print("\n=== Shortlists: expected overlap between studies under uniform tie-breaking")
    for sc in (raw, pl):
        s = shortlist(G, studies, sc); print(f"  {sc}: " + "; ".join(f"top {k} {100*v:.1f}% (largest tie at the boundary {t})" for k, (v, t) in s.items()))

    if a.shuffled:
        S = load(a.shuffled); S = S[S.study.isin(studies)]
        s = S[S.route.eq("CD86_CTLA4")]; k, n = int((s.placement <= 0.05).sum()), s.patient.nunique()
        print(f"\n=== Shuffled-label diagnostic\n  routes per donor: real {int(Lp.groupby('patient').size().median())}, shuffled {int(S.groupby('patient').size().median())}")
        print(f"  CD86_CTLA4 detected in {n} donors, top 5% in {k}, binomial P = {binom_upper(k, n):.3g}" if n else "  CD86_CTLA4 not detected under shuffled labels")
        Gs = Grid(S); ms, _, _ = reference_scores(S, Gs, 1); S = S.assign(matched=ms)
        cs = S.groupby("route").patient.nunique(); cs = cs[cs >= FLOOR * S.patient.nunique()].index; ds = S[S.route.isin(cs)].dropna(subset=["matched"])
        print(f"  pooled support rate, shuffled: {(ds.matched <= CUT).mean():.3f}")
    cellphonedb(Lp, G, studies, n_don)
    if a.cellchat:
        C = pd.read_csv(a.cellchat); C = C.rename(columns={"cohort": "study"}) if "study" not in C.columns else C
        C["route"] = C.ligand_complex.astype(str) + "_" + C.receptor_complex.astype(str); C = C[C.study.isin(studies)]
        key = Lp[["patient", "route"]].merge(C[["patient", "route", "cellchat_pvals", "lr_probs"]], on=["patient", "route"], how="left")
        # per-donor scores oriented so that lower is better; study summaries as in the lung comparison
        sig = (key.cellchat_pvals <= 0.05).astype(float).where(key.cellchat_pvals.notna()); G.add("cc_sig", -sig.to_numpy()); G.add("cc_prob", -key.lr_probs.to_numpy(float))
        print("\n=== CellChat summaries on the same routes (study summary: donors significant at 0.05; mean probability)")
        groups = G.groups(studies); allp = np.concatenate(groups)
        ok = (G.det[allp].sum(0) >= FLOOR * len(allp)) & np.all([G.det[g].any(0) for g in groups], axis=0)
        def rng_of(name, f):
            P = np.vstack([positions(f(G.A[name][g], axis=0)[ok]) for g in groups]); return float((P.max(0) - P.min(0)).mean())
        print(f"  all routes analysed ({int(ok.sum())}): placement {rng_of(pl, np.nanmedian):.4f} | raw {rng_of(raw, np.nanmedian):.4f} | "
              f"CellChat significance {rng_of('cc_sig', np.nansum):.4f} | CellChat strength {rng_of('cc_prob', np.nanmean):.4f}")
    pd.DataFrame([x for x in res if x]).to_csv(f"{a.out}/between_study.csv", index=False)


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); main()
