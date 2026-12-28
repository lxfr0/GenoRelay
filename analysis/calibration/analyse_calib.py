"""Endpoints exactly as PLAN.md (sha256 f71d7393..., 2026-12-26T10:46:46Z) specifies."""
import sys; sys.path.insert(0,'/home/user/lxfr0/genorelay/src')
import numpy as np, pandas as pd
from math import comb
import genorelay as gr

def binom_upper(k, n, p=0.05):
    return sum(comb(n, i) * p**i * (1-p)**(n-i) for i in range(k, n+1))

def load(path):
    r = gr.add_placement(gr.load_routes(path), column='placement')
    r['route'] = gr.route_key(r)
    return r

S = load('/home/user/calib/out/routes.csv.gz')                   # shuffled
R = load('/mnt/project-files/analyses/genorelay_ctla4_external_2026-12-26/out/routes.csv.gz')  # real
for name, X in (('real', R), ('shuffled', S)):
    print(f"{name:>9}: {len(X):,} route rows, {X.patient.nunique()} donors, "
          f"median routes per donor {int(X.groupby('patient').size().median())}")

print("\n=== ENDPOINT 1 (PRIMARY): CD86_CTLA4 in the most distinctive 5% ===")
for name, X in (('real', R), ('shuffled', S)):
    s = X[X.route.eq('CD86_CTLA4')]
    det = s.patient.nunique(); hits = int((s.placement <= 0.05).sum())
    p = binom_upper(hits, det) if det else float('nan')
    print(f"  {name:>9}: detected in {det} of 34 donors | top 5% in {hits} | "
          f"binomial P(X>={hits}) = {p:.3g} | median placement {s.placement.median():.3f}")
    if name == 'shuffled':
        shuf_p, shuf_hits, shuf_det = p, hits, det

print("\n=== ENDPOINT 2 (SECONDARY): pooled matched-support rate, routes in >=10% of donors ===")
for name, X in (('real', R), ('shuffled', S)):
    n = X.patient.nunique(); floor = int(np.ceil(0.10*n))
    det = X.groupby('route')['patient'].nunique()
    panel = sorted(det[det >= floor].index)
    sup = unk = dec = 0
    for r in panel:
        d = gr.decision_table(X, panel=[r], min_patients=floor).iloc[0]
        sup += int(d['patients_supported']); unk += int(d['patients_unknown'])
        dec += int(d['patients_detected']) - int(d['patients_unknown'])
    rate = sup/dec if dec else float('nan')
    print(f"  {name:>9}: {len(panel)} routes | decided route-donor pairs {dec:,} | "
          f"supported {sup:,} | RATE {rate:.3f} | unknown {unk}")
    if name == 'shuffled':
        shuf_rate = rate

print("\n=== ENDPOINT 3 (SECONDARY): median placement of CD86_CTLA4 ===")
for name, X in (('real', R), ('shuffled', S)):
    print(f"  {name:>9}: {X[X.route.eq('CD86_CTLA4')].placement.median():.3f}")

print("\n=== DECISION BY THE PRE-FIXED RULE ===")
a = shuf_p >= 0.05
b = 0.15 <= shuf_rate <= 0.25
print(f"  (a) endpoint 1 not significant under shuffling: {a}  (P = {shuf_p:.3g}, "
      f"{shuf_hits} of {shuf_det})")
print(f"  (b) pooled support rate in [0.15, 0.25]:        {b}  (rate = {shuf_rate:.3f})")
print(f"  VERDICT: {'CALIBRATED' if (a and b) else 'NOT CALIBRATED'}")
