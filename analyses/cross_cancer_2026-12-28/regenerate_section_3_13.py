"""Regenerates every number printed in Section 3.13 and Table 9 of the manuscript
from Supplementary Data Sheet 6. Standard library only; no arguments.

    python3 regenerate_section_3_13.py
"""
import csv, gzip, math, os, sys
from collections import defaultdict

SHEET = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "Data_Sheet_6_cross_cancer_scores.csv.gz")
FLOOR = 0.10          # a route enters a cohort summary when detected in this share of patients
TOP = 0.05            # "top 5 per cent" of a patient's own routes

NAMED = {
    "Lung": ["CD86_CTLA4", "APP_CD74", "HLA-B_CD3D"],
    "Colorectal": ["CD86_CTLA4", "APP_CD74", "HLA-B_CD3D"],
    "Colorectal (wider mapping)": ["CD86_CTLA4", "APP_CD74", "HLA-B_CD3D"],
    "Head and neck": ["CD86_CTLA4", "APP_CD74", "HLA-B_CD3D"],
    "Ovarian discovery": ["CD24_SIGLEC10", "ADAM10_CD44"],
    "Ovarian validation": ["CD24_SIGLEC10", "ADAM10_CD44"],
    "Ovarian extension": ["CD24_SIGLEC10", "ADAM10_CD44"],
    "Pancreas by region": ["CXCL12_CXCR4"],
    "Breast": ["CD86_CTLA4", "APP_CD74"],
}


def read():
    panels = defaultdict(lambda: defaultdict(dict))   # panel -> patient -> route -> (spec, prob)
    study = defaultdict(dict)                          # panel -> patient -> study
    with gzip.open(SHEET, "rt") as fh:
        for row in csv.DictReader(fh):
            panels[row["panel"]][row["patient"]][row["route"]] = (
                float(row["specificity_rank"]), float(row["cellchat_probability"]))
            study[row["panel"]][row["patient"]] = row["study"]
    return panels, study


def placements(scores, key, reverse):
    """Average-rank percentile of each route within one patient, 0 best."""
    items = sorted(scores.items(), key=lambda kv: key(kv[1]), reverse=reverse)
    n = len(items)
    if n == 1:
        return {items[0][0]: 0.0}
    out, i = {}, 0
    while i < n:
        j = i
        while j + 1 < n and key(items[j + 1][1]) == key(items[i][1]):
            j += 1
        mid = (i + j) / 2.0                      # 0-based average rank
        for k in range(i, j + 1):
            out[items[k][0]] = mid / (n - 1)
        i = j + 1
    return out


def median(v):
    v = sorted(v)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


def position(table, route, better):
    """1-based position of route, ties taking the first occupied place."""
    mine = table[route]
    return 1 + sum(1 for r, v in table.items() if r != route and better(v, mine))


def binom_tail(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p), exact."""
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


def main():
    panels, study = read()
    print("Supplementary Data Sheet 6: %s" % os.path.basename(SHEET))
    print()
    for panel in sorted(panels):
        pats = panels[panel]
        gr, cc, raw_spec, probs, detect = {}, {}, {}, {}, defaultdict(int)
        for pid, scores in pats.items():
            pl = placements(scores, key=lambda v: v[0], reverse=False)   # low specificity_rank first
            pc = placements(scores, key=lambda v: v[1], reverse=True)    # high probability first
            for route, (spec, prob) in scores.items():
                gr.setdefault(route, []).append(pl[route])
                cc.setdefault(route, []).append(pc[route])
                raw_spec.setdefault(route, []).append(spec)
                probs.setdefault(route, []).append(prob)
                detect[route] += 1
        n_pat = len(pats)
        need = math.ceil(FLOOR * n_pat)
        elig = [r for r in detect if detect[r] >= need]
        med_gr = {r: median(gr[r]) for r in elig}
        med_raw = {r: median(raw_spec[r]) for r in elig}
        mean_cc = {r: sum(probs[r]) / len(probs[r]) for r in elig}
        print("%s: %d patients, %d routes, %d eligible at >= %d patients, %d rows"
              % (panel, n_pat, len(detect), len(elig), need,
                 sum(len(s) for s in pats.values())))
        for route in NAMED.get(panel, []):
            if route not in detect:
                continue
            k_gr = sum(1 for v in gr[route] if v <= TOP)
            k_cc = sum(1 for v in cc[route] if v <= TOP)
            line = ("   %-14s detected %3d  median placement %.4f" % (route, detect[route], median(gr[route])))
            if route in med_gr:
                line += ("  rank: placement %3d, raw %3d, probability %3d of %d"
                         % (position(med_gr, route, lambda a, b: a < b),
                            position(med_raw, route, lambda a, b: a < b),
                            position(mean_cc, route, lambda a, b: a > b), len(elig)))
            line += "   top 5%%: placement %d, probability %d of %d" % (k_gr, k_cc, detect[route])
            if k_gr >= detect[route] * 0.5:
                line += "   P = %.2g" % binom_tail(k_gr, detect[route], TOP)
            print(line)
            print("      zero probability in %d of %d detections"
                  % (sum(1 for v in probs[route] if v == 0.0), detect[route]))
        print()

    # the ovarian candidate at a 50 per cent detection floor, for comparability with the
    # larger panels whose 10 per cent floor is a stricter filter in absolute patient numbers
    for panel in ["Ovarian discovery", "Ovarian validation"]:
        pats = panels[panel]
        detect, med_gr, med_raw, mean_cc = defaultdict(int), {}, {}, {}
        gr, raw_spec, probs = {}, {}, {}
        for pid, scores in pats.items():
            pl = placements(scores, key=lambda v: v[0], reverse=False)
            for route, (spec, prob) in scores.items():
                detect[route] += 1
                gr.setdefault(route, []).append(pl[route])
                raw_spec.setdefault(route, []).append(spec)
                probs.setdefault(route, []).append(prob)
        elig = [r for r in detect if detect[r] >= 0.50 * len(pats)]
        med_gr = {r: median(gr[r]) for r in elig}
        med_raw = {r: median(raw_spec[r]) for r in elig}
        mean_cc = {r: sum(probs[r]) / len(probs[r]) for r in elig}
        if "CD24_SIGLEC10" in med_gr:
            print("%s at a 50%% detection floor: %d eligible, CD24_SIGLEC10 rank: "
                  "placement %d, raw %d, probability %d"
                  % (panel, len(elig),
                     position(med_gr, "CD24_SIGLEC10", lambda a, b: a < b),
                     position(med_raw, "CD24_SIGLEC10", lambda a, b: a < b),
                     position(mean_cc, "CD24_SIGLEC10", lambda a, b: a > b)))
    print()
    print("Table 9, between-study consistency")
    print("panel                patients studies routes  placement  aggregate  probability")
    for panel in ["Lung", "Breast", "Head and neck", "Ovarian validation"]:
        pats = panels[panel]
        studies = sorted(set(study[panel].values()))
        detect = defaultdict(int)
        for scores in pats.values():
            for route in scores:
                detect[route] += 1
        need = math.ceil(FLOOR * len(pats))
        elig = {r for r in detect if detect[r] >= need}
        # routes present in every study
        per_study = {s: set() for s in studies}
        for pid, scores in pats.items():
            per_study[study[panel][pid]].update(scores)
        shared = sorted(elig.intersection(*per_study.values()))
        ranges = {"placement": [], "aggregate": [], "probability": []}
        quant = {k: defaultdict(list) for k in ranges}
        for s in studies:
            ids = [p for p in pats if study[panel][p] == s]
            agg = {}
            for pid in ids:
                pl = placements(pats[pid], key=lambda v: v[0], reverse=False)
                for route, (spec, prob) in pats[pid].items():
                    agg.setdefault(route, [[], [], []])
                    agg[route][0].append(pl[route])
                    agg[route][1].append(spec)
                    agg[route][2].append(prob)
            tabs = {"placement": {r: median(v[0]) for r, v in agg.items()},
                    "aggregate": {r: median(v[1]) for r, v in agg.items()},
                    "probability": {r: sum(v[2]) / len(v[2]) for r, v in agg.items()}}
            for name, tab in tabs.items():
                rev = (name == "probability")
                # the ranking universe is the panel-eligible routes this study detects
                tab = {r: v for r, v in tab.items() if r in elig}
                order = sorted(tab, key=lambda r: tab[r], reverse=rev)
                m = len(order)
                i = 0
                while i < m:
                    j = i
                    while j + 1 < m and tab[order[j + 1]] == tab[order[i]]:
                        j += 1
                    mid = (i + j) / 2.0 + 1.0          # 1-based average rank
                    for k in range(i, j + 1):
                        quant[name][order[k]].append(mid / m)
                    i = j + 1
        for name in ranges:
            for r in shared:
                v = quant[name][r]
                if len(v) == len(studies):
                    ranges[name].append(max(v) - min(v))
        print("%-20s %8d %7d %6d     %.3f      %.3f        %.3f"
              % (panel, len(pats), len(studies), len(shared),
                 sum(ranges["placement"]) / len(ranges["placement"]),
                 sum(ranges["aggregate"]) / len(ranges["aggregate"]),
                 sum(ranges["probability"]) / len(ranges["probability"])))
    print()
    print("Colorectal and pancreatic carcinoma hold one study each and cannot enter this table.")


if __name__ == "__main__":
    main()
