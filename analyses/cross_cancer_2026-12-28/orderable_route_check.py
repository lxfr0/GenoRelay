"""Is the raw aggregate's between-study range flattered by routes tied at its ceiling?"""
import csv, gzip, math
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import defaultdict
from regenerate_section_3_13 import read, placements, median

panels, study = read()
FLOOR = 0.10

for panel in ["Lung", "Breast", "Head and neck", "Ovarian validation"]:
    pats = panels[panel]
    studies = sorted(set(study[panel].values()))
    detect = defaultdict(int)
    for s in pats.values():
        for r in s: detect[r] += 1
    need = math.ceil(FLOOR * len(pats))
    elig = {r for r in detect if detect[r] >= need}
    per_study_routes = {s: set() for s in studies}
    for pid, sc in pats.items():
        per_study_routes[study[panel][pid]].update(sc)
    shared = sorted(elig.intersection(*per_study_routes.values()))

    # per-study medians
    med = {}
    for s in studies:
        ids = [p for p in pats if study[panel][p] == s]
        agg, plc = defaultdict(list), defaultdict(list)
        for pid in ids:
            pl = placements(pats[pid], key=lambda v: v[0], reverse=False)
            for r, (sp, pr) in pats[pid].items():
                agg[r].append(sp); plc[r].append(pl[r])
        med[s] = ({r: median(v) for r, v in agg.items()},
                  {r: median(v) for r, v in plc.items()})

    # how many shared routes sit at the raw ceiling (the least specific value) in a study
    ceil_hits = defaultdict(int)
    for s in studies:
        a = {r: v for r, v in med[s][0].items() if r in elig}
        top = max(a.values())
        for r in shared:
            if a.get(r) == top: ceil_hits[r] += 1
    at_ceiling = [r for r in shared if ceil_hits[r] > 0]
    orderable = [r for r in shared if ceil_hits[r] == 0]

    def spread(which, routes):
        q = defaultdict(list)
        for s in studies:
            tab = {r: v for r, v in med[s][which].items() if r in elig}
            order = sorted(tab, key=lambda r: tab[r])
            m, i = len(order), 0
            while i < m:
                j = i
                while j + 1 < m and tab[order[j+1]] == tab[order[i]]: j += 1
                mid = (i + j) / 2.0 + 1.0
                for k in range(i, j+1): q[order[k]].append(mid / m)
                i = j + 1
        v = [max(q[r]) - min(q[r]) for r in routes if len(q[r]) == len(studies)]
        return sum(v) / len(v) if v else float("nan")

    print("%s: %d shared routes, %d at the raw ceiling in at least one study, %d orderable"
          % (panel, len(shared), len(at_ceiling), len(orderable)))
    print("   all shared     placement %.3f   aggregate %.3f" % (spread(1, shared), spread(0, shared)))
    print("   orderable only placement %.3f   aggregate %.3f" % (spread(1, orderable), spread(0, orderable)))
    print("   at the ceiling placement %.3f   aggregate %.3f" % (spread(1, at_ceiling), spread(0, at_ceiling)))
    print()
