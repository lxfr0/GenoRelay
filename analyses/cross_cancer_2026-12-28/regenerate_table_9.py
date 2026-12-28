"""Reprint every value of Table 9, Table 10's four-study rows and the tie decomposition
of Section 3.13 from Data_Sheet_7_six_cancer_scores.csv.gz.

Standard library only. No arguments. Run it from the directory holding the data sheet:

    python3 regenerate_table_9.py

Alexander Rahman, December 2026.
"""
import csv, gzip, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SHEET = os.path.join(HERE, "Data_Sheet_7_six_cancer_scores.csv.gz")

PANELS = [
    # label, patients, studies, shared routes, orderable routes
    ("Lung", 34, 5, 81, 42),
    ("Breast", 104, 6, 125, 81),
    ("Head and neck", 40, 5, 111, 66),
    ("Ovarian", 16, 4, 257, 120),
    ("Colorectal", 105, 4, 197, 122),
    ("Pancreatic", 52, 4, 248, 135),
]

# the route examined in each four-study panel added in Section 3.13
EXAMPLES = [("Colorectal", "CD86_CTLA4"), ("Pancreatic", "CXCL12_CXCR4")]


def placements(values, descending=False):
    """average-rank percentile (rank - 1) / (n - 1), ties share the mean rank"""
    n = len(values)
    order = sorted(range(n), key=lambda i: values[i], reverse=descending)
    out = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        mid = (i + j) / 2.0
        for k in range(i, j + 1):
            out[order[k]] = 0.0 if n == 1 else mid / (n - 1)
        i = j + 1
    return out


def quantiles(values, ascending=True):
    """rank / k, ties share the mean rank -- the between-study convention of Section 3.8"""
    n = len(values)
    order = sorted(range(n), key=lambda i: values[i], reverse=not ascending)
    out = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        mid = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = mid / n
        i = j + 1
    return out


def median(values):
    s = sorted(values)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2.0


def position(values, key, ascending=True):
    """1-based position of key among values; equal values take the first occupied place"""
    ordered = sorted(values.values(), reverse=not ascending)
    target = values[key]
    return ordered.index(target) + 1


def main():
    if not os.path.exists(SHEET):
        sys.exit("Data_Sheet_7_six_cancer_scores.csv.gz is not beside this script.")
    rows = []
    with gzip.open(SHEET, "rt") as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
    print("Data sheet: %d rows\n" % len(rows))

    print("TABLE 9. Between-study consistency, six cancers")
    print("%-16s %5s %4s %7s %7s %7s %7s %6s %9s %9s" % (
        "Cancer", "Pat", "Std", "Routes", "Place", "Aggr", "Prob", "Order", "Place_ord", "Aggr_ord"))
    totals = dict(comparisons=0, tied=0, separated=0, both=0, gr_tied=0, studies=0, reduced=0)
    per_panel = {}
    for label, npat, nstud, nshared, norder in PANELS:
        a = [r for r in rows if r["panel"] == label]
        assert len({r["patient"] for r in a}) == npat, (label, "patients")
        assert len({r["study"] for r in a}) == nstud, (label, "studies")

        by_patient = {}
        for r in a:
            by_patient.setdefault(r["patient"], []).append(r)
        for g in by_patient.values():
            for r, v in zip(g, placements([float(x["specificity_rank"]) for x in g])):
                r["placement"] = v

        detected = {}
        for r in a:
            detected[r["route"]] = detected.get(r["route"], 0) + 1
        floor = math.ceil(npat * 0.10)
        a = [r for r in a if detected[r["route"]] >= floor]

        groups = {}
        for r in a:
            groups.setdefault((r["study"], r["route"]), []).append(r)
        summary = {}
        for key, g in groups.items():
            summary[key] = (median([float(x["specificity_rank"]) for x in g]),
                            median([x["placement"] for x in g]),
                            math.fsum(float(x["cellchat_probability"]) for x in g) / len(g))

        studies = sorted({k[0] for k in summary})
        quant, at_ceiling = {}, {}
        for st in studies:
            keys = [k for k in summary if k[0] == st]
            raw = [summary[k][0] for k in keys]
            ceiling = max(raw)
            qr = quantiles(raw)
            qg = quantiles([summary[k][1] for k in keys])
            qc = quantiles([summary[k][2] for k in keys], ascending=False)
            for k, x, y, z in zip(keys, qr, qg, qc):
                quant[k] = (x, y, z)
                at_ceiling[k] = (summary[k][0] == ceiling)

        count = {}
        for st, ro in summary:
            count[ro] = count.get(ro, 0) + 1
        shared = sorted(ro for ro in count if count[ro] == nstud)
        assert len(shared) == nshared, (label, len(shared), nshared)

        def mean_range(i, routes):
            return math.fsum(max(quant[(st, ro)][i] for st in studies)
                             - min(quant[(st, ro)][i] for st in studies) for ro in routes) / len(routes)

        orderable = [ro for ro in shared if not any(at_ceiling[(st, ro)] for st in studies)]
        assert len(orderable) == norder, (label, len(orderable), norder)
        row = (mean_range(1, shared), mean_range(0, shared), mean_range(2, shared),
               mean_range(1, orderable), mean_range(0, orderable))
        print("%-16s %5d %4d %7d %7.3f %7.3f %7.3f %6d %9.3f %9.3f" % (
            label, npat, nstud, nshared, row[0], row[1], row[2], norder, row[3], row[4]))
        per_panel[label] = row

        # tie decomposition over the shared routes, within each study
        for st in studies:
            raw_counts, gr_counts, pair_counts = {}, {}, {}
            for ro in shared:
                rv, gv, _ = summary[(st, ro)]
                raw_counts[rv] = raw_counts.get(rv, 0) + 1
                gr_counts[gv] = gr_counts.get(gv, 0) + 1
                pair_counts[(rv, gv)] = pair_counts.get((rv, gv), 0) + 1
            rt = sum(n * (n - 1) // 2 for n in raw_counts.values())
            gt = sum(n * (n - 1) // 2 for n in gr_counts.values())
            bt = sum(n * (n - 1) // 2 for n in pair_counts.values())
            totals["comparisons"] += nshared * (nshared - 1) // 2
            totals["tied"] += rt
            totals["gr_tied"] += gt
            totals["both"] += bt
            totals["studies"] += 1
            totals["reduced"] += 1 if gt < rt else 0
        per_panel[label] = row + (None,)

    print()
    print("ORDERABLE SUBSET, direction by panel")
    ahead = 0
    for label, _, _, _, _ in PANELS:
        g, r = per_panel[label][3], per_panel[label][4]
        if g < r:
            ahead += 1
        print("   %-16s placement %.6f   aggregate %.6f   difference %+.6f" % (label, g, r, g - r))
    print("   placement has the smaller range in %d of %d panels" % (ahead, len(PANELS)))

    print()
    print("TIE DECOMPOSITION (exploratory, made after the panels were scored)")
    sep = totals["tied"] - totals["both"]
    ordered = totals["comparisons"] - totals["tied"]
    new_ties = totals["gr_tied"] - totals["both"]
    print("   within-study comparisons between shared routes : %d" % totals["comparisons"])
    print("   tied by the aggregate score                    : %d" % totals["tied"])
    print("   of those, separated by placement               : %d  (%.1f%%)" % (sep, 100.0 * sep / totals["tied"]))
    print("   ordered by the aggregate score                 : %d" % ordered)
    print("   of those, tied by placement                    : %d  (%.2f%%)" % (new_ties, 100.0 * new_ties / ordered))
    print("   studies in which ties fall                     : %d of %d" % (totals["reduced"], totals["studies"]))

    print()
    print("TABLE 10, the four-study rows of Section 3.13")
    for label, route in EXAMPLES:
        npat = dict((p[0], p[1]) for p in PANELS)[label]
        a = [r for r in rows if r["panel"] == label]
        by_patient = {}
        for r in a:
            by_patient.setdefault(r["patient"], []).append(r)
        for g in by_patient.values():
            for r, v in zip(g, placements([float(x["specificity_rank"]) for x in g])):
                r["placement"] = v
        # the two counts below are over each patient's whole route list, which is what
        # "the most distinctive 5 percent of its donor's routes" means in Section 2.5
        top5_place = top5_prob = zeros = 0
        for g in by_patient.values():
            names = [x["route"] for x in g]
            if route not in names:
                continue
            i = names.index(route)
            if placements([float(x["specificity_rank"]) for x in g])[i] <= 0.05:
                top5_place += 1
            if placements([float(x["cellchat_probability"]) for x in g], descending=True)[i] <= 0.05:
                top5_prob += 1
            if float(g[i]["cellchat_probability"]) == 0.0:
                zeros += 1
        # positions are among the routes the panel makes eligible
        detected = {}
        for r in a:
            detected[r["route"]] = detected.get(r["route"], 0) + 1
        floor = math.ceil(npat * 0.10)
        eligible = [r for r in a if detected[r["route"]] >= floor]
        med_place, med_raw, mean_prob = {}, {}, {}
        groups = {}
        for r in eligible:
            groups.setdefault(r["route"], []).append(r)
        for ro, g in groups.items():
            med_place[ro] = median([x["placement"] for x in g])
            med_raw[ro] = median([float(x["specificity_rank"]) for x in g])
            mean_prob[ro] = math.fsum(float(x["cellchat_probability"]) for x in g) / len(g)
        own = groups[route]
        print("   %-12s %-14s detected %d of %d, %d eligible routes" % (label, route, len(own), npat, len(groups)))
        print("      placement %d, aggregate %d, probability %d" % (
            position(med_place, route), position(med_raw, route), position(mean_prob, route, ascending=False)))
        print("      most distinctive 5 percent: placement %d of %d, probability %d of %d, probability exactly zero in %d" % (
            top5_place, len(own), top5_prob, len(own), zeros))

    print()
    print("PATIENTS PER STUDY, the two four-study panels (Supplementary Table 10)")
    for label in ("Colorectal", "Pancreatic"):
        seen = {}
        for r in rows:
            if r["panel"] == label:
                seen.setdefault(r["study"], set()).add(r["patient"])
        line = ", ".join("%s %d" % (st, len(v)) for st, v in sorted(seen.items(), key=lambda t: -len(t[1])))
        print("   %-12s %s  (total %d)" % (label, line, sum(len(v) for v in seen.values())))


if __name__ == "__main__":
    main()
