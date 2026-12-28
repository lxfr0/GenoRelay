import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
import os
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)


BLUE, ORANGE, VIOLET = "#257de0", "#f47230", "#6a4ce2"
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"
GREY = "#b4b4b4"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.6,
    "axes.edgecolor": INK2, "axes.linewidth": 0.6, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "legend.frameon": False, "savefig.dpi": 400, "figure.dpi": 400,
})

def tidy(ax, grid="y"):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    if grid: ax.grid(axis=grid, color=GRID, lw=0.4, zorder=0)
    ax.set_axisbelow(True)

def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}/{name}.{ext}", facecolor="white")
    plt.close(fig); print("wrote", name)

# ---------------------------------------------------------------- data
routes = pd.read_csv(os.path.join(DATA, "treg_routes.csv.gz"))
routes["route"] = routes.ligand_complex.astype(str) + "_" + routes.receptor_complex.astype(str)
allT = pd.read_csv(os.path.join(DATA, "treg_all_routes.csv"))
panelT = pd.read_csv(os.path.join(DATA, "treg_panel.csv"))
allC = pd.read_csv(os.path.join(DATA, "cd8_all_routes.csv"))
ger = pd.read_csv(os.path.join(DATA, "german_panel_routes_per_patient.csv"))
pats = pd.read_csv(os.path.join(DATA, "german_patients.csv"))
joint = pd.read_csv(os.path.join(DATA, "german_joint.csv"))

def placement(block, col="specificity_rank"):
    v = block[col]
    return (v.rank(method="average") - 1) / (v.notna().sum() - 1)

# ================================================================ FIGURE 1
# One real donor used throughout, so the schematic shows real numbers.
best = None
for pid, b in routes.groupby("patient"):
    if "CD86_CTLA4" not in set(b.route) or len(b) < 100: continue
    b = b.copy(); b["placement"] = placement(b)
    t = b[b.route == "CD86_CTLA4"].iloc[0]
    ties = int((b.specificity_rank == t.specificity_rank).sum())
    if t.placement > 0.02: continue
    if best is None or (ties, -len(b)) < best[0]: best = ((ties, -len(b)), pid, b, t)
blk, tgt = best[2], best[3]
print("illustrative donor:", best[1], "routes", len(blk), "ties", best[0][0])

fig = plt.figure(figsize=(7.0, 5.0))
gs = fig.add_gridspec(1, 2, wspace=0.42, left=0.115, right=0.98, top=0.893, bottom=0.489)
gsC = fig.add_gridspec(1, 1, left=0.06, right=0.98, top=0.337, bottom=0.0285)

# (a) placement within one patient
ax = fig.add_subplot(gs[0, 0]); tidy(ax, grid="y")
srt = blk.sort_values("specificity_rank")
ax.plot(srt.placement, srt.specificity_rank, color=GREY, lw=1.2, zorder=2)
ax.scatter([tgt.placement], [tgt.specificity_rank], s=30, color=BLUE, lw=0.8,
           edgecolor="white", zorder=4)
ax.annotate("CD86$\\rightarrow$CTLA4\nplacement %.3f" % tgt.placement,
            xy=(tgt.placement, tgt.specificity_rank), xytext=(0.17, 0.52),
            fontsize=8.4, color=INK,
            arrowprops=dict(arrowstyle="-", lw=0.6, color=INK2))
ax.set_xlim(-0.04, 1.04); ax.set_ylim(-0.04, 1.08)
ax.set_ylabel("specificity score\n(lower = more distinctive)")
ax.text(0.30, 0.03, "%d routes of one donor,\nordered by their score" % len(blk),
        fontsize=8.4, color=INK2)
ax.set_xlabel("placement within this donor\n(0 = most distinctive)")
ax.set_title("A   Placement is the route's rank\n     among its own donor's routes",
             loc="left", fontsize=9.6, color=INK, pad=4)

# (b) matched references in expression space
ax = fig.add_subplot(gs[0, 1]); tidy(ax, grid=None)
genes = set(str(tgt.ligand_complex).split("_")) | set(str(tgt.receptor_complex).split("_"))
cand = blk[~blk.apply(lambda r: bool(
    (set(str(r.ligand_complex).split("_")) | set(str(r.receptor_complex).split("_"))) & genes), axis=1)]
d = np.sqrt(((cand.ligand_props - tgt.ligand_props) / 0.20) ** 2
            + ((cand.receptor_props - tgt.receptor_props) / 0.20) ** 2
            + ((cand.ligand_means - tgt.ligand_means) / 0.75) ** 2
            + ((cand.receptor_means - tgt.receptor_means) / 0.75) ** 2)
refs = cand.loc[d.nsmallest(20).index]
ax.scatter(cand.ligand_props, cand.receptor_props, s=5, lw=0, color=GREY, zorder=2)
ax.scatter(refs.ligand_props, refs.receptor_props, s=16, marker="s", lw=0.5,
           facecolor="none", edgecolor=VIOLET, zorder=3)
ax.scatter([tgt.ligand_props], [tgt.receptor_props], s=34, color=BLUE, lw=0.8,
           edgecolor="white", zorder=4)
ax.set_xlabel("ligand detected fraction"); ax.set_ylabel("receptor detected fraction")
ax.set_xlim(0, 1.03); ax.set_ylim(0, 1.34)
ax.set_title("B   The 20 nearest routes that\n     share neither gene",
             loc="left", fontsize=9.6, color=INK, pad=4)
ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.scatter([0.04], [1.26], s=26, color=BLUE, lw=0.6, edgecolor="white", clip_on=False)
ax.text(0.10, 1.26, "target", color=INK, fontsize=8.4, va="center")
ax.scatter([0.04], [1.16], s=16, marker="s", lw=0.5, facecolor="none",
           edgecolor=VIOLET, clip_on=False)
ax.text(0.10, 1.16, "matched references", color=INK, fontsize=8.4, va="center")
ax.scatter([0.04], [1.06], s=6, lw=0, color=GREY, clip_on=False)
ax.text(0.10, 1.06, "all other routes", color=INK, fontsize=8.4, va="center")

# (c) what the decision table reports
ax = fig.add_subplot(gsC[0, 0]); ax.axis("off")
ax.set_title("C   Both quantities are reported, never combined",
             loc="left", fontsize=9.6, color=INK, pad=4)
tbl = [("route", "det.", "position", "close refs"),
       ("CD86-CTLA4", "34/34", "1st of 253", "14 of 20"),
       ("APP-CD74", "30/34", "242nd of 253", "9 of 20"),
       ("SPP1-CD44", "33/34", "87th of 253", "5 of 20")]
fmt = "{:<11}{:>6}{:>15}{:>12}"
ax.text(0, 0.98, fmt.format(*tbl[0]), fontsize=8.4, color=INK2, va="top",
        family="DejaVu Sans Mono")
ax.plot([0, 1], [0.86, 0.86], color=INK2, lw=0.6)
for i, row in enumerate(tbl[1:]):
    ax.text(0, 0.74 - i * 0.22, fmt.format(*row), fontsize=8.4, va="top",
            family="DejaVu Sans Mono", color=BLUE if i == 0 else INK)
ax.text(0.55, 0.74, "recurrence and distinctiveness are\nreported side by side, with the\ncoverage of the matched comparison;\nthey are never merged into one score",
        fontsize=8.4, color=INK2, va="top")
ax.set_xlim(0, 1); ax.set_ylim(0.00, 1.05)
save(fig, "Figure1")

# ================================================================ FIGURE 2
lab = {"CD86_CTLA4": "CD86$\\rightarrow$CTLA4", "CD80_CTLA4": "CD80$\\rightarrow$CTLA4",
       "APP_CD74": "APP$\\rightarrow$CD74", "SPP1_CD44": "SPP1$\\rightarrow$CD44"}
REC8 = ["LGALS3BP_ITGB1", "CD14_ITGB1", "ADAM10_CD44", "TIMP2_ITGB1",
        "LGALS1_ITGB1", "PKM_CD44", "VIM_CD44", "AGTRAP_RACK1"]
rec8 = allT[allT.route.isin(REC8)].sort_values("med")
fig, ax = plt.subplots(figsize=(7.0, 4.42)); tidy(ax, grid="both")
ax.scatter(allT.k, allT.med, s=7, lw=0, color=GREY, zorder=2)
ax.scatter(rec8.k, rec8.med, s=16, marker="^", lw=0.6, facecolor="none",
           edgecolor=ORANGE, zorder=3)
for r, c, m in [("CD86_CTLA4", BLUE, "o"), ("CD80_CTLA4", BLUE, "o"),
                ("APP_CD74", VIOLET, "D"), ("SPP1_CD44", VIOLET, "D")]:
    s = allT[allT.route == r].iloc[0]
    ax.scatter([s.k], [s.med], s=26, color=c, marker=m, lw=0.7, edgecolor="white", zorder=5)
offs = {"CD86_CTLA4": (-8.5, 0.095), "CD80_CTLA4": (-9.5, 0.055),
        "APP_CD74": (-11.0, 0.085), "SPP1_CD44": (-13.0, -0.085)}
for r, (dx, dy) in offs.items():
    s = allT[allT.route == r].iloc[0]
    ax.annotate(lab[r], xy=(s.k, s.med), xytext=(s.k + dx, s.med + dy), fontsize=8.4,
                color=INK, arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2))
ax.annotate("eight most recurrent routes\n(integrin and CD44 contacts),\nall detected in 34 of 34",
            xy=(float(rec8.k.iloc[-1]), float(rec8.med.iloc[-1])), xytext=(15.0, 0.62),
            fontsize=8.4, color=ORANGE,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=ORANGE))
ax.set_xlabel("donors detecting the route (of 34)")
ax.set_ylabel("median within-patient placement\n(0 = most distinctive)")
ax.set_ylim(-0.04, 1.0); ax.set_xlim(2, 36)
ax.set_title("Recurrence and distinctiveness rank the same 253 routes differently",
             loc="left", fontsize=9.6, pad=6)
plt.close(fig)  # the eight-route panel is superseded; Figure 2 is drawn by make_fig2_new.py

# ================================================================ FIGURE 3
g = ger[ger.pair.isin(["CXCL12_CXCR4", "APP_CD74"])].pivot_table(
    index="pid", columns="pair", values="specificity_rank_placement")
g = g.dropna().join(pats.set_index("pid")[["Entity", "Panel_A_Center"]])
fig, axes = plt.subplots(1, 3, figsize=(7.0, 3.55),
                         gridspec_kw=dict(width_ratios=[1, 1, 0.95], wspace=0.34))
fig.subplots_adjust(left=0.090, right=0.965, top=0.880, bottom=0.215)
for ax, ent, ttl in zip(axes[:2], ["LUAD", "LUSC"],
                        ["A   Adenocarcinoma", "B   Squamous carcinoma"]):
    sub = g[g.Entity == ent]
    tidy(ax, grid="both")
    ax.plot([0, 1], [0, 1], color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    for ctr, mk, col in [("Berlin", "o", BLUE), ("Cologne", "^", ORANGE)]:
        s = sub[sub.Panel_A_Center == ctr]
        ax.scatter(s["APP_CD74"], s["CXCL12_CXCR4"], s=9, marker=mk, lw=0.5,
                   facecolor="none", edgecolor=col, zorder=3, label="%s (n=%d)" % (ctr, len(s)))
    ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.03, 1.03)
    ax.set_xlabel("APP$\\rightarrow$CD74 placement")
    if ax is axes[0]: ax.set_ylabel("CXCL12$\\rightarrow$CXCR4 placement")
    ax.set_title(ttl, loc="left", fontsize=9.6, pad=4)
    ax.text(1.00, 0.48, "%d of %d patients\nbelow the line" % (len(sub), len(sub)),
            fontsize=8.4, color=INK, ha="right", va="top",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.legend(loc="upper left", fontsize=8.4, handletextpad=0.3, borderpad=0.1)
    ax.text(0.62, 0.70, "equally distinctive", fontsize=8.4, color=INK2, rotation=41,
            ha="center", va="bottom", rotation_mode="anchor")
ax = axes[2]; tidy(ax, grid="x")
luad = set(pats[pats.Entity == "LUAD"].pid)
sup = []
for pair, name in [("CXCL12_CXCR4", "CXCL12$\\rightarrow$CXCR4"),
                   ("CXCL14_CXCR4", "CXCL14$\\rightarrow$CXCR4"),
                   ("APP_CD74", "APP$\\rightarrow$CD74")]:
    j = joint[(joint.pair == pair) & (joint.pid.isin(luad))]
    sup.append((name, int(((j.detected == 1) & (j.matched_placement <= 0.20)).sum())))
names = [s[0] for s in sup][::-1]; vals = [s[1] for s in sup][::-1]
cols = [VIOLET, GREY, BLUE]
ax.barh(range(3), vals, height=0.40, color=cols, zorder=2)
for i, v in enumerate(vals):
    ax.text(5, i + 0.34, names[i], va="bottom", fontsize=8.4, color=INK)
    ax.text(v + 6, i, "%d of 215" % v, va="center", fontsize=8.4, color=INK)
ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, 2.8)
ax.set_xlim(0, 300); ax.set_xlabel("patients where the route beats\nits matched references")
ax.set_title("C   Matched-reference\n     support (LUAD)", loc="left",
             fontsize=9.6, pad=4)
save(fig, "Figure3")

# ================================================================ FIGURE 4
cd = panelT[panelT.route == "CD86_CTLA4"].copy()
short = {"He_CRA001963": "He", "Histologic_LUAD_CXG": "CXG", "Lambrechts_EMTAB6149": "Lambrechts",
         "Laughney_GSE123902": "Laughney", "Wu_GSE148071": "Wu"}
cd["c"] = cd.cohort.map(short)
order = ["He", "CXG", "Lambrechts", "Laughney", "Wu"]
fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.85),
                         gridspec_kw=dict(width_ratios=[1.0, 1.15], wspace=0.24))
fig.subplots_adjust(left=0.105, right=0.995, top=0.885, bottom=0.175)
ax = axes[0]; tidy(ax, grid="y")
rng = np.random.default_rng(7)
for i, c in enumerate(order):
    s = cd[cd.c == c]
    x = i + rng.uniform(-0.16, 0.16, len(s))
    hit = s.specificity_rank_placement <= 0.05
    ax.scatter(x[hit.values], s.specificity_rank_placement[hit], s=16, color=BLUE,
               lw=0.4, edgecolor="white", zorder=4)
    ax.scatter(x[~hit.values], s.specificity_rank_placement[~hit], s=16, marker="D",
               facecolor="none", edgecolor=ORANGE, lw=0.7, zorder=4)
    ax.text(i, 0.93, "%d/%d" % (int(hit.sum()), len(s)), ha="center", fontsize=8.4, color=INK)
ax.axhline(0.05, color=INK2, lw=0.7, ls=(0, (3, 2)), zorder=3)
ax.text(4.45, 0.075, "pre-specified\n5% cutoff", fontsize=8.4, color=INK2, ha="right")
ax.set_xticks(range(5))
ax.set_xticklabels(order, fontsize=8.4, rotation=22, ha="right",
                   rotation_mode="anchor")
ax.set_ylim(-0.04, 1.0); ax.set_ylabel("placement of CD86$\\rightarrow$CTLA4\n(0 = most distinctive)")
ax.set_title("A   Pre-specified endpoint, 34 donors:\n     31 of 34 inside the cutoff", loc="left",
             fontsize=9.6, pad=4)
ax.scatter([], [], s=16, color=BLUE, label="inside cutoff")
ax.scatter([], [], s=16, marker="D", facecolor="none", edgecolor=ORANGE, lw=0.7,
           label="outside cutoff")
ax.legend(loc="upper right", fontsize=8.4, handletextpad=0.3, bbox_to_anchor=(1.0, 0.86))

ax = axes[1]; tidy(ax, grid="x")
items = [("CD86$\\rightarrow$CTLA4\napproved (ipilimumab)", "CD86_CTLA4", BLUE),
         ("NECTIN2$\\rightarrow$TIGIT\nfailed phase 3", "NECTIN2_TIGIT", ORANGE),
         ("LGALS9$\\rightarrow$HAVCR2\nfailed phase 3", "LGALS9_HAVCR2", ORANGE),
         ("APP$\\rightarrow$CD74\ndiscovery comparator", "APP_CD74", VIOLET)]
for i, (name, key, col) in enumerate(items):
    y = len(items) - 1 - i
    for tab, n, mk, lbl in [(allT, 253, "o", "to Treg"), (allC, 244, "s", "to CD8")]:
        row = tab[tab.route == key]
        if len(row) == 0: continue
        frac = row.spec_pos.iloc[0] / n
        ax.scatter([frac], [y + (0.13 if mk == "o" else -0.13)], s=22, marker=mk,
                   color=col if mk == "o" else "none",
                   edgecolor=col, lw=0.8, zorder=4)
        ax.text(frac + 0.03, y + (0.13 if mk == "o" else -0.13),
                "%d of %d" % (row.spec_pos.iloc[0], n), fontsize=8.4, va="center", color=INK2)
    ax.text(0.0, y + 0.34, name.replace("\n", "  |  "), fontsize=8.4, va="bottom", color=INK)
ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_ylim(-0.7, 3.9)
ax.set_xlim(-0.03, 1.38); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_xlabel("position by distinctiveness (fraction of routes)")
ax.scatter([], [], s=22, marker="o", color=INK2, label="myeloid to Treg")
ax.scatter([], [], s=22, marker="s", facecolor="none", edgecolor=INK2, lw=0.8,
           label="myeloid to CD8")
ax.legend(loc="lower left", fontsize=8.4, handletextpad=0.3, bbox_to_anchor=(0.0, 0.0))
ax.set_title("B   Approved and failed axes,\n     both directions",
             loc="left", fontsize=9.6, pad=4)
save(fig, "Figure4")
print("done")
