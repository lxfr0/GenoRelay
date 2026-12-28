"""Figure 2: the 17 routes detected in every donor, by within-patient distinctiveness."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src")); import genorelay as gr
import os
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)
BLUE, ORANGE, VIOLET = "#257de0", "#f47230", "#6a4ce2"; INK, INK2, GRID, GREY = "#191919", "#666666", "#d9d9d9", "#b4b4b4"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.6, "axes.edgecolor": INK2, "axes.linewidth": 0.6, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "legend.frameon": False, "savefig.dpi": 400, "figure.dpi": 400})
g = gr.add_placement(gr.io.prepare_routes(pd.read_csv(os.path.join(DATA, "treg_routes.csv.gz")))).rename(columns={"specificity_rank_placement": "placement"})
n = g.patient.nunique(); cnt = g.groupby("route").patient.nunique(); el = cnt[cnt >= 0.1 * n].index
med = g[g.route.isin(el)].groupby("route").placement.median(); pos = med.rank(method="min").astype(int)
allp = pos[cnt[el] == n].sort_values(); N = len(el); print(N, len(allp), allp.to_dict())
fig, ax = plt.subplots(figsize=(7.0, 4.6))
fig.subplots_adjust(left=0.185, right=0.985, top=0.880, bottom=0.140)
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
ax.grid(axis="x", color=GRID, lw=0.4, zorder=0); ax.set_axisbelow(True)
y = np.arange(len(allp))[::-1]
ax.hlines(y, 1, allp.values, color=GREY, lw=0.6, zorder=1)
cols = [ORANGE if r == "CD86_CTLA4" else BLUE for r in allp.index]
ax.scatter(allp.values, y, s=22, color=cols, zorder=3, lw=0)
for yi, (r, v) in zip(y, allp.items()):
    ax.text(v + 5, yi, f"{v}", va="center", ha="left", fontsize=8.4, color=INK2)
ax.set_yticks(y); ax.set_yticklabels([r.replace("_", "–") for r in allp.index], fontsize=8.4)
ax.tick_params(axis="y", length=0)
ax.set_xlim(-4, N + 14); ax.set_xticks([1, 50, 100, 150, 200, N])
ax.set_xlabel(f"Position by distinctiveness among the {N} routes (1 = most distinctive)")
ax.set_title("Seventeen routes detected in all 34 donors: equal first by recurrence", loc="left", fontsize=9.6, fontweight="bold", pad=20)
ax.text(0.0, 1.012, "ordered by distinctiveness they span positions 1 to %d" % allp.max(), transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4, color=INK2)
for ext in ("png", "pdf"): fig.savefig(f"{OUT}/Figure2.{ext}", facecolor="white")
