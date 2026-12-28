import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
import os
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)

BLUE, ORANGE, VIOLET = "#257de0", "#f47230", "#6a4ce2"
INK, INK2, GRID, GREY = "#191919", "#666666", "#d9d9d9", "#b4b4b4"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.6,
    "axes.edgecolor": INK2, "axes.linewidth": 0.6, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "legend.frameon": False, "savefig.dpi": 400, "figure.dpi": 400,
})
def tidy(ax, grid="both"):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    if grid: ax.grid(axis=grid, color=GRID, lw=0.4, zorder=0)
    ax.set_axisbelow(True)

c = pd.read_csv(os.path.join(DATA, "cellchat_vs_genorelay.csv"))
# positions recomputed from the raw values; routes with equal values share the better position
c["spec_pos"] = c.med.rank(method="min").astype(int)
c["recur_pos"] = c.k.rank(ascending=False, method="min").astype(int)
c["cellchat_pos_significance"] = c.sig.rank(ascending=False, method="min").astype(int)
c["cellchat_pos_strength"] = c.mean_prob.rank(ascending=False, method="min").astype(int)

N = len(c)
W = ["CD86_CTLA4", "CD80_CTLA4", "NECTIN2_TIGIT", "SPP1_CD44", "APP_CD74"]
PRETTY = {"CD86_CTLA4": "CD86–CTLA4", "CD80_CTLA4": "CD80–CTLA4",
          "NECTIN2_TIGIT": "NECTIN2–TIGIT", "SPP1_CD44": "SPP1–CD44",
          "APP_CD74": "APP–CD74"}
rho, p = spearmanr(c.med, -c.sig)

fig = plt.figure(figsize=(7.0, 4.45))
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.18], wspace=0.34,
                      left=0.080, right=0.995, top=0.875, bottom=0.235)

# ---------------- (a) scatter --------------------------------------
ax = fig.add_subplot(gs[0, 0]); tidy(ax)
oth = ~c.route.isin(W)
ax.plot([0, N], [0, N], color=GREY, lw=0.7, ls=(0, (3, 2)), zorder=1)
ax.scatter(c.spec_pos[oth], c.cellchat_pos_significance[oth], s=7,
           facecolors="white", edgecolors=GREY, lw=0.5, zorder=2)
sub = c[c.route.isin(W)]
ax.scatter(sub.spec_pos, sub.cellchat_pos_significance, s=22, color=BLUE, lw=0, zorder=4)
POS = {"CD86_CTLA4": (62, 118, "left"), "CD80_CTLA4": (62, 155, "left"),
       "NECTIN2_TIGIT": (62, 82, "left"), "SPP1_CD44": (112, 44, "left"),
       "APP_CD74": (190, 168, "right")}
for _, r in sub.iterrows():
    lx, ly, ha = POS[r.route]
    ax.annotate(PRETTY[r.route], xy=(r.spec_pos, r.cellchat_pos_significance),
                xytext=(lx, ly), fontsize=8.4, color=BLUE, ha=ha, va="center",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.5, shrinkA=0, shrinkB=2))
ax.set_xlim(-8, N + 8); ax.set_ylim(-8, N + 8)
ax.set_xlabel("GenoRelay position (1 = most distinctive)")
ax.set_ylabel("CellChat position by significance")
ax.set_title("A   The two measures are\n     not interchangeable", loc="left",
             fontsize=9.6, fontweight="bold", pad=10)
ax.text(0.03, 0.97, f"all {N} routes\nSpearman $\\rho$ = {rho:.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=8.4, color=INK2)

# ---------------- (b) slope chart ----------------------------------
ax = fig.add_subplot(gs[0, 1]); tidy(ax, grid=None)
cols = ["recur_pos", "cellchat_pos_strength", "cellchat_pos_significance", "spec_pos"]
names = ["Recurrence", "CellChat strength", "CellChat significance", "GenoRelay"]
LABY = {"CD86_CTLA4": -6, "CD80_CTLA4": 16, "NECTIN2_TIGIT": 38}
colours = {"CD86_CTLA4": BLUE, "CD80_CTLA4": VIOLET, "NECTIN2_TIGIT": INK2,
           "SPP1_CD44": GREY, "APP_CD74": ORANGE}
marks = {"CD86_CTLA4": "o", "CD80_CTLA4": "s", "NECTIN2_TIGIT": "^",
         "SPP1_CD44": "D", "APP_CD74": "v"}
for _, r in c[c.route.isin(W)].iterrows():
    y = [r[k] for k in cols]
    ax.plot(range(4), y, color=colours[r.route], lw=1.1, zorder=3,
            marker=marks[r.route], ms=3.6, mfc="white", mew=1.0)
    ax.text(3.10, LABY.get(r.route, y[-1]), PRETTY[r.route], fontsize=8.4,
            color=colours[r.route], va="center", ha="left")
ax.invert_yaxis()
ax.set_xlim(-0.25, 4.95); ax.set_ylim(265, -12)
ax.set_xticks(range(4))
ax.set_xticklabels(names, fontsize=8.4, linespacing=1.3, rotation=25,
                   ha="right", rotation_mode="anchor")
ax.set_yticks([1, 50, 100, 150, 200, 253])
ax.spines["bottom"].set_bounds(0, 3)
ax.set_ylabel("Position among the 253 routes\n(higher on the page is stronger)")
ax.set_title("B   Where each ordering puts\n     the same five routes", loc="left",
             fontsize=9.6, fontweight="bold", pad=10)


for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}/Figure5.{ext}", facecolor="white")
plt.close(fig)
print(f"rho {rho:.3f} p {p:.2e}; wrote Figure5")
