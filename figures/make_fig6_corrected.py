import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
def tidy(ax, grid="y"):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    if grid: ax.grid(axis=grid, color=GRID, lw=0.4, zorder=0)
    ax.set_axisbelow(True)

S = "genorelay_stability_coverage_2026-12-26"
rng_ = pd.read_csv(os.path.join(DATA, "cross_cohort_ranges.csv"))           # 81 routes
cov  = pd.read_csv(os.path.join(DATA, "coverage_table.csv"))                 # 257 routes
calR = pd.read_csv(os.path.join(DATA, "treg_panel.csv"))
cal  = pd.read_csv(os.path.join(DATA, "shuffled_routes.csv.gz"))

fig = plt.figure(figsize=(7.0, 6.3))
gs = fig.add_gridspec(1, 2, wspace=0.34, left=0.090, right=0.995, top=0.890, bottom=0.615)
gsC = fig.add_gridspec(1, 1, left=0.345, right=0.705, top=0.455, bottom=0.135)

# ---------------- (a) cross-cohort consistency: paired slopes -------------
ax = fig.add_subplot(gs[0, 0]); tidy(ax, grid="y")
g, c = rng_["gr"].to_numpy(), rng_["cc_sig"].to_numpy()
for gi, ci in zip(g, c):
    ax.plot([0, 1], [gi, ci], color=GREY, lw=0.35, alpha=0.55, zorder=1)
ax.scatter(np.zeros_like(g), g, s=9, color=BLUE, zorder=3, lw=0)
ax.scatter(np.ones_like(c),  c, s=9, facecolors="white", edgecolors=ORANGE, lw=0.7, zorder=3)
for x, v, col, lab in ((0, g.mean(), BLUE, "GenoRelay"), (1, c.mean(), ORANGE, "CellChat")):
    ax.plot([x-0.17, x+0.17], [v, v], color=col, lw=1.8, zorder=4, solid_capstyle="butt")
    ax.text(x, -0.045, lab, ha="center", va="top", fontsize=8.8, color=col, fontweight="bold")
    ax.text(x + (-0.21 if x == 0 else 0.21), v, f"{v:.3f}",
            ha="right" if x == 0 else "left", va="center", fontsize=8.4, color=col)
ax.set_xlim(-0.52, 1.52); ax.set_ylim(0, 0.70)
ax.set_xticks([]); ax.set_ylabel("Range of position between cohorts")
ax.set_title("A   Same answer in\n     each cohort", loc="left", fontsize=9.6,
             fontweight="bold", pad=20)
ax.text(0.0, 1.015, "all 81 shared routes · lower is better",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4, color=INK2)

# ---------------- (b) coverage ---------------------------------------
ax = fig.add_subplot(gs[0, 1]); tidy(ax, grid="y")
conf = cov["cc_frac_sig"] >= 0.5
x = cov["median_close_references"].to_numpy(float)
jit = (np.random.default_rng(7).random(len(cov)) - 0.5) * 0.55
ax.scatter(x[~conf.to_numpy()] + jit[~conf.to_numpy()],
           cov["cc_frac_sig"][~conf].to_numpy(), s=7, facecolors="white",
           edgecolors=GREY, lw=0.5, zorder=2)
ax.scatter(x[conf.to_numpy()] + jit[conf.to_numpy()],
           cov["cc_frac_sig"][conf].to_numpy(), s=9, color=ORANGE, lw=0, zorder=3)
ax.axvline(5, color=VIOLET, lw=0.9, ls=(0, (3, 2)), zorder=4)
ax.axhline(0.5, color=GREY, lw=0.6, ls=(0, (2, 2)), zorder=1)
ax.set_xlim(-1.2, 22.0); ax.set_ylim(-0.04, 1.06)
ax.set_xlabel("Genuinely close reference routes (of 20)")
ax.set_ylabel("Share of donors CellChat calls significant")
ax.set_title("B   CellChat significance against\n     reference coverage", loc="left",
             fontsize=9.6, fontweight="bold", pad=20)
ax.text(0.0, 1.015, "filled: half of detecting donors or more",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4, color=INK2)
ax.text(5.5, 0.21, "fewer than 5", fontsize=8.4, color=VIOLET,
        ha="left", va="center")
ax.text(1.6, 1.01, "HLA-B–CD3D, LGALS1–PTPRC", fontsize=8.4, color=ORANGE,
        ha="left", va="center",
        zorder=6, bbox=dict(facecolor="white", edgecolor="none", pad=0.8))

# ---------------- (c) calibration ------------------------------------
ax = fig.add_subplot(gsC[0, 0]); tidy(ax, grid="y")
real = calR.loc[calR.route.eq("CD86_CTLA4"), "specificity_rank_placement"].to_numpy(float)
cal["route"] = cal.ligand_complex.astype(str) + "_" + cal.receptor_complex.astype(str)
shuf = []
for _, grp in cal.groupby("patient"):
    v = grp["specificity_rank"].to_numpy(float)
    if "CD86_CTLA4" not in set(grp.route): continue
    r = pd.Series(v).rank(method="average").to_numpy()
    i = np.where(grp.route.to_numpy() == "CD86_CTLA4")[0][0]
    shuf.append((r[i] - 1) / (len(v) - 1))
shuf = np.array(shuf)
rg = np.random.default_rng(11)
for xs, vals, col, fill in ((0, real, BLUE, True), (1, shuf, ORANGE, False)):
    jx = xs + (rg.random(len(vals)) - 0.5) * 0.30
    if fill: ax.scatter(jx, vals, s=11, color=col, lw=0, zorder=3)
    else:    ax.scatter(jx, vals, s=11, facecolors="white", edgecolors=col, lw=0.7, zorder=3)
    ax.plot([xs-0.2, xs+0.2], [np.median(vals)]*2, color=col, lw=1.8, zorder=4,
            solid_capstyle="butt")
ax.axhline(0.05, color=VIOLET, lw=0.9, ls=(0, (3, 2)), zorder=2)
ax.text(-0.40, 0.065, "top 5%", fontsize=8.4, color=VIOLET, ha="left", va="bottom")
ax.set_xlim(-0.45, 1.45); ax.set_ylim(-0.04, 1.02)
ax.set_xticks([0, 1])
ax.set_xticklabels([f"real labels\n{len(real)} donors\n{int((real<=0.05).sum())} in top 5%",
                    f"shuffled\n{len(shuf)} donors\n{int((shuf<=0.05).sum())} in top 5%"],
                   fontsize=8.4, linespacing=1.45)
ax.set_ylabel("Placement of CD86–CTLA4")
ax.set_title("C   Shuffled labels", loc="left",
             fontsize=9.6, fontweight="bold", pad=20)
ax.text(0.0, 1.015, "each point is one donor", transform=ax.transAxes,
        ha="left", va="bottom", fontsize=8.4, color=INK2)

for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}/Figure6.{ext}", facecolor="white")
plt.close(fig)
print("real n", len(real), "top5", int((real<=0.05).sum()),
      "| shuffled n", len(shuf), "top5", int((shuf<=0.05).sum()),
      "| medians", round(float(np.median(real)),3), round(float(np.median(shuf)),3))
print("wrote Figure6")
