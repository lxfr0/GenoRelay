"""Figure 7: external validation. CD86-CTLA4 placement per patient in the two locked sets, and between-study spread in breast."""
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
def load(p, studies=None):
    L = gr.add_placement(gr.io.prepare_routes(pd.read_csv(p))).rename(columns={"specificity_rank_placement": "placement"})
    return L[L.study.isin(studies)] if studies else L
def strip(ax, L, order, names, title, sub, ylab=True):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.4, zorder=0); ax.set_axisbelow(True)
    rg = np.random.default_rng(7); x = L[L.route.eq("CD86_CTLA4")]; labs = []
    for i, s in enumerate(order):
        v = x[x.study.eq(s)].placement.to_numpy(float); jx = i + (rg.random(len(v)) - 0.5) * 0.46
        ax.scatter(jx, v, s=9, color=BLUE, lw=0, zorder=3, alpha=0.9)
        labs.append(f"{names[i]}\n{int((v <= 0.05).sum())}/{len(v)}")
    ax.axhline(0.05, color=VIOLET, lw=0.9, ls=(0, (3, 2)), zorder=2)
    ax.text(len(order) - 0.45, 0.058, "top 5%", fontsize=8.4, color=VIOLET, ha="right", va="bottom")
    ax.set_xticks(range(len(order))); ax.set_xticklabels(labs, fontsize=8.4, linespacing=1.35)
    ax.set_xlim(-0.6, len(order) - 0.4); ax.set_ylim(-0.012, max(0.32, x.placement.max() * 1.08))
    ax.set_ylabel("Placement of CD86–CTLA4" if ylab else ""); ax.set_title(title, loc="left", fontsize=9.6, fontweight="bold", pad=18)
    ax.text(0.0, 1.015, sub, transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4, color=INK2)
    print(title, x.patient.nunique(), int((x.placement <= 0.05).sum()), round(x.placement.max(), 3))
six = ["bassez_2021", "pal_2021", "wu_natgen_2021", "qian_2020", "tietscher_2023", "wang_2024"]
lung = load(os.path.join(DATA, "validation_lung_routes.csv.gz")); br = load(os.path.join(DATA, "validation_breast_routes.csv.gz"), six)
fig = plt.figure(figsize=(7.0, 5.2)); gs = fig.add_gridspec(1, 2, width_ratios=[0.62, 1.38], wspace=0.17, left=0.105, right=0.985, top=0.875, bottom=0.645)
gs2 = fig.add_gridspec(1, 1, left=0.235, right=0.985, top=0.455, bottom=0.095)
strip(fig.add_subplot(gs[0, 0]), lung, ["Leader_Merad_2021", "UKIM-V"], ["Leader", "UKIM-V"], "A   New lung patients", "35 of 41 in the top 5%")
strip(fig.add_subplot(gs[0, 1]), br, six, ["Bassez", "Pal", "Wu", "Qian", "Tietscher", "Wang"], "B   Breast cancer, six studies", "85 of 100 in the top 5% · each point is one patient", ylab=False)
ax = fig.add_subplot(gs2[0, 0])
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
ax.grid(axis="x", color=GRID, lw=0.4, zorder=0); ax.set_axisbelow(True)
vals = [("GenoRelay placement", 0.2127, BLUE), ("Raw LIANA+ score", 0.2247, GREY), ("CellPhoneDB test", 0.3394, GREY), ("CellChat, strength", 0.36252, GREY), ("CellChat, significance", 0.3804, GREY)]
yy = np.arange(len(vals))[::-1]
ax.barh(yy, [v for _, v, _ in vals], height=0.56, color=[c for *_, c in vals], zorder=3)
for yi, (nm, v, _) in zip(yy, vals): ax.text(v + 0.008, yi, f"{v:.3f}", va="center", ha="left", fontsize=8.4, color=INK)
ax.set_yticks(yy); ax.set_yticklabels([nm for nm, *_ in vals], fontsize=8.4); ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 0.46); ax.set_xlabel("Mean between-study spread of position")
ax.set_title("C   Consistency between studies", loc="left", fontsize=9.6, fontweight="bold", pad=18)
ax.text(0.0, 1.015, "breast, 125 routes in all six studies · lower is better", transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4, color=INK2)
for ext in ("png", "pdf"): fig.savefig(f"{OUT}/Figure7.{ext}", facecolor="white")
