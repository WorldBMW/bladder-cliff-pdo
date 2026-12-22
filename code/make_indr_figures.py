"""Generate publication figures for the Investigational New Drugs submission.

All panels are derived from the artefacts under results/tables.
Outputs: PNG (600 dpi) + PDF (vector) into paper/Investigational New Drugs/figures.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap

ROOT = r"G:\predict\medical\bladder_cliff"
TAB = os.path.join(ROOT, "results", "tables")
OUT = os.path.join(ROOT, "paper", "Investigational New Drugs", "figures")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 600,
})

BLUE = "#1f4e79"
GREY = "#9aa5b1"
ORANGE = "#d9772b"
RED = "#a63b2d"
LIGHT = "#dfe6ee"

soc = ["Cisplatin", "Gemcitabine", "5-Fluorouracil", "Docetaxel",
       "Methotrexate", "Mitomycin C", "Paclitaxel", "Doxorubicin"]

sig = pd.read_csv(os.path.join(TAB, "v1_significance.csv"))
sig = sig.sort_values("r_obs", ascending=False).reset_index(drop=True)

# ---------------------------------------------------------------- Figure 1
def box(ax, x, y, w, h, text, fc="white", ec="#4a4a4a", fs=7.2, bold=False, lw=0.8):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.012",
                       linewidth=lw, edgecolor=ec, facecolor=fc, zorder=2)
    ax.add_patch(p)
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", zorder=3, linespacing=1.35)

def arrow(ax, xy1, xy2, color="#4a4a4a", lw=0.8, style="-|>"):
    ax.add_patch(FancyArrowPatch(xy1, xy2, arrowstyle=style, mutation_scale=8,
                                 linewidth=lw, color=color, zorder=1,
                                 shrinkA=1, shrinkB=1))

fig, ax = plt.subplots(figsize=(6.85, 4.45))
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

box(ax, 0.02, 0.855, 0.96, 0.115,
    "Single-cell reference atlas — GSE192575 (human bladder cancer)\n"
    "21,014 genes × 10,021 cells after QC → 8 annotated cell types\n"
    "Basal, Urothelial, Proliferating, Fibroblast, Endothelial, Myeloid, T/NK, B",
    fc=LIGHT, fs=6.7)
arrow(ax, (0.5, 0.855), (0.5, 0.815))
box(ax, 0.02, 0.700, 0.96, 0.115,
    "CLIMB deconvolution (expression mode; 3,640-cell down-sampled reference)\n"
    "→ per-sample cell-type proportions + high-resolution cell-type-specific expression", fc="white")
arrow(ax, (0.5, 0.700), (0.5, 0.660))
box(ax, 0.02, 0.545, 0.96, 0.115,
    "CLIFF expectation–maximisation decomposition of matched bulk drug response\n"
    "→ cell-type × drug sensitivity index (PI; higher PI = greater resistance)", fc="white")
arrow(ax, (0.5, 0.545), (0.5, 0.505))

# two domains
box(ax, 0.02, 0.335, 0.46, 0.165,
    "PDO domain (validation)\nGSE103990: 11 lines × 50 drugs (470 AUC pairs)\nGSE280749: 17 lines, expression only\nmerged: 28,749 genes × 39 samples\n46/50 drugs modelled; n = 9–11 per drug",
    fc="#eef3f8")
box(ax, 0.52, 0.335, 0.46, 0.165,
    "DepMap 22Q2 domain (control)\n43 bladder cancer cell lines\nPRISM CERES, 10 focus drugs\nrank-normalised per drug to (0, 1)\n9/10 drugs modelled; n = 23–25 per drug",
    fc="#f5f1ec")
arrow(ax, (0.25, 0.335), (0.25, 0.295))
arrow(ax, (0.75, 0.335), (0.75, 0.295))

box(ax, 0.02, 0.135, 0.46, 0.160,
    "V1 — primary analysis\nper-drug Pearson r (PI vs measured AUC)\n46 one-sided tests (H1: r > 0) + BH-FDR\naggregate binomial sign test",
    fc="white", fs=6.6)
box(ax, 0.52, 0.135, 0.46, 0.160,
    "V2 — secondary analysis\ncell-type × drug PI contrasts within drug\npowered in DepMap (n = 23–25)\ndescriptive in PDO (n = 9–11)",
    fc="white")

box(ax, 0.02, 0.005, 0.96, 0.095,
    "Negative controls (1,000 permutations per drug, seed = 42)\n"
    "NC-A cell-label shuffle — cell-type specificity   ·   NC-B sample-label shuffle — non-randomness",
    fc="#f7f7f7", ec="#8a8a8a", fs=6.6)
arrow(ax, (0.25, 0.135), (0.25, 0.105), color="#8a8a8a")
arrow(ax, (0.75, 0.135), (0.75, 0.105), color="#8a8a8a")

fig.savefig(os.path.join(OUT, "Fig1.png"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "Fig1.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Figure 2
fig = plt.figure(figsize=(6.85, 6.4))
gs = fig.add_gridspec(2, 2, height_ratios=[2.55, 1.0], width_ratios=[1.55, 1.0],
                      hspace=0.28, wspace=0.30)

axA = fig.add_subplot(gs[:, 0])
y = np.arange(len(sig))[::-1]
colors = []
for _, row in sig.iterrows():
    if row["drug"] in soc:
        colors.append(BLUE)
    elif row["p_onesided"] < 0.05:
        colors.append(ORANGE)
    else:
        colors.append(GREY)
axA.barh(y, sig["r_obs"], color=colors, height=0.72, linewidth=0)
axA.set_yticks(y)
axA.set_yticklabels([d.replace("JNJ-42756493", "JNJ-42756493") for d in sig["drug"]], fontsize=5.6)
axA.set_xlim(0, 0.92)
axA.set_xlabel("Pearson r (predicted urothelial PI vs measured AUC)")
axA.axvline(0, color="black", linewidth=0.5)
axA.axvline(sig["r_obs"].mean(), color=RED, linestyle=(0, (3, 2)), linewidth=0.7)
axA.set_ylim(-1, len(sig) + 0.4)
for s in ("left",):
    axA.spines[s].set_visible(True)
h = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (BLUE, ORANGE, GREY)]
axA.legend(h, ["Standard-of-care agent", "Nominal one-sided p < 0.05", "Other agent"],
           loc="lower right", frameon=False, fontsize=6.2, handlelength=1.0)

axB = fig.add_subplot(gs[0, 1])
bins = np.arange(0, 0.8, 0.075)
axB.hist(sig["r_obs"], bins=bins, color=LIGHT, edgecolor="#4a4a4a", linewidth=0.6)
axB.axvline(0, color="black", linewidth=0.5)
axB.set_xlabel("Pearson r")
axB.set_ylabel("Number of drugs")
axB.text(0.10, 0.97, "46/46 drugs r > 0\nbinomial p = 1.4 × 10$^{-14}$",
         transform=axB.transAxes, fontsize=6.6, va="top")

axC = fig.add_subplot(gs[1, 1])
sub = sig[sig["drug"].isin(soc)].sort_values("r_obs")
yy = np.arange(len(sub))
axC.hlines(yy, 0, sub["r_obs"], color=GREY, linewidth=0.8)
axC.plot(sub["r_obs"], yy, "o", color=BLUE, markersize=3.2, linewidth=0)
axC.set_yticks(yy)
axC.set_yticklabels(sub["drug"], fontsize=6.0)
axC.set_xlim(0, 0.75)
axC.set_xlabel("Pearson r")
axC.axvline(0, color="black", linewidth=0.5)
axC.set_ylim(-0.7, len(sub) - 0.3)

fig.savefig(os.path.join(OUT, "Fig2.png"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "Fig2.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Figure 3
fig = plt.figure(figsize=(6.85, 3.05))
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.32)

axA = fig.add_subplot(gs[0, 0])
data = [sig["r_obs"], sig["r_cellnull_median"], sig["r_sampnull_mean"]]
labels = ["Observed\n(urothelial PI)", "NC-A\ncell-label null", "NC-B\nsample-label null"]
bp = axA.boxplot(data, widths=0.52, patch_artist=True, showfliers=False,
                 medianprops=dict(color="black", linewidth=0.8),
                 whiskerprops=dict(linewidth=0.7), capprops=dict(linewidth=0.7))
for patch, c in zip(bp["boxes"], [BLUE, GREY, ORANGE]):
    patch.set_facecolor(c); patch.set_alpha(0.35); patch.set_edgecolor("#4a4a4a")
    patch.set_linewidth(0.7)
rng = np.random.default_rng(0)
for i, d in enumerate(data, start=1):
    axA.plot(rng.normal(i, 0.055, len(d)), d, "o", markersize=1.8,
             color="black", alpha=0.45, markeredgewidth=0)
axA.axhline(0, color="black", linewidth=0.5, linestyle=(0, (3, 2)))
axA.set_xticklabels(labels, fontsize=6.8)
axA.set_ylabel("Pearson r per drug")
axA.set_ylim(-0.45, 1.02)

axB = fig.add_subplot(gs[0, 1])
counts = [46, 27, 2, 16]
names = ["r > 0\n(46 drugs)", "observed > NC-A\nmedian", "NC-A\np < 0.05", "NC-B\np < 0.05"]
bars = axB.bar(range(4), counts, color=[BLUE, GREY, ORANGE, ORANGE], width=0.62, linewidth=0)
for i, v in enumerate(counts):
    axB.text(i, v + 1.2, str(v), ha="center", fontsize=7)
axB.set_xticks(range(4))
axB.set_xticklabels(names, fontsize=6.4)
axB.set_ylabel("Number of drugs (of 46)")
axB.set_ylim(0, 54)

fig.savefig(os.path.join(OUT, "Fig3.png"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "Fig3.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Figure 4
dep = pd.read_csv(os.path.join(TAB, "celltype_drug_matrix_depmap.csv"), index_col=0)
pdo = pd.read_csv(os.path.join(TAB, "celltype_drug_matrix_pdo.csv"), index_col=0)
def norm(c):
    c = c.strip().lower().replace("jq1-(+)", "jq1")
    return c

dep.columns = [norm(c) for c in dep.columns]
pdo.columns = [norm(c) for c in pdo.columns]
DEP_ORDER = ["cisplatin", "gemcitabine", "doxorubicin", "5-fluorouracil",
             "methotrexate", "paclitaxel", "docetaxel", "vinblastine", "jq1"]
drugs = [d for d in DEP_ORDER if d in dep.columns and d in pdo.columns]
display = {"5-fluorouracil": "5-FU", "jq1": "JQ1", "cisplatin": "Cis",
           "gemcitabine": "Gem", "doxorubicin": "Dox", "methotrexate": "MTX",
           "paclitaxel": "PTX", "docetaxel": "DTX", "vinblastine": "VBL"}
drug_labels = [display.get(d, d.capitalize()) for d in drugs]
order = ["Basal", "Urothelial", "Proliferating", "Fibroblast", "Endothelial", "Myeloid", "TNK", "Bcell"]
order = [c for c in order if c in dep.index]

depM = dep.loc[order, drugs]
pdoM = pdo.loc[order, drugs]

cmap = LinearSegmentedColormap.from_list("pi", ["#2c5f8a", "#8fb4cd", "#f7f7f7", "#e8b48a", "#a63b2d"])

fig, axes = plt.subplots(1, 2, figsize=(6.85, 2.9), gridspec_kw=dict(wspace=0.46))
for ax, M, ttl in zip(axes, [depM, pdoM], ["DepMap (n = 23–25 per drug)", "PDO (n = 9–11 per drug)"]):
    im = ax.imshow(M.values, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(drugs)))
    ax.set_xticklabels(drug_labels, rotation=45, ha="right", fontsize=6.4,
                       rotation_mode="anchor")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=6.4)
    ax.set_title(ttl, fontsize=7.0, pad=4)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)

for ax, M in zip(axes, [depM, pdoM]):
    ax.set_xticks(np.arange(-0.5, len(drugs)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(order)), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", length=0)

# annotate the cisplatin fibroblast-vs-epithelial contrast in the powered domain
ci = drugs.index("cisplatin")
for cell in ["Fibroblast", "Urothelial"]:
    r = order.index(cell)
    val = depM.loc[cell, "cisplatin"]
    axes[0].text(ci, r, "%.2f" % val, ha="center", va="center", fontsize=5.8,
                 fontweight="bold", color="white" if val > 0.62 else "black")

cb = fig.colorbar(im, ax=axes, fraction=0.028, pad=0.02)
cb.set_label("Predicted sensitivity index (PI)", fontsize=6.5)
cb.ax.tick_params(labelsize=6)
cb.outline.set_linewidth(0.5)

fig.savefig(os.path.join(OUT, "Fig4.png"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "Fig4.pdf"), bbox_inches="tight")
plt.close(fig)

print("done")
print(sorted(os.listdir(OUT)))
