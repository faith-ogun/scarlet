#!/usr/bin/env python3
"""The two S-LDSC panels, because the strongest result in the project had no figure. Part of the SCARLET analysis code (13_germline_risk). Paths are placeholders; see the repository README."""
import csv, os, sys, math

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe

ROOT = "/path/to/scarlet"
sys.path.insert(0, f"{ROOT}/writing/figures")
import scarlet_palette as P
import scarlet_figstyle as S

CTS = f"{ROOT}/analysis/layer5_gwas/sldsc/results_cts"
OUT = f"{ROOT}/presentations/assets/panels"

# Grouping copied from FigureS2 panel c so the two figures cannot disagree about a label.
COMPARTMENT = {
    "Luminal": "Malignant epithelial", "Luminal_TamR": "Malignant epithelial",
    "Luminal_AR_high": "Malignant epithelial", "Luminal_Proliferating": "Malignant epithelial",
    "HER2_Luminal": "Malignant epithelial", "HER2_Epithelial": "Malignant epithelial",
    "Basal_like_EMT": "Malignant epithelial",
    "Normal_Epithelium_Mixed": "Normal epithelial", "Normal_Myoepithelial": "Normal epithelial",
    "Basal_Myoepithelial": "Normal epithelial",
    "CD4_T": "Immune", "CD8_T": "Immune", "Treg": "Immune", "Cycling_T": "Immune", "NK": "Immune",
    "B_cell": "Immune", "Plasma": "Immune", "Macrophage": "Immune", "Monocyte": "Immune",
    "DC": "Immune", "Mast": "Immune",
    "Stromal_CAF": "Stromal", "Endothelial": "Stromal",
}
ORDER = ["Malignant epithelial", "Normal epithelial", "Immune", "Stromal"]
PRETTY = {"HER2_Luminal": "HER2 Luminal", "Luminal_AR_high": "Luminal AR high",
          "Luminal_Proliferating": "Luminal Proliferating", "HER2_Epithelial": "HER2 Epithelial",
          "Basal_like_EMT": "Basal-like EMT", "Normal_Myoepithelial": "Normal Myoepithelial",
          "Normal_Epithelium_Mixed": "Normal Epithelium Mixed",
          "Basal_Myoepithelial": "Basal Myoepithelial", "Luminal_TamR": "Luminal TamR",
          "Stromal_CAF": "Stromal CAF", "CD4_T": "CD4 T", "CD8_T": "CD8 T",
          "Cycling_T": "Cycling T", "B_cell": "B cell"}
nice = lambda n: PRETTY.get(n, n)


def read(stem):
    with open(f"{CTS}/{stem}.cell_type_results.txt") as fh:
        return {r["Name"]: float(r["Coefficient_P_value"])
                for r in csv.DictReader(fh, delimiter="\t")}


# Bonferroni over every test in the panel, counted rather than assumed.
ALL = [f[:-len(".cell_type_results.txt")] for f in sorted(os.listdir(CTS))
       if f.endswith(".cell_type_results.txt")]
NTEST = sum(len(read(s)) for s in ALL)
BONF = 0.05 / NTEST
CLEARING = sum(1 for s in ALL for p in read(s).values() if p < BONF)
print(f"{len(ALL)} traits, {NTEST} tests, Bonferroni {BONF:.3g}, {CLEARING} clear it")

S.use()
mpl.rcParams.update({"font.size": 8, "axes.labelsize": 8.5,
                     "xtick.labelsize": 7.5, "ytick.labelsize": 7.5})
MM = 1 / 25.4


# ---------------------------------------------------------------------------------------------
# a. breast cancer overall, every cell type ranked
# ---------------------------------------------------------------------------------------------
def panel_a():
    p = read("A_breast_overall_GCST004988")
    rows = sorted(p.items(), key=lambda kv: kv[1])          # most significant first
    rows = rows[::-1]                                       # matplotlib draws bottom-up
    names = [nice(n) for n, _ in rows]
    vals = [-math.log10(v) for _, v in rows]
    cols = [P.COMPARTMENT[COMPARTMENT[n]] for n, _ in rows]

    fig, ax = plt.subplots(figsize=(170 * MM, 94 * MM))
    fig.subplots_adjust(left=0.235, right=0.985, top=0.925, bottom=0.115)
    y = range(len(rows))
    ax.hlines(y, 0, vals, color=cols, lw=2.4, alpha=0.9)
    ax.scatter(vals, y, s=34, color=cols, zorder=3, linewidths=0)
    ax.set_yticks(list(y)); ax.set_yticklabels(names)
    ax.set_ylim(-0.8, len(rows) - 0.2)
    ax.set_xlabel("$-\\log_{10}$ coefficient $P$")
    ax.set_xlim(0, max(vals) * 1.70)   # headroom for the rank-1 callout to the right of the dot

    # the threshold label sits at the FOOT of the line: at the head it collided with the rank-1
    # annotation, which is the one thing on this panel that has to be readable
    ax.axvline(-math.log10(BONF), color=P.GRAY, lw=0.8, ls=(0, (3, 2)), zorder=0)
    ax.text(-math.log10(BONF), -0.62, f"  Bonferroni, {NTEST} tests",
            fontsize=7, color=P.GRAY, va="bottom")

    top_n, top_p = rows[-1]
    ax.annotate(f"rank 1 of {len(rows)},  $P$ = {top_p:.1e}",
                xy=(vals[-1], len(rows) - 1), xytext=(9, 0), textcoords="offset points",
                ha="left", va="center", fontsize=8.5, fontweight="bold",
                color=P.COMPARTMENT["Malignant epithelial"])
    ax.get_yticklabels()[-1].set_fontweight("bold")

    ax.legend(handles=[Line2D([], [], marker="o", ls="", markersize=5,
                              markerfacecolor=P.COMPARTMENT[c], markeredgecolor="none", label=c)
                       for c in ORDER],
              loc="lower right", ncol=1, handletextpad=0.4, borderpad=0.4, labelspacing=0.3)
    S.header(ax, "Breast cancer, overall (Michailidou 2017, 76,192 cases)")
    return S.save(fig, OUT, "sldsc_breast_rank",
                  note=f"{top_n} first of {len(rows)}, P = {top_p:.2e}")


# ---------------------------------------------------------------------------------------------
# b. four diseases, the same 23 cell types each time
# ---------------------------------------------------------------------------------------------
def panel_b():
    TRAITS = [("Breast cancer", "A_breast_overall_GCST004988"),
              ("Rheumatoid arthritis", "B_rheumatoid_arthritis_GCST90132223"),
              ("Inflammatory bowel disease", "B_inflammatory_bowel_disease_GCST004131"),
              ("Alzheimer's disease", "D_alzheimers_GCST90027158")]
    cells = [c for comp in ORDER for c in COMPARTMENT if COMPARTMENT[c] == comp]

    # taller and with a wider left gutter: at 62 mm the trait names were clipped and the winner
    # labels reached into the row above
    fig, ax = plt.subplots(figsize=(170 * MM, 78 * MM))
    fig.subplots_adjust(left=0.295, right=0.995, top=0.915, bottom=0.40)
    for row, (label, stem) in enumerate(TRAITS):
        p = read(stem)
        yy = len(TRAITS) - 1 - row
        lp = [-math.log10(p[c]) for c in cells]
        ax.scatter(range(len(cells)), [yy] * len(cells),
                   s=[6 + 13 * v for v in lp],
                   color=[P.COMPARTMENT[COMPARTMENT[c]] for c in cells],
                   alpha=0.9, linewidths=0, zorder=3)
        for i, c in enumerate(cells):                      # ring whatever clears correction
            if p[c] < BONF:
                ax.scatter([i], [yy], s=6 + 13 * lp[i], facecolors="none",
                           edgecolors=P.NAVY, linewidths=0.9, zorder=4)
        best = min(cells, key=lambda c: p[c])
        ax.annotate(nice(best), xy=(cells.index(best), yy), xytext=(0, 12),
                    textcoords="offset points", ha="center", fontsize=7.5,
                    fontweight="bold", color=P.COMPARTMENT[COMPARTMENT[best]],
                    path_effects=[pe.withStroke(linewidth=2.6, foreground="white")], zorder=5)

    ax.set_yticks(range(len(TRAITS)))
    ax.set_yticklabels([t for t, _ in TRAITS][::-1], fontsize=8.5)
    ax.set_ylim(-0.75, len(TRAITS) - 0.3)
    ax.set_xticks(range(len(cells)))
    ax.set_xticklabels([nice(c) for c in cells], rotation=45, ha="right")
    ax.set_xlim(-0.8, len(cells) - 0.2)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(length=0)
    for yy in range(len(TRAITS)):
        ax.axhline(yy, color=P.BORDER, lw=0.7, zorder=0)

    ax.legend(handles=[Line2D([], [], marker="o", ls="", markersize=m / 2.6,
                              markerfacecolor=P.GRAYLT, markeredgecolor="none",
                              label=lab)
                       for m, lab in ((5, "$P$ = 0.05"), (9, "$P$ = 1e-5"), (13, "$P$ = 1e-10"))]
                     + [Line2D([], [], marker="o", ls="", markersize=5, markerfacecolor="none",
                               markeredgecolor=P.NAVY, label="clears correction")],
              loc="upper right", bbox_to_anchor=(1.0, 1.16), ncol=4,
              handletextpad=0.35, columnspacing=1.1)
    return S.save(fig, OUT, "sldsc_four_diseases",
                  note="dot area scales with -log10 P; ring marks the Bonferroni survivors")


if __name__ == "__main__":
    panel_a()
    panel_b()
