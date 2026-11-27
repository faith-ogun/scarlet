#!/usr/bin/env python3
"""Builds panels of Figure S9 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from scipy.stats import spearmanr, wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

# TICK AND ROW LABELS NAMING A CELL TYPE ARE BLACK AND CARRY THE FULL NAME, everywhere in this
# 27 September for the reason that a label a reader has to decode is worse than no label, so where
# a name does not fit the PANEL is widened. Marks keep their colours; only TEXT is forced to black.
ROOT = "/path/to/scarlet"
PAN = f"{HERE}/panels"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

COMP = f"{ROOT}/analysis/composition/outputs"
P34 = f"{COMP}/p34_clusterfree_privacy.csv"
P88 = f"{COMP}/p88_within_library_privacy.csv"
P88PN = f"{COMP}/p88_within_library_privacy_pernucleus.csv.gz"
P88B = f"{COMP}/p88b_privacy_provenance.csv"
UMAP = f"{ROOT}/analysis/layer1_accessibility/outputs/s3_hierarchy/f3a_umap_with_barcodes.csv"

# The four compartments exactly as `Figure1/panels/E/build_E_compartment_umaps.py` defines them,
# so a cell type cannot be one compartment in Figure 1 and another here. Luminal_TamR is MALIGNANT
# in that map and is drawn as malignant here even though it ranks with the stroma, because the
# alternative is reclassifying a label to make a sentence true.
MALIG = ["Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR", "Basal_like_EMT",
         "HER2_Epithelial", "HER2_Luminal"]
NORMEPI = ["Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"]
IMMUNE = ["CD4_T", "CD8_T", "Treg", "NK", "B_cell", "Plasma", "DC", "Mast", "Cycling_T",
          "Monocyte", "Macrophage"]
STROMAL = ["Stromal_CAF", "Endothelial"]
CNV_ROWS = ["CNV-malignant", "CNV-non-malignant"]
CNV_SHOW = {"CNV-malignant": "above the copy-number gate",
            "CNV-non-malignant": "below the copy-number gate"}
# the compartment order the rest of the paper uses, so panel d's rows match Figure 1 panel E
CORDER = ["Malignant epithelial", "Normal epithelial", "Stromal", "Immune"]
# the provenance file's names for the same four, in the same order
CKEY = {"Malignant epithelial": "malignant_epi", "Normal epithelial": "normal_epi",
        "Stromal": "stromal", "Immune": "immune"}
# THE UPPER HALF OF RdBu_r, WHICH IS THE SAME COLORMAP AS FIGURE 1C, 2e, 3d, 4b AND S5a, not a
# separate ramp. Effective samples is one-sided, it runs from a floor of 1 upward and has no
# meaningful centre, so it takes ONE HALF of the house diverging ramp rather than a fourth
# sequential map, and it runs in the same direction S5a runs in: MORE IS REDDER. So on panel c the
# SHARED microenvironment is the dark mass and the private malignant territory is the pale
# satellites, which is the house convention and not a choice made here.
#
# ONE DEPARTURE, AND IT IS THE START OF THE RAMP: 0.56 RATHER THAN S5a's 0.50.
# S5a's argument for pure white at the bottom is that a composition of ZERO is an ABSENCE and has
# to read as blank. One effective sample is not an absence: it is the floor of the statistic, it is
# 44% of the atlas, and it is the claim. On a white canvas a pure-white floor turns the malignant
# territory into a hole and a reader's first thought is missing data. Starting six hundredths
# further up the same half leaves the floor as a pale pink, so every nucleus is ink and the
# contrast still runs the house direction. Rendered at 0.50, 0.56 and 0.60 before choosing.
SEQ_ATLAS = LinearSegmentedColormap.from_list(
    "rdbu_r_upper_tint", plt.get_cmap("RdBu_r")(np.linspace(0.56, 1.0, 256)))


def outdir(letter):
    d = os.environ.get("S7_OUT") or f"{PAN}/{letter}"   # 27 Nov 2026: reconstruction override
    os.makedirs(d, exist_ok=True)
    return d


def frame(ax, xlab=None, ylab=None):
    if xlab: ax.set_xlabel(xlab, fontsize=LAB, labelpad=2)
    if ylab: ax.set_ylabel(ylab, fontsize=LAB, labelpad=2)
    ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.4)


def compartment(g):
    """The compartment a P34 row belongs to, or None for the two cluster-free CNV pools."""
    if g in MALIG: return "Malignant epithelial"
    if g in NORMEPI: return "Normal epithelial"
    if g in IMMUNE: return "Immune"
    if g in STROMAL: return "Stromal"
    if g in CNV_ROWS: return None
    raise KeyError(f"{g} is in P34 but in no compartment; the maps have drifted")


def pretty(g):
    """Cell-type labels are drawn with spaces, full length, never abbreviated."""
    return g.replace("_", " ")


def keybar(fig, x, y, colour, text, w=0.026, h=0.010, alpha=1.0):
    """One key entry whose mark is a bar rather than a point, for a range or a span."""
    fig.patches.append(plt.Rectangle((x - w / 2, y - h / 2), w, h, transform=fig.transFigure,
                                     facecolor=colour, alpha=alpha, lw=0, figure=fig))
    fig.text(x + w / 2 + 0.012, y, text, fontsize=AXIS, color=P.INK, va="center")


def keydot(fig, x, y, colour, text, marker="o", size=0.0075, edge=None):
    """One entry of a figure-level key: a mark, then its name in black at 7 pt.

    A SHARED HELPER BECAUSE THE MARK HAS TO MATCH THE PANEL EXACTLY. Panel a distinguishes the two
    cluster-free rows by MARKER SHAPE and not by colour, because colour is already spoken for by
    compartment, so its key has to be able to draw a diamond as easily as a circle.
    """
    if marker == "o":
        fig.patches.append(plt.Circle((x, y), size, transform=fig.transFigure,
                                      facecolor=colour, edgecolor=edge or "none",
                                      lw=0.5 if edge else 0, figure=fig))
    else:
        fig.lines.append(Line2D([x], [y], transform=fig.transFigure, marker=marker,
                                markersize=4.2, markerfacecolor=colour,
                                markeredgecolor=edge or colour, markeredgewidth=0.5,
                                linestyle="none", figure=fig))
    fig.text(x + 0.018, y, text, fontsize=AXIS, color=P.INK, va="center")


# =================================================================================================
# a  THE CONTINUUM. 112 x 96 mm.
# =================================================================================================
def panel_a():
    """All 25 groups ranked by the percentage of nuclei in a neighbourhood of under two patients.

    A LOLLIPOP AND NOT A BAR, AND NOT A HEATMAP. The quantity is a percentage, so it has a real
    zero and a bar would be legitimate; twenty-five bars 3 mm apart is a solid block and the
    ranking, which is the finding, disappears into it. The stem carries the magnitude, the dot
    carries the rank, and twenty-five dots read as a distribution. A heatmap of one column would be
    the same information with the axis thrown away.

    THE PANEL IS 112 mm AND NOT 85 FOR ONE REASON. `Normal Epithelium Mixed` and `CNV-non-malignant`
    are 23 and 17 characters and the house rule is to widen the panel rather than abbreviate, so
    the left margin is MEASURED off the renderer here rather than guessed. At 85 mm the names take
    a third of the canvas and the 0 to 100 axis is left with 40 mm.

    COLOUR IS COMPARTMENT, SHAPE IS BASIS, AND THE TWO ARE INDEPENDENT ON PURPOSE. The file's own
    `basis` column says the 23 cell-type rows are "cluster-derived, context only" and that only the
    two CNV rows are cluster-free, which is the comparison section 7 actually rests on. Encoding
    that in colour would need a fifth hue competing with the four compartments, so it is a diamond
    against a circle, and the two CNV names are the only bold ones on the axis.

    THE TWO ROWS THAT BREAK THE PATTERN ARE DRAWN WHERE THEY FALL. Luminal_TamR is malignant
    epithelial in Figure 1's map and sits at 20.1%, among the stroma. Plasma is immune and sits at
    31.4%, above both stromal labels. Neither is reclassified and neither is annotated on the
    canvas: the ranking puts them where they are, panel d names them, and the legend says what they
    as the malignant label that is genuinely shared.
    """
    d = pd.read_csv(P34)
    assert len(d) == 25, f"P34 should carry 25 groups, found {len(d)}"
    d["comp"] = [compartment(g) for g in d.group]
    d["cf"] = d.basis.str.contains("cluster-free")
    assert int(d.cf.sum()) == 2, "exactly two rows should be cluster-free"
    d = d.sort_values("pct_under_2_effective", ascending=False).reset_index(drop=True)

    # THE LEFT MARGIN IS MEASURED, NOT GUESSED, because the widest name decides it and a guess
    # either crops it or wastes 8 mm of a 112 mm canvas. `printsize.widest` renders the strings on
    # this figure's own renderer, so the answer is in the same inches as the figsize.
    # 27 Nov 2026: S7A_W / S7A_H replot at full width for the supplement; unset, 112 x 96 mm.
    W_MM, H_MM = float(os.environ.get("S7A_W", 112.0)), float(os.environ.get("S7A_H", 96.0))
    fig = plt.figure(figsize=(PS.mm(W_MM), PS.mm(H_MM)))
    # 27 Nov 2026: the two cluster-free pools are named by the copy-number gate they come from,
    # not "malignant", matching the rest of the supplement (the data rows keep their file names)
    names = [CNV_SHOW.get(g, pretty(g)) for g in d.group]
    # the two cluster-free names are drawn bold, so they are measured bold (27 Nov 2026: their new,
    # longer names clipped at the canvas edge when measured in the regular weight)
    lab_in = max(PS.widest(fig, [n for n, cf in zip(names, d.cf) if not cf], AXIS),
                 PS.widest(fig, [n for n, cf in zip(names, d.cf) if cf], AXIS, weight="bold"))
    L = (lab_in + PS.mm(2.2)) / PS.mm(W_MM)
    B, H = 0.170, 0.810
    Wd = 0.962 - L
    ax = fig.add_axes([L, B, Wd, H])

    y = np.arange(len(d))
    for i, r in d.iterrows():
        col = P.NAVY if r.cf else P.COMPARTMENT[r.comp]
        ax.plot([0, r.pct_under_2_effective], [i, i], color=col, lw=0.9, alpha=0.45,
                solid_capstyle="butt", zorder=2)
        ax.plot([r.pct_under_2_effective], [i], marker="D" if r.cf else "o",
                markersize=3.4 if r.cf else 3.0, color=col, markeredgewidth=0, zorder=4,
                linestyle="none")
        # the value is data and belongs on the mark, not in a legend round-trip (rule 8)
        ax.text(r.pct_under_2_effective + 1.8, i, f"{r.pct_under_2_effective:.1f}",
                fontsize=AXIS, va="center", ha="left", color=P.INK, zorder=5)

    ax.set_ylim(len(d) - 0.5, -0.5)
    ax.set_xlim(0, 112)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=AXIS)
    for t, cf in zip(ax.get_yticklabels(), d.cf):
        t.set_color(P.INK)
        if cf: t.set_fontweight("bold")
    frame(ax, "% of nuclei under two effective samples")
    # after `frame`, which sets a length on every axis, or the row names grow a tick dash
    ax.tick_params(axis="y", length=0, pad=2)
    ax.spines["left"].set_visible(False)
    for g in (25, 50, 75, 100):
        ax.axvline(g, color=P.BORDER, lw=0.4, zorder=1)

    # the compartment key, one row of four, then the basis key under it
    for k, c in enumerate(CORDER):
        keydot(fig, 0.030 + 0.240 * k, 0.074, P.COMPARTMENT[c], c.lower())
    keydot(fig, 0.030, 0.026, P.NAVY, "copy-number call, cluster-free", marker="D")
    keydot(fig, 0.420, 0.026, P.GRAY, "cluster-derived label, context only")

    PS.audit(fig, {"cell-type names": AXIS, "percentages": AXIS, "axis": AXIS,
                   "compartment key": AXIS, "basis key": AXIS, "axis label": LAB},
             "S7a the continuum")
    PS.save(fig, f"{outdir('a')}/S7a_privacy_continuum")

    print(f"      {len(d)} groups, {int(d.n.sum()):,} scored nuclei "
          f"({int(d.loc[d.cf, 'n'].sum()):,} in the two cluster-free pools)")
    for c in CORDER:
        v = d[d.comp == c].pct_under_2_effective
        print(f"      {c:22s} {len(v):2d} labels   {v.min():5.2f} to {v.max():5.2f}%   "
              f"median {v.median():5.2f}%")
    for c in CNV_ROWS:
        r = d[d.group == c].iloc[0]
        print(f"      {c:22s} n {int(r.n):7,}  median eff {r.median_effective_samples:6.4f}  "
              f"{r.pct_under_2_effective:5.2f}% under 2")
    mal = d[d.comp == "Malignant epithelial"]
    imm = d[d.comp == "Immune"]
    print(f"      malignant epithelial above 75%: {int((mal.pct_under_2_effective > 75).sum())} "
          f"of {len(mal)}; the exception is "
          f"{', '.join(mal[mal.pct_under_2_effective <= 75].group)} at "
          f"{mal.pct_under_2_effective.min():.2f}%")
    print(f"      immune below 11%: {int((imm.pct_under_2_effective < 11).sum())} of {len(imm)}; "
          f"the exception is {', '.join(imm[imm.pct_under_2_effective >= 11].group)} at "
          f"{imm.pct_under_2_effective.max():.2f}%")


# =================================================================================================
# b  THE WITHIN-LIBRARY PAIRED CONTROL. 58 x 96 mm.
# =================================================================================================
# the two cohorts that clear 100 nuclei of both compartments, under the palette's names
DSET_COL = {"HTAN_WUSTL": P.DATASET["HTAN_WUSTL"], "Regner2025": P.DATASET["Regner_2025"]}
DSET_NAME = {"HTAN_WUSTL": "HTAN WUSTL", "Regner2025": "Regner 2025"}


def panel_b():
    """One line per library, from its malignant median to its immune median, and all 32 run one way.

    THIS IS THE PANEL THE SECTION LIVES OR DIES ON. Every other number in this figure is a global
    statistic computed on an embedding that was never corrected for sample, and a referee's first
    reading of "malignant cells cluster by patient" is "your libraries have batch effects". The
    pairing is the answer because it never leaves a library: same patient, same tube, same
    platform, same run, and cohort and platform are therefore fixed by construction rather than
    adjusted for. A per-library technical signature acts on every nucleus in that library, so it
    moves the two compartments TOGETHER.

    A SLOPEGRAPH AND NOT A VIOLIN, A BOX OR A BAR. The claim is about the sign of a WITHIN-library
    difference, and every unpaired mark erases exactly that. Two violins that overlap would be read
    as a weak effect when in fact the effect is 32 of 32; two that separate would be read as a
    between-group difference, which is the thing the panel exists to rule out. Only a line joining
    a library to itself shows the pairing, and the eye counts 32 lines running one way without
    being told to.

    NO SIGNIFICANCE BRACKET AND NO STARS. The three numbers that matter are in the key, which is
    four short lines rather than a sentence, and a bracket over a paired plot adds a mark that
    means less than the lines already do.

    THE SPEARMAN IS IN THE KEY BECAUSE IT IS THE HALF A READER FORGETS TO ASK FOR. The paired test
    says malignant is lower; the across-library correlation says the two compartments do not track
    each other at all. It is -0.477, and a shared technical signature would put it high and
    positive. Both numbers are needed and neither is drawable on this geometry.
    """
    r = pd.read_csv(P88)
    assert len(r) == 32, f"P88 should carry 32 paired libraries, found {len(r)}"
    st, pw = wilcoxon(r.mal_median, r.imm_median)
    rho, prho = spearmanr(r.mal_median, r.imm_median)
    same = int((r.imm_median > r.mal_median).sum())

    WB, HB = float(os.environ.get("S7B_W", 58)), float(os.environ.get("S7B_H", 96))
    compact = HB < 90           # 27 Nov 2026: a 55 x 68 mm build for main Figure 4
    fig = plt.figure(figsize=(PS.mm(WB), PS.mm(HB)))
    ax = fig.add_axes([15.5 / WB, 26.0 / HB, 37.5 / WB, 39.5 / HB] if compact
                      else [0.300, 0.300, 0.655, 0.672])
    for _, s in r.iterrows():
        col = DSET_COL[s.dataset]
        ax.plot([0, 1], [s.mal_median, s.imm_median], color=col, lw=0.5, alpha=0.75, zorder=2)
        ax.plot([0, 1], [s.mal_median, s.imm_median], marker="o", markersize=1.9, color=col,
                markeredgewidth=0, linestyle="none", zorder=3)
    # THE TWO GROUP MEDIANS ARE RULES AND NOT A THIRD LINE. Drawn as a marker they became a
    # thirty-third library; drawn as a short rule across the column they read as a summary of it.
    # THE VALUE SITS OUTSIDE THE RULE, NOT BESIDE IT. Beside the malignant rule it collided with
    # the y-axis "1" tick label, and beside the immune rule it ran to within 2 mm of the canvas
    # edge on a 58 mm panel. Below the lower rule and above the upper one, both are in free space.
    for x, v, dy, va in ((0, r.mal_median.median(), -0.15, "top"),
                         (1, r.imm_median.median(), +0.15, "bottom")):
        ax.plot([x - 0.21, x + 0.21], [v, v], color=P.INK, lw=1.1, zorder=5,
                solid_capstyle="butt")
        t = ax.text(x, v + dy, f"{v:.3f}", fontsize=AXIS, ha="center", va=va, color=P.INK,
                    fontweight="bold", zorder=6)
        t.set_path_effects([pe.withStroke(linewidth=2.0, foreground="white")])

    ax.set_xlim(-0.52, 1.52)
    ax.set_ylim(0.62, 7.34)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["copy-number\nflagged", "immune"], fontsize=AXIS)  # 27 Nov 2026
    frame(ax, None, "median effective\nsamples in the library" if compact
          else "median effective samples in the library")
    # after `frame`, which sets a length on every axis, or the x ticks come back
    ax.tick_params(axis="x", length=0, pad=3)
    ax.spines["bottom"].set_visible(False)

    # THE TEST KEY IS UNDER THE AXES AND NOT INSIDE THEM. Set in the top-left corner it needed
    # 30 characters of a 38 mm plotting area, so `Wilcoxon W 0, p 7.9e-07` ran to the canvas edge.
    # The panel is tall and narrow and the room is below the columns, which is also where a reader
    # looks after reading the two axis names.
    for k, line in enumerate((f"{same} of {len(r)} libraries",
                              f"paired Wilcoxon W = {st:.0f}, p = {pw:.2g}",
                              f"across-library Spearman = {rho:+.3f}")):
        fig.text(0.030, (15.0 - 3.0 * k) / HB if compact else 0.222 - 0.044 * k, line,
                 fontsize=AXIS, color=P.INK, va="baseline")
    # the cohort key doubles as the library count per cohort, so the n is never a separate sentence
    for k, ds in enumerate(sorted(set(r.dataset))):
        keydot(fig, 0.070, (5.2 - 2.9 * k) / HB if compact else 0.070 - 0.042 * k, DSET_COL[ds],
               f"{DSET_NAME[ds]}, {int((r.dataset == ds).sum())}", size=0.011)

    PS.audit(fig, {"compartment names": AXIS, "medians": AXIS, "test key": AXIS,
                   "cohort key": AXIS, "axis label": LAB}, "S7b within-library pairing")
    PS.save(fig, f"{outdir('b')}/S7b_within_library_pairing")

    print(f"      {len(r)} libraries ({', '.join(f'{DSET_NAME[k]} {v}' for k, v in
                                                 r.dataset.value_counts().items())})")
    print(f"      malignant median of medians {r.mal_median.median():.3f}   "
          f"immune {r.imm_median.median():.3f}")
    print(f"      malignant median % under 2  {r.mal_pct_u2.median():.1f}   "
          f"immune {r.imm_pct_u2.median():.1f}")
    print(f"      paired Wilcoxon W {st:.0f}, p {pw:.3g}   "
          f"across-library Spearman {rho:+.3f}, p {prho:.3g}")
    print(f"      libraries where malignant is more private: {same} of {len(r)}   "
          f"smallest compartment {int(min(r.n_mal.min(), r.n_imm.min())):,} nuclei")


# =================================================================================================
# c  THE GEOMETRY. 85 x 72 mm.
# =================================================================================================
def panel_c():
    """The atlas embedding, every nucleus coloured by its own effective-sample count.

    WHY A RECOLOURED EMBEDDING AND NOT A DISTRIBUTION. Panel a is already the distribution, twenty
    five times over. What neither a nor b can show is that privacy has a LOCATION: the low values
    are not scattered through the atlas, they occupy territory, and the territory is the malignant
    epithelium. It is the "same map, new variable" grammar Iglesia 1f-h and Regner 1C/1F use, and
    it is the panel a reader remembers.

    THE RAMP IS THE UPPER HALF OF RdBu_r AND IT RUNS THE SAME WAY S5a RUNS, more is redder. So the
    SHARED microenvironment is the dark red mass and the private malignant territory is the pale
    satellites around it. See SEQ_ATLAS above for the one departure, which is that the pale end is
    a tint rather than pure white so that the satellites are ink and not holes.

    CLIPPED AT THE 95th PERCENTILE AND THE BAR SAYS SO. The statistic reaches 25 effective samples
    on a handful of nuclei while the median is 2.4, so an unclipped scale spends four fifths of its
    range on the top percent and flattens everything the panel is about. The 95th percentile is the
    project's clip, the same one every signed heatmap in this paper uses, and `extend="max"` on the
    bar is what makes it visible rather than silent.

    RASTERISED, AND THE DRAW ORDER IS SHUFFLED. Half a million vector points is an unopenable PDF,
    and drawing in file order paints whole samples one after another, so the last sample drawn
    would look like the densest.

    THE JOIN IS REPORTED AND NOT ASSUMED. The embedding carries 511,503 nuclei and the per-nucleus
    score 511,502, the one difference being a Luminal_TamR nucleus with no CNV score. The builder
    prints the rate and asserts it is above 99.9%; anything lower means the two files have drifted
    apart and the panel has holes in it.
    """
    pn = pd.read_csv(P88PN, usecols=["cell", "celltype_v3", "eff_samples"])
    um = pd.read_csv(UMAP, usecols=["cell", "UMAP1", "UMAP2", "celltype_v3"])
    j = um.merge(pn[["cell", "eff_samples"]], on="cell", how="left")
    rate = 100.0 * j.eff_samples.notna().mean()
    assert rate > 99.9, f"the join is only {rate:.3f}% complete; the two files have drifted"
    miss = j[j.eff_samples.isna()]
    d = j.dropna(subset=["eff_samples"]).sample(frac=1.0, random_state=0)

    hi = float(np.percentile(d.eff_samples, 95))
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(72)))
    ax = fig.add_axes([0.020, 0.205, 0.960, 0.775])
    sc = ax.scatter(d.UMAP1, d.UMAP2, c=d.eff_samples, cmap=SEQ_ATLAS,
                    norm=Normalize(vmin=1.0, vmax=hi), s=0.30, linewidths=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

    # THE BAR IS HORIZONTAL AND SITS UNDER THE DRAWING, as in S5a. Vertical it needs its tick
    # labels and a 48-character caption in the right margin, which at 85 mm either crops the
    # caption or takes 14 mm off an embedding that is already square.
    cax = fig.add_axes([0.075, 0.085, 0.330, 0.026])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal", extend="max")
    cb.set_ticks([1, int(hi // 2), int(hi)])
    cb.ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
    cb.outline.set_linewidth(0.4)
    fig.text(0.075, 0.130, "effective samples among the 30 nearest neighbours", fontsize=AXIS,
             color=P.INK, va="baseline")
    # THE COUNT GOES IN THE BOTTOM RIGHT CORNER, not under the bar: under it, left-aligned, it ran
    # straight through the bar's own 1 / 4 / 9 tick labels, which are the only numbers on the
    # panel. The bar occupies the left 41% of the width, so the corner beside it is free.
    fig.text(0.975, 0.030, f"{len(d):,} nuclei", fontsize=AXIS, color=P.GRAY, va="baseline",
             ha="right")

    PS.audit(fig, {"colourbar": AXIS, "bar caption": AXIS, "nuclei count": AXIS},
             "S7c privacy on the embedding")
    PS.save(fig, f"{outdir('c')}/S7c_privacy_on_embedding")

    print(f"      embedding {len(um):,} nuclei, per-nucleus score {len(pn):,}, "
          f"joined {int(j.eff_samples.notna().sum()):,}")
    print(f"      JOIN RATE {rate:.4f}%   unjoined {len(miss)} "
          f"({', '.join(miss.celltype_v3.unique()) if len(miss) else 'none'})")
    print(f"      effective samples: min {d.eff_samples.min():.3f}  median "
          f"{d.eff_samples.median():.3f}  95th pct {hi:.3f}  max {d.eff_samples.max():.3f}")
    print(f"      colour scale 1.0 to {hi:.2f}, extended above; "
          f"{100 * (d.eff_samples < 2).mean():.2f}% of the atlas is under two")


# =================================================================================================
# d  WHAT IT IS NOT. 85 x 72 mm.
# =================================================================================================
def panel_d():
    """The published tricolour against the distribution that replaced it, one row per compartment.

    THE CHART TYPE IS A POINT AGAINST A DISTRIBUTION, AND THAT IS THE WHOLE ARGUMENT. The obvious
    drawing is a dumbbell, old value against new value, and it would be a lie: the statistic that
    replaced the tricolour HAS NO COMPARTMENT-LEVEL VALUE. P34 reports one number per cell-type
    label, so a compartment is a spread and not a point. Drawing a spread against a point is
    therefore not a presentational choice, it is the finding: the tricolour replaced a distribution
    with a point, and every one of the three errors below is an error of doing that.

    THE THREE ERRORS, EACH DRAWN RATHER THAN WRITTEN.
      1. The stromal row was published as 0.00%. Under the replacement its two labels are at 20.2%
         and 28.7%, so the square sits at the left edge and the bar it should be inside is a third
         of the way across the panel. P38 closed the Regner 2021 comparison on that 0.00% and the
         corrected numbers move SCARLET TOWARDS Regner rather than away from it.
      2. Plasma, an immune label, is at 31.4% and is MORE private than either stromal label. The
         immune row's bar therefore reaches further right than the stromal row's, which is the
         opposite of the ordering the tricolour asserts, and it is visible without reading a number.
      3. The normal epithelium was never in the tricolour. It was computed, at 7.74%, and three of
         the four compartments were quoted. Its square is drawn in OUTLINE GREY rather than black,
         which is the one distinction the panel needs and costs no words.

    A HOLLOW SQUARE FOR THE OLD STATISTIC AND FILLED DOTS FOR THE NEW, because they are not the
    same measurement and must not look like two draws of one. The square is the CLUSTER statistic,
    the percentage of a compartment's nuclei whose Leiden cluster has under two effective samples.
    The dots are the CLUSTER-FREE statistic, per label, k = 50 nearest neighbours. Same units, same
    axis, different objects, and P34 superseded the cluster version hours after it was published.

    ONLY THREE DOTS ARE NAMED. Twenty-three names inside a 72 mm panel is panel a again. The three
    that carry the three errors are named in full and in black, and the rest are the distribution
    they sit in.
    """
    d = pd.read_csv(P34)
    d["comp"] = [compartment(g) for g in d.group]
    prov = pd.read_csv(P88B)
    pub = prov[(prov.block == "headline_cluster") & (prov.statistic == "pct_under_2")]
    pub = dict(zip(pub.stratum, pub.recomputed))
    # the tricolour quoted three of the four; `recorded` is empty for the one it left out
    published = set(prov[(prov.block == "headline_cluster") & (prov.statistic == "pct_under_2")
                         & prov.recorded.notna()].stratum)
    assert published == {"malignant_epi", "immune", "stromal"}, (
        f"the published tricolour should be three compartments, found {sorted(published)}")

    # the three dots that carry the three errors
    NAMED = {"Stromal_CAF", "Plasma", "Normal_Epithelium_Mixed"}

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(72)))
    names = [c.replace(" ", "\n") if False else c for c in CORDER]
    lab_in = PS.widest(fig, names, AXIS)
    L = (lab_in + PS.mm(2.2)) / PS.mm(85.0)
    ax = fig.add_axes([L, 0.230, 0.955 - L, 0.700])

    for i, c in enumerate(CORDER):
        v = d[d.comp == c].sort_values("pct_under_2_effective")
        col = P.COMPARTMENT[c]
        lo, hi_ = v.pct_under_2_effective.min(), v.pct_under_2_effective.max()
        # the span is a capsule behind the dots, so an overlapping pair still reads as a range
        ax.plot([lo, hi_], [i, i], color=col, lw=2.6, alpha=0.22, solid_capstyle="round", zorder=2)
        ax.plot(v.pct_under_2_effective, [i] * len(v), marker="o", markersize=2.8, color=col,
                markeredgewidth=0, linestyle="none", zorder=4)
        # the old statistic, hollow: black where the tricolour quoted it, grey where it did not
        key = CKEY[c]
        edge = P.INK   # 27 Nov 2026: one style for every compartment; the key names the method
        ax.plot([pub[key]], [i], marker="s", markersize=4.6, markerfacecolor="white",
                markeredgecolor=edge, markeredgewidth=0.8, linestyle="none", zorder=6)
        # ANCHORED LEFT WHENEVER THE VALUE IS NEAR ZERO. Centred, the stromal 0.00 and the immune
        # 0.84 hung off the left of the axes and sat on the compartment names.
        ha = "left" if pub[key] < 8 else "center"
        t = ax.text(pub[key], i - 0.11, f"{pub[key]:.2f}",
                    fontsize=AXIS, ha=ha, va="bottom",
                    color=edge, zorder=7)
        t.set_path_effects([pe.withStroke(linewidth=1.8, foreground="white")])
        for _, row in v.iterrows():
            if row.group not in NAMED:
                continue
            # NAMED UNDER THE ROW AND ANCHORED LEFT AT THE DOT, never centred on it.
            # `Normal Epithelium Mixed  12.25` is 36 mm at 7 pt against a 62 mm axis, so centred on
            # a dot at 12% it hung 8 mm off the left edge of the axes and over the row names.
            x0 = row.pct_under_2_effective
            tt = ax.text(max(x0 - 2.0, 0.0), i + 0.15,
                         f"{pretty(row.group)}  {x0:.2f}", fontsize=AXIS,
                         ha="left", va="top", color=P.INK, zorder=7)
            tt.set_path_effects([pe.withStroke(linewidth=2.0, foreground="white")])

    ax.set_ylim(len(CORDER) - 0.52, -0.52)
    ax.set_xlim(-4, 104)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_yticks(np.arange(len(CORDER)))
    ax.set_yticklabels(CORDER, fontsize=AXIS)
    for t in ax.get_yticklabels():
        t.set_color(P.INK)
    frame(ax, "% of nuclei under two effective samples")
    ax.tick_params(axis="y", length=0, pad=2)
    ax.spines["left"].set_visible(False)
    for g in (25, 50, 75, 100):
        ax.axvline(g, color=P.BORDER, lw=0.4, zorder=1)

    keydot(fig, 0.050, 0.092, "white", "cluster-based, one value", marker="s", edge=P.INK)
    fig.text(0.068, 0.040, "per compartment", fontsize=AXIS, color=P.INK, va="center")
    # THE RANGE ENTRY IS A BAR AND NOT A DOT. Drawn as a dot it was the same mark as the entry
    # above it in the same size and colour, so the key claimed two things and showed one.
    keydot(fig, 0.555, 0.092, P.GRAY, "cluster-free, one label", size=0.0050)
    keybar(fig, 0.560, 0.040, P.GRAY, "range across its labels", alpha=0.30)

    PS.audit(fig, {"compartment names": AXIS, "label names": AXIS, "published values": AXIS,
                   "key": AXIS, "axis label": LAB}, "S7d what the tricolour got wrong")
    PS.save(fig, f"{outdir('d')}/S7d_tricolour_corrected")

    for c in CORDER:
        v = d[d.comp == c]
        k = CKEY[c]
        print(f"      {c:22s} published {pub[k]:7.4f}%"
              f"{'' if k in published else '  NEVER PUBLISHED'}"
              f"   cluster-free {v.pct_under_2_effective.min():5.2f} to "
              f"{v.pct_under_2_effective.max():5.2f}% over {len(v)} labels")
    for g in sorted(NAMED):
        r = d[d.group == g].iloc[0]
        print(f"      {g:24s} {r.pct_under_2_effective:5.2f}%  median eff "
              f"{r.median_effective_samples:6.4f}  n {int(r.n):,}  ({r.comp})")
    st = d[d.comp == "Stromal"].pct_under_2_effective
    print(f"      Plasma at {d.loc[d.group == 'Plasma', 'pct_under_2_effective'].iloc[0]:.2f}% is "
          f"above BOTH stromal labels, {st.min():.2f} and {st.max():.2f}%")


if __name__ == "__main__":
    want = sys.argv[1:] or ["a", "b", "c", "d"]
    for L in want:
        {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d}[L]()
