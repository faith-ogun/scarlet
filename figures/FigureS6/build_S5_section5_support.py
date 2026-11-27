#!/usr/bin/env python3
"""Builds panels of Figure S6 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

# TICK AND ROW LABELS ARE BLACK, NOT THE CELL-TYPE COLOUR, everywhere in this figure, matching
# Figure 4. The palette is built for filled marks on white and several entries are pale at 7 pt.
# Fills, chips and dots keep their colours; only TEXT changes.
ROOT = "/path/to/scarlet"
PAN = f"{HERE}/panels"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

CUR = "TissueType_curated__SEE_README_whitelist_is_source_of_truth"
CPM = f"{ROOT}/analysis/alphagenome/outputs/peak_activity_by_celltype_v3_CPM.tsv.gz"
ANN = f"{ROOT}/analysis/layer4_tumour_normal/outputs/annotated"
GM = f"{ROOT}/analysis/reactivation/outputs/s5d_regner_group_means.csv"
RNA = f"{ROOT}/build/annotation_rna/outputs"

# the six epithelial labels, in the compartment order Figure 4f uses
EPI = ["Basal_Myoepithelial", "Normal_Myoepithelial", "Normal_Epithelium_Mixed",
       "Luminal", "Luminal_Proliferating", "Luminal_AR_high"]
LUM3 = ["Luminal", "Luminal_Proliferating", "Luminal_AR_high"]
MYO3 = ["Basal_Myoepithelial", "Normal_Myoepithelial", "Normal_Epithelium_Mixed"]
# the four released Layer4b sets, as (label in the DAR filename, arm, row name)
SETS = [("Luminal", "Tumour", "Luminal\ngained"), ("Luminal", "Normal", "Luminal\nlost"),
        ("Normal_Myoepithelial", "Tumour", "Myoepithelial\ngained"),
        ("Normal_Myoepithelial", "Normal", "Myoepithelial\nlost")]
NBIN, NPERM, NPERM_OVERLAP = 20, 300, 500
# THE UPPER HALF OF RdBu_r, WHICH IS THE SAME COLORMAP AS FIGURE 1C, 2e, 3d AND 4b, not a
# separate ramp. This panel drew a bespoke white-to-navy first and then `P.SEQ_RED`, and both were
# WHITE, and SEQ_RED starts at #FBEDEF, a pale pink, so an empty cell and a 5% cell look alike.
# RdBu_r is essentially white at its midpoint, so its upper half runs white to deep red and a zero
# cell is genuinely blank. A fraction is one-sided, so it takes one half of the house diverging
# ramp rather than a different ramp; Figure 3d does exactly this for the same reason.
SEQ_HOUSE = LinearSegmentedColormap.from_list(
    "rdbu_r_upper", plt.get_cmap("RdBu_r")(np.linspace(0.5, 1.0, 256)))


def outdir(letter):
    d = os.environ.get("S5_OUT") or f"{PAN}/{letter}"   # 27 Nov 2026: final production override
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


def signed_heatmap(ax, M, cmap="RdBu_r"):
    """The house recipe for every signed matrix in this paper, and it is not negotiable.

    RdBu_r on a TwoSlopeNorm centred at zero, with the limit clipped to the 95th percentile of
    the absolute values so one extreme cell cannot flatten the rest. Figure 1c, Figure 2e,
    Figure 3d and Figure 4f all do exactly this; a fourth palette in a fifth figure would make
    the set unreadable as a set.
    """
    lim = float(np.nanpercentile(np.abs(M), 95))
    im = ax.pcolormesh(M, cmap=cmap, norm=TwoSlopeNorm(vcenter=0, vmin=-lim, vmax=lim),
                       edgecolors="white", linewidth=0.6)
    ax.invert_yaxis()
    ax.tick_params(length=0, pad=2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    return im, lim


def head(ax, x, lines):
    """A stacked column heading above an inverted-y heatmap, first line on top.

    THE AXES ARE INVERTED so a MORE negative y is HIGHER, which put the second line above the
    first on the first render of panels c and d. Written once, here, so it cannot happen twice.
    Three short lines beat two long ones: `minus Normal Myoepithelial` is 26 characters and about
    32 mm at 7 pt, wider than any column in either panel, and the headings collided.
    """
    n = len(lines)
    for k, s in enumerate(lines):
        ax.text(x, -0.32 - 0.32 * (n - 1 - k), s, fontsize=AXIS, ha="center", va="bottom",
                color=P.INK if k == 0 else P.GRAY)


def cbar(fig, im, rect, label, extend="both"):
    cax = fig.add_axes(rect)
    cb = fig.colorbar(im, cax=cax, extend=extend)
    cb.set_label(label, fontsize=AXIS, labelpad=2)
    cb.ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
    cb.outline.set_linewidth(0.4)
    return cb


# =================================================================================================
# a  THE COMPOSITION SHIFT, PER SAMPLE. 85 x 64 mm.
# =================================================================================================
def _tissue_by_sample():
    """The curated tissue call, with the raw column as a fallback, exactly as Figure 4 does it.

    `TissueType_curated__SEE_README_whitelist_is_source_of_truth` is the source of truth and it
    deliberately refuses to call five HTAN samples, which is why the fallback exists and why
    `Unknown` is a real value rather than a missing one. Nothing here silently becomes Tumour.
    """
    m = pd.read_csv(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv")
    m["tissue"] = (m[CUR].fillna("").str.strip().replace("", pd.NA)
                   .fillna(m["TissueType"].str.strip()))
    return dict(zip(m["Sample"], m["tissue"]))


MIN_EPI = 50   # the same 50-nucleus floor Layer 4b and the within-Regner control use


def panel_a():
    """Per-sample epithelial composition of the two arms of the pooled contrast.

    WHAT FIGURE 4a CANNOT SHOW AND THIS MUST. Figure 4a is an embedding and quotes one number,
    the 46.6-point shift on Luminal. Every composition percentage in a cohort this unbalanced is
    open to the same objection: HTAN_WUSTL contributes 90,115 of the 240,375 epithelial nuclei and
    Bhat-Nakshatri 56,385, so two datasets could in principle carry both arms between them. The
    answer is to draw every sample as its own column and let the reader count.

    A HEATMAP OF FRACTIONS, NOT A STACKED BAR. A stacked bar per sample shows composition too, but
    the six segments move against each other and the eye cannot follow one label across 72
    columns. Rows fixed to labels makes the comparison the panel exists for, "is this row dark in
    one block and pale in the other", a single horizontal sweep.

    THE 50-NUCLEUS FLOOR IS NOT COSMETIC. Eight samples have fewer than 50 epithelial nuclei and
    one has a single nucleus, whose composition is by construction 100% of one label. Drawn, those
    columns are the darkest cells in the panel and carry no information at all. The floor is the
    same one Layer 4b and the within-Regner control already use, so it is the project's floor
    rather than one chosen here, and the pooled 46.6-point shift is unchanged by applying it.

    THE SAMPLES ARE NOT LABELLED AND THAT IS DELIBERATE. Seventy-two columns in 85 mm is 0.7 mm
    each; at 170 mm it is still under 2 mm, and a 7 pt name rotated upright needs about 2.5 mm.
    27 September for the better reason: a label a reader has to decode is worse than no label.
    The column order is stated in the legend and the two tissue blocks are marked on the strip.
    """
    epi_cols = ["Sample", "celltype_v3", "Dataset"]
    c = pd.read_csv(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv",
                    usecols=epi_cols)
    c["tissue"] = c["Sample"].map(_tissue_by_sample())
    epi = c[c.celltype_v3.isin(EPI) & c.tissue.isin(["Tumour", "Normal"])]

    tab = pd.crosstab(epi.Sample, epi.celltype_v3).reindex(columns=EPI).fillna(0.0)
    n = tab.sum(axis=1)
    keep = n[n >= MIN_EPI].index
    tab, n = tab.loc[keep], n[keep]
    frac = tab.div(n, axis=0)
    meta = epi.drop_duplicates("Sample").set_index("Sample").loc[keep, ["tissue", "Dataset"]]
    # within tissue, by dataset, then by luminal-family fraction so each dataset block is ordered
    # by the quantity the panel is about rather than by an accident of sample naming
    lumf = frac[LUM3].sum(axis=1)
    order = (pd.DataFrame({"tissue": meta.tissue, "dataset": meta.Dataset, "lum": lumf})
             .sort_values(["tissue", "dataset", "lum"], ascending=[True, True, False]).index)
    frac, meta, n = frac.loc[order], meta.loc[order], n[order]
    M = frac[EPI].to_numpy().T
    # TWO SEPARATE MATRICES, NOT ONE WITH A MASKED STRIPE. The first attempt inserted masked
    # columns, but pcolormesh still draws the cell border on a masked cell, so the gap came out as
    # three empty boxes that read as part of the matrix and invited the question of what those
    # offset between them leaves genuine blank canvas, which is what a gap should be.
    nnorm = int((meta.tissue == "Normal").sum())
    GAPN = 3
    ns = M.shape[1] + GAPN

    # THE COLOURBAR IS HORIZONTAL AND SITS UNDER THE BODY. Vertical, it needs its tick labels
    # and its own caption in the right margin, and at 85 mm that either crops them or takes
    # 12 mm off the 72 sample columns, which are 0.7 mm wide to begin with.
    # 27 Nov 2026: S5A_W_MM widens the panel keeping every millimetre offset; unset it is 110 mm
    WA = float(os.environ.get("S5A_W_MM", 110.0)); sx = 110.0 / WA
    fig = plt.figure(figsize=(PS.mm(WA), PS.mm(74)))
    L, B, W, H = 0.290 * sx, 0.320, 1.0 - 0.310 * sx, 0.505
    ka = (0.690 * 110.0) / (W * WA)
    ax = fig.add_axes([L, B, W, H])
    # EVERY CELL GETS A BORDER. Without one an empty cell and a nearly-empty cell look the same,
    # which is the distinction this panel exists to show.
    kw = dict(cmap=SEQ_HOUSE, vmin=0, vmax=1, edgecolors=P.INK, linewidth=0.18)
    im = ax.pcolormesh(np.arange(nnorm + 1), np.arange(len(EPI) + 1), M[:, :nnorm], **kw)
    ax.pcolormesh(np.arange(nnorm + GAPN, ns + 1), np.arange(len(EPI) + 1), M[:, nnorm:], **kw)
    ax.set_xlim(0, ns); ax.set_ylim(0, len(EPI))
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks(np.arange(len(EPI)) + 0.5)
    ax.set_yticklabels([l.replace("_", " ") for l in EPI], fontsize=AXIS)
    for t in ax.get_yticklabels():
        t.set_color(P.INK)
    ax.tick_params(axis="y", length=0, pad=8.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    # the Figure 3 cell-type key, kept as a chip so the row names can stay one colour
    for i, l in enumerate(EPI):
        ax.add_patch(Rectangle((-0.030 * ka * ns, i + 0.24), 0.019 * ka * ns, 0.52, clip_on=False,
                               facecolor=P.CELLTYPE[l], lw=0, zorder=5))

    # the tissue strip, and the dataset strip under it. Two strips because the objection has two
    # halves: one sample carrying the shift, and one cohort carrying it.
    tis = fig.add_axes([L, 0.888, W, 0.030])
    dat = fig.add_axes([L, 0.851, W, 0.030])
    for a_ in (tis, dat):
        a_.set_xlim(0, ns); a_.set_ylim(0, 1); a_.set_xticks([]); a_.set_yticks([])
        for sp in a_.spines.values():
            sp.set_visible(False)
    # THE STRIPS SKIP THE SPACER TOO. The body now carries GAPN masked columns at the boundary,
    # so a strip drawn on the original column index would drift out of register with it by three
    # columns for every sample after the cut.
    def xof(j):
        return j if j < nnorm else j + GAPN
    for j, s in enumerate(order):
        x = xof(j)
        tis.add_patch(Rectangle((x, 0), 1, 1, facecolor=P.TISSUE[meta.tissue[s]], lw=0))
        dat.add_patch(Rectangle((x, 0), 1, 1, facecolor=DSET_COL[meta.Dataset[s]], lw=0))
    # THE TWO BLOCKS ARE NAMED IN TWO WORDS, NOT SEVEN. "Normal tissue, 24 samples" is 31 mm of
    # text over a 17 mm block, so the two captions overlapped in the middle of the strip on the
    # first render. The sample counts are in the printout and the legend.
    for t, col in (("Normal", P.TISSUE["Normal"]), ("Tumour", P.TISSUE["Tumour"])):
        ix = np.array([xof(j) for j in np.where(meta.tissue.to_numpy() == t)[0]])
        tis.text(ix.mean() + 0.5, 1.30, f"{t.lower()}, {len(ix)}", fontsize=AXIS,
                 color=col, ha="center", va="bottom", fontweight="bold")
    # the gap itself is the boundary now, so no rule is drawn through it

    # THE BAR SITS UNDER THE ROW LABELS AND ITS CAPTION SITS UNDER THE BAR. To the right of the
    # bar the caption had 21 mm of canvas and needs 50, so it was cropped; below the bar and
    # left-aligned it uses the empty corner the row labels leave.
    cax = fig.add_axes([0.035 * sx, 0.196, 0.205 * sx, 0.023])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_ticks([0, 0.5, 1])
    cb.ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
    cb.outline.set_linewidth(0.4)
    # the caption goes ABOVE the bar: below it, the bar's own 0.0 / 0.5 / 1.0 sit in the way
    # 27 Nov 2026: the denominator is the sample's nuclei in these six states, said on the panel
    fig.text(0.035 * sx, 0.238, "fraction of the sample's nuclei in the six states", fontsize=AXIS,
             color=P.INK, va="baseline")

    # the dataset key, two rows under the body, because six names will not sit on one at 85 mm
    for k, d in enumerate(sorted(set(meta.Dataset))):
        x, y = (0.045 + 0.320 * (k % 3)) * sx, 0.085 - 0.052 * (k // 3)
        fig.patches.append(plt.Rectangle((x, y), 0.020 * sx, 0.022, transform=fig.transFigure,
                                         facecolor=DSET_COL[d], lw=0, figure=fig))
        fig.text(x + 0.028 * sx, y + 0.005, DSET_NAME[d], fontsize=AXIS, color=P.INK)

    PS.audit(fig, {"cell-type names": AXIS, "tissue blocks": AXIS, "dataset key": AXIS,
                   "colourbar": AXIS}, "S5a per-sample composition")
    PS.save(fig, f"{outdir('a')}/S5a_per_sample_composition")

    t = pd.crosstab(epi.celltype_v3, epi.tissue).reindex(EPI)
    d = 100 * t["Tumour"] / t["Tumour"].sum() - 100 * t["Normal"] / t["Normal"].sum()
    print(f"      {len(epi):,} epithelial nuclei, {ns} samples at the {MIN_EPI}-nucleus floor "
          f"({int((meta.tissue == 'Normal').sum())} normal, {int((meta.tissue == 'Tumour').sum())} tumour)")
    for l in EPI:
        print(f"      {l:26s} normal {100 * t.loc[l, 'Normal'] / t['Normal'].sum():5.1f}%   "
              f"tumour {100 * t.loc[l, 'Tumour'] / t['Tumour'].sum():5.1f}%   shift {d[l]:+6.1f}")
    for t_ in ("Normal", "Tumour"):
        v = lumf[meta.tissue == t_]
        print(f"      luminal-family fraction, {t_.lower():7s} samples: median {v.median():.3f}, "
              f"range {v.min():.3f} to {v.max():.3f}")


# the six discovery datasets, under the names `cellcoldata_v511503.csv` uses rather than the
# palette's. ENCODE_2021 and Regner2025 are the same cohorts as ENCODE_Zhang and Regner_2025.
DSET_COL = {"BhatNakshatri_2024": P.DATASET["BhatNakshatri_2024"],
            "ENCODE_2021": P.DATASET["ENCODE_Zhang"],
            "Fang_2024": P.DATASET["Fang_2024"],
            "HTAN_WUSTL": P.DATASET["HTAN_WUSTL"],
            "Kumegawa_2022": P.DATASET["Kumegawa_2022"],
            "Regner2025": P.DATASET["Regner_2025"]}
DSET_NAME = {"BhatNakshatri_2024": "Bhat-Nakshatri 2024", "ENCODE_2021": "ENCODE 2021",
             "Fang_2024": "Fang 2024", "HTAN_WUSTL": "HTAN WUSTL",
             "Kumegawa_2022": "Kumegawa 2022", "Regner2025": "Regner 2025"}


# =================================================================================================
# b  WHY THERE IS NO TRAJECTORY PANEL. 85 x 72 mm.
# =================================================================================================
def eta2(y, g):
    """Proportion of the variance of y explained by the grouping g, the one-way ANOVA quantity."""
    y = np.asarray(y, dtype=float)
    g = np.asarray(g)
    gm = y.mean()
    ssb = sum(int((g == lv).sum()) * (y[g == lv].mean() - gm) ** 2 for lv in np.unique(g))
    return ssb / float(((y - gm) ** 2).sum())


def panel_b():
    """The Regner-only epithelial embedding, drawn twice, and the second drawing is the answer.

    THE PANEL IS A NEGATIVE AND IT HAS TO BE, because the positive was attempted and exported.
    Job 5261256 ran 100 minutes and produced a genuinely better embedding than the atlas one: a
    fresh LSI on 52,684 Regner epithelial nuclei alone, on which the myoepithelial labels sit at
    UMAP1 -6 to -4 and the luminal labels at +1.7 to +4.1. The lineage axis is there. What is not
    there is a tumour axis that can be separated from a patient axis.

    THE RIGHT-HAND DRAWING IS COLOURED BY SAMPLE ON A TWO-RAMP SCHEME, GREENS FOR THE FOUR
    NORMAL-TISSUE DONORS AND REDS FOR THE TWELVE TUMOUR ONES, which is the whole argument in one
    image. If sample and tissue were separable the greens and reds would interleave inside the
    patient clumps. They cannot, because every Regner sample is entirely one tissue: tumour and
    normal breast come from DIFFERENT PEOPLE in this cohort, so no patient contributes to both
    arms and sample-centring drives the tissue eta squared to exactly 0.000 by construction.

    A SINGLE COLOURED-BY-TISSUE DRAWING WAS THE FIRST VERSION AND IT ARGUED THE WRONG WAY. Two
    tinted clouds with a visible offset look like a result; the 2.5-unit centroid shift inside
    Luminal is real. Only the side-by-side shows that the same structure is better explained by
    who the nucleus came from, which is what the eta squared values under each drawing say.

    NO SAMPLE KEY. Sixteen donor names would take more room than the drawings and the reader does
    not need to know which clump is Patient 12. What matters is that there ARE clumps and that
    their colour families do not mix.
    """
    u = pd.read_csv(f"{ROOT}/analysis/layer4_tumour_normal/outputs/f4g_regner_epi_umap.csv")
    order = [l for l in EPI if l in set(u.celltype_v3)]
    # samples sorted so the two ramps walk through the donors in a stable order
    samp = sorted(u["sample"].unique(),
                  key=lambda s: (u.loc[u["sample"] == s, "tissue"].iloc[0], s))
    tis = {s: u.loc[u["sample"] == s, "tissue"].iloc[0] for s in samp}
    nnorm = sum(1 for s in samp if tis[s] == "Normal")
    greens = plt.get_cmap("Greens")(np.linspace(0.45, 0.92, nnorm))
    reds = plt.get_cmap("Reds")(np.linspace(0.35, 0.92, len(samp) - nnorm))
    scol, gi, ri = {}, 0, 0
    for s in samp:
        if tis[s] == "Normal":
            scol[s] = greens[gi]; gi += 1
        else:
            scol[s] = reds[ri]; ri += 1

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(72)))
    sh = u.sample(frac=1.0, random_state=0)      # draw order must not encode the colour
    for k, by in enumerate(("celltype_v3", "sample")):
        ax = fig.add_axes([0.020 + 0.495 * k, 0.395, 0.465, 0.575])
        col = ([P.CELLTYPE[c] for c in sh.celltype_v3] if by == "celltype_v3"
               else [scol[s] for s in sh["sample"]])
        ax.scatter(sh["UMAP1"], sh["UMAP2"], s=0.35, c=col, linewidths=0, rasterized=True,
                   alpha=0.70)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        e1, e2 = eta2(u.UMAP1, u[by]), eta2(u.UMAP2, u[by])
        name = "cell type" if by == "celltype_v3" else "sample"
        # A WHITE HALO, because the corner is not empty in either drawing: the tumour-donor
        # island in the right-hand one reaches the top right and the myoepithelial block in the
        # left-hand one reaches the second line.
        for t in (ax.text(0.02, 0.985, name, transform=ax.transAxes, fontsize=AXIS, va="top",
                          ha="left", color=P.INK, fontweight="bold"),
                  ax.text(0.02, 0.925, f"eta$^2$ {e1:.3f} on UMAP1\neta$^2$ {e2:.3f} on UMAP2",
                          transform=ax.transAxes, fontsize=AXIS, va="top", ha="left",
                          color=P.GRAY, linespacing=1.35)):
            t.set_path_effects([pe.withStroke(linewidth=1.8, foreground="white")])
    # TISSUE IS THE COMPARATOR BOTH DRAWINGS ARE AGAINST, so its value is stated once, as a
    # footer. Placed between the two drawings on the first render it ran straight through the
    # word "sample" and off the right edge of the canvas.
    et1, et2 = eta2(u.UMAP1, u.tissue), eta2(u.UMAP2, u.tissue)
    fig.text(0.020, 0.028, f"tissue eta$^2$ {et1:.3f} on UMAP1 and {et2:.3f} on UMAP2",
             fontsize=AXIS, color=P.GRAY, ha="left", va="baseline")

    # THE CELL-TYPE KEY IS TWO COLUMNS OF THREE, NOT THREE OF TWO. "Normal Epithelium Mixed" is
    # 23 characters, about 28 mm at 7 pt, and a third of 85 mm is 28 mm before the dot and the
    # gap, so the third column ran off the canvas.
    for i, l in enumerate(order):
        x, y = 0.030 + 0.500 * (i // 3), 0.315 - 0.058 * (i % 3)
        fig.patches.append(plt.Circle((x, y + 0.010), 0.0075, transform=fig.transFigure,
                                      facecolor=P.CELLTYPE[l], lw=0, figure=fig))
        fig.text(x + 0.020, y + 0.003, l.replace("_", " "), fontsize=AXIS, color=P.INK)
    # THE DONOR KEY IS A THREE-STEP SWATCH, NOT A DOT, so it cannot be misread as a seventh cell
    # type: the right-hand drawing gives each donor its own shade, and what the key names is the
    # RAMP each group of donors was drawn from.
    for i, (t, cm) in enumerate((("normal", "Greens"), ("tumour", "Reds"))):
        x = 0.030 + 0.500 * i
        for j, v in enumerate((0.45, 0.68, 0.92)):
            fig.patches.append(plt.Rectangle((x - 0.008 + 0.010 * j, 0.108), 0.009, 0.020,
                                             transform=fig.transFigure,
                                             facecolor=plt.get_cmap(cm)(v), lw=0, figure=fig))
        fig.text(x + 0.030, 0.113, f"{t}-tissue donors", fontsize=AXIS, color=P.INK)

    PS.audit(fig, {"eta squared": AXIS, "cell-type key": AXIS, "donor key": AXIS},
             "S5b no trajectory")
    PS.save(fig, f"{outdir('b')}/S5b_no_trajectory")

    print(f"      {len(u):,} Regner epithelial nuclei, {u['sample'].nunique()} samples")
    for f in ("celltype_v3", "sample", "tissue"):
        print(f"      {f:12s} eta2 UMAP1 {eta2(u.UMAP1, u[f]):.3f}   "
              f"UMAP2 {eta2(u.UMAP2, u[f]):.3f}")
    lum = u[u.celltype_v3 == "Luminal"]
    for f in ("sample", "tissue"):
        print(f"      within Luminal only ({len(lum):,} nuclei), {f:7s} "
              f"eta2 UMAP1 {eta2(lum.UMAP1, lum[f]):.3f}   UMAP2 {eta2(lum.UMAP2, lum[f]):.3f}")
    x = pd.crosstab(u["sample"], u.tissue)
    mixed = int(((x > 0).sum(axis=1) > 1).sum())
    print(f"      samples contributing to BOTH arms: {mixed} of {len(x)}  "
          f"({int((x.Normal > 0).sum())} all-normal, {int((x.Tumour > 0).sum())} all-tumour)")
    cn = lum[lum.tissue == "Normal"][["UMAP1", "UMAP2"]].mean()
    ct = lum[lum.tissue == "Tumour"][["UMAP1", "UMAP2"]].mean()
    print(f"      Luminal normal-to-tumour centroid shift {float(np.hypot(*(ct - cn))):.2f} "
          f"UMAP units")


# =================================================================================================
# THE SHARED MACHINERY FOR c, d AND e: the peak matrix, the bins and the matched draw.
# =================================================================================================
class Bench:
    """The CPM matrix, the four region sets and the signal-matched null, built once.

    THE BIN SIGNAL IS THE MEAN ACROSS THE TWO LINEAGES UNDER TEST, not across all six epithelial
    labels as in Figure 4f. Figure 4f scores six columns so it bins on all six; panels c, d and e
    ask a two-lineage question, and the 27 September run that produced every recorded z here
    binned on Luminal and Normal_Myoepithelial. Seeded at 0, 300 permutations, that choice
    reproduces all twelve of panel c's recorded values exactly. The all-six alternative leaves
    every sign unchanged and moves magnitudes by up to 40%.

    THE SETS JOIN ON `peak`, NEVER ON `idx`. `idx` is ArchR's PER-CHROMOSOME peak index, so
    chr2:3222607 and chr19:1074722 are both "735"; 27 idx values in the luminal gained set alone
    appear on more than one chromosome. Joining on it inflated the lineage overlap 2.6-fold for
    gains, 165 against the true 63, and 1.9-fold for losses, 1,297 against 690, and both inflated
    Jaccards were printed in a panel. The builder asserts the join is exact and total.
    """

    def __init__(self, seed=0):
        self.cpm = pd.read_csv(CPM, sep="\t")
        self.pos = {p: i for i, p in enumerate(self.cpm["peak"])}
        assert len(self.pos) == len(self.cpm), "peak is not unique in the CPM matrix"
        X = np.log2(self.cpm[EPI].to_numpy() + 1)
        self.Z = X - X.mean(axis=1, keepdims=True)      # "more open here than in the average label"
        sig = np.log1p(self.cpm[["Luminal", "Normal_Myoepithelial"]].mean(axis=1).to_numpy())
        edges = np.quantile(sig, np.linspace(0, 1, NBIN + 1)); edges[-1] += 1e-9
        self.b = np.clip(np.digitize(sig, edges) - 1, 0, NBIN - 1)
        self.pool = [np.where(self.b == k)[0] for k in range(NBIN)]
        self.rng = np.random.default_rng(seed)
        self.ix = {}
        for ct, arm, name in SETS:
            d = pd.read_csv(f"{ANN}/Layer4b_{ct}_{arm}_DARs_annotated.csv")
            miss = [p for p in d["peak"] if p not in self.pos]
            assert not miss, f"{len(miss)} peaks of {ct} {arm} are not in the CPM matrix"
            self.ix[name] = np.array([self.pos[p] for p in d["peak"]])
        self.col = {n: i for i, n in enumerate(EPI)}

    def matched(self, ix):
        """An equal-size draw with the same per-bin counts as `ix`, without replacement."""
        c = np.bincount(self.b[ix], minlength=NBIN)
        return np.concatenate([self.rng.choice(self.pool[k], size=n, replace=False)
                               for k, n in enumerate(c) if n])

    def z(self, axis, ix, nperm=NPERM):
        """How far the set's mean on `axis` sits from what a signal-matched draw would give."""
        obs = float(axis[ix].mean())
        null = np.array([axis[self.matched(ix)].mean() for _ in range(nperm)])
        return (obs - null.mean()) / null.std()

    def pole(self, a, b_):
        return self.Z[:, self.col[a]] - self.Z[:, self.col[b_]]


# =================================================================================================
# c  THE ANSWER DEPENDS ON THE REFERENCE. 170 x 60 mm.
# =================================================================================================
# each column is (short name for the printout, the three-line heading)
REFS = [("circular Luminal - Normal_Myo",
         ("Luminal", "minus", "Normal Myoepithelial")),
        ("clean NEM - Normal_Myo",
         ("Normal Epithelium Mixed", "minus", "Normal Myoepithelial")),
        ("clean NEM - Basal_Myo",
         ("Normal Epithelium Mixed", "minus", "Basal Myoepithelial")),
        ("six-label luminal - myo",
         ("all six epithelial labels", "three luminal minus", "three myoepithelial"))]


def panel_c():
    """The same restriction test under four references, and three of them disagree with each other.

    THIS IS THE PANEL THE SECTION'S METHOD CHOICE RESTS ON and it is the reason Figure 4f scores
    six labels rather than a two-pole axis. Run as a two-pole test the answer is not a property of
    the data alone, it is a property of which two labels are called the poles.

    THE FIRST COLUMN IS CIRCULAR AND IS DRAWN ANYWAY. The atlas `Luminal` column pools 84k tumour
    nuclei against 8k normal, so "luminal-preferring" partly means "open in luminal tumour", which
    is the set under test. Removing it would hide that the circular reference and the clean one
    agree on three rows out of four, which is itself informative: circularity is not what is
    driving the disagreement. The pole swap is.

    THE HATCHING IS THE RESULT. A cell is hatched when its sign differs from the six-label answer
    in the last column, which is Figure 4f's quantity collapsed to one number per set, the mean z
    over the three luminal labels minus the mean over the three myoepithelial and mixed ones. All
    three hatched cells are in one column, `Normal Epithelium Mixed minus Basal Myoepithelial`.
    Swapping the myoepithelial pole from Normal_Myoepithelial to Basal_Myoepithelial reverses
    three of the four sets, and `Luminal gained` is the only row that never moves.

    WHY THE LAST COLUMN IS SEPARATED BY A RULE rather than just sitting fourth. It is not a fourth
    reference on the same footing, it is the answer the other three are being tested against, and
    a reader scanning left to right has to know where the comparison stops.

    ALL FOUR COLUMNS ARE SCORED IDENTICALLY, same null, same bins, same seed, so the z values are
    comparable across the row. That is the only reason a shared colour scale is legitimate here.
    """
    bench = Bench(seed=0)
    axes_ = [bench.pole("Luminal", "Normal_Myoepithelial"),
             bench.pole("Normal_Epithelium_Mixed", "Normal_Myoepithelial"),
             bench.pole("Normal_Epithelium_Mixed", "Basal_Myoepithelial"),
             (bench.Z[:, [bench.col[c] for c in LUM3]].mean(axis=1)
              - bench.Z[:, [bench.col[c] for c in MYO3]].mean(axis=1))]
    # the draw order is fixed here, column by column then row by row, because the permutation
    # stream is shared and reordering the loops changes the last decimal place of every z
    M = np.zeros((len(SETS), len(REFS)))
    for j, ax_ in enumerate(axes_):
        for i, (_, _, name) in enumerate(SETS):
            M[i, j] = bench.z(ax_, bench.ix[name])
    ref_sign = np.sign(M[:, -1])

    fig = plt.figure(figsize=(PS.mm(170), PS.mm(60)))
    ax = fig.add_axes([0.118, 0.175, 0.762, 0.560])
    im, lim = signed_heatmap(ax, M)
    for i in range(len(SETS)):
        for j in range(len(REFS)):
            flip = j < len(REFS) - 1 and np.sign(M[i, j]) != ref_sign[i]
            if flip:
                # A SPARSE HATCH AND A WHITE HALO ON THE NUMBER. At "////" the rule lines ran
                # straight through "+18.2" and the three cells the panel is about were the only
                # three a reader could not read.
                ax.add_patch(Rectangle((j, i), 1, 1, fill=False, lw=0.0, hatch="//",
                                       edgecolor=P.INK, zorder=4))
            t = ax.text(j + 0.5, i + 0.5, f"{M[i, j]:+.1f}", fontsize=AXIS, ha="center",
                        va="center", zorder=5, fontweight="bold" if flip else "normal",
                        color="white" if abs(M[i, j]) > 0.62 * lim else P.INK)
            if flip:
                t.set_path_effects([pe.withStroke(linewidth=1.8, foreground="white")])
    ax.set_yticks(np.arange(len(SETS)) + 0.5)
    ax.set_yticklabels([s[2] for s in SETS], fontsize=AXIS, linespacing=1.25)
    ax.set_xticks([])
    for t in ax.get_yticklabels():
        t.set_color(P.INK)
    # stacked column headings above the matrix rather than rotated tick labels: the cell-type
    # names run to 23 characters and rotating them costs more room than it saves
    for j, (_, lines) in enumerate(REFS):
        head(ax, j + 0.5, lines)
    # the last column is the answer, not a fourth candidate
    ax.axvline(len(REFS) - 1, color=P.INK, lw=0.9, zorder=6)
    ax.text((len(REFS) - 1) / 2, len(SETS) + 0.30, "two-pole references", fontsize=AXIS,
            ha="center", va="top", color=P.GRAY)
    ax.text(len(REFS) - 0.5, len(SETS) + 0.30, "Figure 5c", fontsize=AXIS,   # 27 Nov 2026: was 4e
            ha="center", va="top", color=P.GRAY)

    cbar(fig, im, [0.898, 0.175, 0.012, 0.560], "z vs matched null")
    fig.text(0.008, 0.028, "hatched: sign differs from the six-label answer", fontsize=AXIS,
             color=P.GRAY, va="baseline")

    PS.audit(fig, {"set names": AXIS, "reference names": AXIS, "z values": AXIS, "key": AXIS},
             "S5c reference sensitivity")
    PS.save(fig, f"{outdir('c')}/S5c_reference_sensitivity")

    rec = {0: [60.5, -48.9, -16.3, -104.9], 1: [39.5, -67.4, 12.7, -142.3],
           2: [9.9, 18.2, -83.1, 42.9]}
    for j, (nm, _) in enumerate(REFS):
        for i, (_, _, name) in enumerate(SETS):
            r = f"{rec[j][i]:+8.1f}" if j in rec else "      --"
            flag = "  SIGN DIFFERS" if j < 3 and np.sign(M[i, j]) != ref_sign[i] else ""
            print(f"      {nm:30s} {name.replace(chr(10), ' '):22s} z {M[i, j]:+8.1f}   "
                  f"recorded {r}{flag}")


# =================================================================================================
# d  THE REFERENCE REBUILT INSIDE ONE COHORT. 85 x 52 mm.
# =================================================================================================
COHORT_COLS = [("atlas-wide", "all six", "cohorts"), ("within Regner", "four normal", "donors")]


def panel_d():
    """The same two poles, scored against the atlas and then against Regner's normal donors alone.

    WHAT THIS CONTROLS FOR, AND IT IS TWO THINGS AT ONCE. Layer 4's normal epithelium leans on
    Bhat-Nakshatri and ENCODE while its tumour epithelium is mostly HTAN, so the atlas lineage
    axis carries cohort as well as lineage; caveat 3 of `LAYER4_interpretation.md` says so and
    says only Normal_Myoepithelial had been checked. Separately, the atlas `Luminal` column is 84k
    tumour nuclei against 8k normal, so it is partly the thing being tested. The within-Regner
    reference removes both: one cohort, and normal tissue only on both poles.

    THE PRECEDENT FOR RUNNING IT AT ALL. The lineage-intensification model looked sound
    cross-cohort at +0.079 and +0.285 and collapsed to -0.118 with the sign reversed once the
    contrast was rebuilt inside Regner. That result was quoted in this project as support for the
    restriction claim before anyone noticed it had been withdrawn. The restriction test carried
    exactly the same untested exposure, so it had to be rerun rather than argued about.

    SAME GRAMMAR AS FIGURE 4f, DELIBERATELY. Same rows, same order, same RdBu_r on a zero-centred
    two-slope norm, same z printed in the cell, so the reader can put this panel beside Figure 4f
    and compare by eye rather than by arithmetic. Only the columns change.

    THE RESULT IS NOT CLEAN AND IS DRAWN AS IT IS. `Luminal gained` survives at a third of its
    atlas magnitude and `Myoepithelial gained` strengthens, `Myoepithelial lost` collapses from a
    very large negative to nothing, and `Luminal lost` changes sign. Three of four keep an
    interpretable answer. Combined with the within-cohort shift test in Figure 4d, where
    `Normal_Myoepithelial gained` fails at z -1.83, BOTH myoepithelial sets have now failed one
    control each and no claim rests on the myoepithelial arm alone.
    """
    bench = Bench(seed=0)
    atlas = bench.pole("Luminal", "Normal_Myoepithelial")

    # the within-cohort reference, from the group-mean matrix. It is the SAME two poles, built
    # from the four Regner donors whose tissue is normal, on both sides.
    hdr = pd.read_csv(GM, nrows=0).columns.tolist()
    lum_n = [c for c in hdr if c.startswith("Luminal__Normal__")]
    myo_n = [c for c in hdr if c.startswith("Normal_Myoepithelial__Normal__")]
    assert len(lum_n) == len(myo_n) == 4, f"expected 4 normal donors per pole, got {len(lum_n)}/{len(myo_n)}"
    gm = pd.read_csv(GM, usecols=["seqnames", "start", "end"] + lum_n + myo_n)
    peaks = (gm["seqnames"] + ":" + gm["start"].astype(str) + "-" + gm["end"].astype(str)).to_numpy()
    # THE TWO MATRICES ARE THE SAME PEAKS IN A DIFFERENT ORDER, which cost a run to discover:
    # the group means are sorted by chromosome name and the CPM matrix is not, and they first
    # disagree at row 59,296. Join by name, never by position.
    assert set(peaks) == set(bench.pos), "the group-mean and CPM peak sets differ"
    into = np.array([bench.pos[p] for p in peaks])
    regner = np.empty(len(bench.cpm))
    regner[into] = (np.log1p(gm[lum_n].to_numpy()).mean(axis=1)
                    - np.log1p(gm[myo_n].to_numpy()).mean(axis=1))

    M = np.zeros((len(SETS), 2))
    for j, ax_ in enumerate((atlas, regner)):
        for i, (_, _, name) in enumerate(SETS):
            M[i, j] = bench.z(ax_, bench.ix[name])

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(52)))
    ax = fig.add_axes([0.265, 0.215, 0.525, 0.550])
    im, lim = signed_heatmap(ax, M)
    for i in range(len(SETS)):
        for j in range(2):
            ax.text(j + 0.5, i + 0.5, f"{M[i, j]:+.1f}", fontsize=AXIS, ha="center", va="center",
                    color="white" if abs(M[i, j]) > 0.62 * lim else P.INK, zorder=5)
    ax.set_yticks(np.arange(len(SETS)) + 0.5)
    ax.set_yticklabels([s[2] for s in SETS], fontsize=AXIS, linespacing=1.25)
    ax.set_xticks([])
    for t in ax.get_yticklabels():
        t.set_color(P.INK)
    for j, lines in enumerate(COHORT_COLS):
        head(ax, j + 0.5, lines)

    cbar(fig, im, [0.812, 0.215, 0.020, 0.550], "z vs matched null")
    fig.text(0.525, 0.075, "reference for the Luminal minus Normal Myoepithelial axis",
             fontsize=AXIS, ha="center", va="baseline", color=P.GRAY)

    PS.audit(fig, {"set names": AXIS, "column names": AXIS, "z values": AXIS},
             "S5d within-cohort reference")
    PS.save(fig, f"{outdir('d')}/S5d_within_cohort_reference")

    rec = [18.8, 43.2, -38.7, 1.2]
    print(f"      Regner normal-tissue donors used: {', '.join(c.split('__')[2] for c in lum_n)}")
    for i, (_, _, name) in enumerate(SETS):
        print(f"      {name.replace(chr(10), ' '):22s} n {len(bench.ix[name]):6,}  "
              f"atlas z {M[i, 0]:+8.1f}   within-Regner z {M[i, 1]:+7.1f}   "
              f"recorded {rec[i]:+6.1f}"
              f"{'   SIGN CHANGES' if np.sign(M[i, 0]) != np.sign(M[i, 1]) else ''}")
    print(f"      correlation between the two references, all {len(regner):,} peaks: "
          f"{float(np.corrcoef(atlas, regner)[0, 1]):.3f}")


# =================================================================================================
# e  THE NULL ITSELF, BOTH HALVES. 170 x 78 mm.
# =================================================================================================
OVERLAPS = [("gained", "Luminal\ngained", "Myoepithelial\ngained"),
            ("lost", "Luminal\nlost", "Myoepithelial\nlost")]


def panel_e():
    """What the matched null does, and what the overlap statistic it replaced was actually saying.

    TOP ROW, WHY A UNIFORM NULL IS NOT AN OPTION. All four sets are violently biased towards
    high-signal peaks: 755 of the 1,832 luminal gained regions are in the top twentieth of the
    accessibility distribution and the bottom five bins hold one region between them. Two sets
    with that shape will overlap far more than two random sets of the same size, whether or not
    anything biological is shared. The drawn background reproduces the observed occupancy bin for
    bin, by construction, and the panel shows that rather than asserting it: the step line sits on
    top of the bars because it is meant to.

    BOTTOM ROW, THE STATISTIC FIGURE 4'S OLD PANEL A WAS BUILT ON. It read "the two lineages change
    almost entirely different regions", from 63 shared of 4,300 gained and 690 of 11,991 lost. The
    counts are right. THE READING IS BACKWARDS. Two sets of that size drawn uniformly from 627,812
    peaks would share 7.4 and 61.6, so the observed overlap is 8.5-fold and 11.2-fold ABOVE chance.
    Against the signal-matched null roughly three-quarters of the excess is absorbed and a real
    shared core survives at 2.1-fold and 2.3-fold. Those two folds are the same within error, so
    the claim that loss is three times more shared than gain, 5.8% against 1.5%, is set size and
    nothing else.

    THE OBSERVATION IS A RULE AND NOT A POINT because on the uniform null's scale it is eleven
    standard deviations out and a marker would sit on the axis frame. Both nulls are drawn on the
    same x axis per column, which is the comparison the panel exists to make.

    WHAT THE PANEL DOES NOT DO IS RESCUE THE OVERLAP STATISTIC. A set-overlap count cannot test
    restriction in either direction; a 26-paper survey of tumour-versus-normal chromatin figures
    classes overlap panels as "necessary but not sufficient". Figure 4f answers the question by
    putting the non-matching lineages in the panel as negative controls. This panel is here so
    that a reader who goes looking for the 63 and the 690 finds them with their null attached.
    """
    bench = Bench(seed=0)
    counts = {name: np.bincount(bench.b[bench.ix[name]], minlength=NBIN) for _, _, name in SETS}
    bg = {name: np.bincount(bench.b[bench.matched(bench.ix[name])], minlength=NBIN)
          for _, _, name in SETS}

    fig = plt.figure(figsize=(PS.mm(170), PS.mm(78)))
    # --- top row: four small multiples of bin occupancy -----------------------------------------
    for k, (_, _, name) in enumerate(SETS):
        ax = fig.add_axes([0.070 + 0.238 * k, 0.615, 0.183, 0.315])
        obs, nul = counts[name], bg[name]
        ax.bar(np.arange(NBIN), obs, width=0.86, color="#B8C2D0", lw=0, zorder=2)
        ax.step(np.arange(NBIN), nul, where="mid", color=P.RED, lw=0.8, zorder=3)
        # a uniform draw would put n/20 regions in every bin, because the bins are quantiles
        ax.axhline(obs.sum() / NBIN, color=P.GRAYLT, lw=0.5, ls=(0, (2.4, 1.8)), zorder=1)
        ax.set_xlim(-0.8, NBIN - 0.2)
        ax.set_xticks([0, NBIN - 1]); ax.set_xticklabels(["low", "high"], fontsize=AXIS)
        frame(ax, None, "regions" if k == 0 else None)
        ax.set_title(name.replace("\n", " "), fontsize=AXIS, color=P.INK, loc="left", pad=2)
    fig.text(0.500, 0.510, "peaks binned into twentieths of mean accessibility",
             fontsize=LAB, ha="center", va="baseline")
    # the encoding, named once, because three marks carry three different quantities and the
    # whole point of the row is that two of them coincide
    fig.text(0.500, 0.462, "bars: the observed set      line: its drawn background      "
                           "dashes: a uniform draw", fontsize=AXIS, color=P.GRAY,
             ha="center", va="baseline")

    # --- bottom row: the two overlap nulls ------------------------------------------------------
    npk = len(bench.cpm)
    for k, (arm, a_name, b_name) in enumerate(OVERLAPS):
        A, B = set(bench.ix[a_name].tolist()), set(bench.ix[b_name].tolist())
        obs = len(A & B)
        uni = np.array([len(set(bench.rng.choice(npk, len(A), replace=False).tolist())
                            & set(bench.rng.choice(npk, len(B), replace=False).tolist()))
                        for _ in range(NPERM_OVERLAP)])
        mat = np.array([len(set(bench.matched(bench.ix[a_name]).tolist())
                            & set(bench.matched(bench.ix[b_name]).tolist()))
                        for _ in range(NPERM_OVERLAP)])
        ax = fig.add_axes([0.095 + 0.480 * k, 0.130, 0.355, 0.290])
        hi = max(obs, mat.max()) * 1.14
        bins = np.linspace(0, hi, 46)
        cu, _, _ = ax.hist(uni, bins=bins, color="#D8DCE3", lw=0, zorder=2)
        cm, _, _ = ax.hist(mat, bins=bins, color="#8FA8C4", lw=0, zorder=3)
        ax.axvline(obs, color=P.RED, lw=1.4, zorder=5)
        ax.set_xlim(0, hi)
        # HEADROOM ABOVE THE TALLEST BAR so the three names sit on white rather than on the
        # distribution they name; drawn inside the bars they were grey on grey.
        ax.set_ylim(0, max(cu.max(), cm.max()) * 1.42)
        frame(ax, f"regions shared by the two lineages' {arm} sets",
              "draws" if k == 0 else None)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        # the three quantities named once each, on the marks they belong to
        near = obs > 0.75 * hi
        ax.text(obs + (-0.012 if near else 0.012) * hi, ax.get_ylim()[1] * 0.99,
                f"{obs} observed", fontsize=AXIS, color=P.RED,
                ha="right" if near else "left", va="top", fontweight="bold")
        ax.text(uni.mean(), ax.get_ylim()[1] * 0.99, f"{uni.mean():.0f}\nuniform", fontsize=AXIS,
                color=P.GRAY, ha="center", va="top", linespacing=1.2)
        ax.text(mat.mean(), ax.get_ylim()[1] * 0.99,
                f"{mat.mean():.0f}\nsignal-matched", fontsize=AXIS, color="#3C5A7A",
                ha="center", va="top", linespacing=1.2)
        print(f"      {arm:7s} observed {obs:5,}  union {len(A | B):7,}  "
              f"uniform {len(A) * len(B) / npk:7.1f} (drawn {uni.mean():6.1f} +/- {uni.std():4.1f})  "
              f"matched {mat.mean():7.1f} +/- {mat.std():4.1f}  "
              f"fold {obs / mat.mean():.2f}x  z {(obs - mat.mean()) / mat.std():+.1f}")

    PS.audit(fig, {"bin axis": AXIS, "set names": AXIS, "counts": AXIS, "axis labels": LAB},
             "S5e the matched null")
    PS.save(fig, f"{outdir('e')}/S5e_matched_null")

    for _, _, name in SETS:
        c = counts[name]
        print(f"      {name.replace(chr(10), ' '):22s} n {c.sum():6,}  "
              f"top bin {c[-1]:5,} ({100 * c[-1] / c.sum():4.1f}%)  "
              f"bottom five bins {c[:5].sum():4,}")


# =================================================================================================
# f  THE WITHDRAWN PROMOTER SHIFT. 110 x 56 mm.
# =================================================================================================
SUBS = ["Luminal", "HER2", "Basal", "Pooled"]
# (method tag, promoter definition tag, the two heading lines)
# 85 mm gives each column about 11 mm, so the heading is the DEFINITION NAME ALONE. "distance
# within 1 kb" needs 15 mm even split over two lines and ran into its neighbour; the qualifier is
# carried once in the axis label instead of four times across the headings.
FCOLS = [("pseudobulk", "peakType", ("ArchR", "peakType")),
         ("pseudobulk", "dist1kb", ("distance", "within 1 kb")),
         ("wilcoxon", "peakType", ("ArchR", "peakType")),
         ("wilcoxon", "dist1kb", ("distance", "within 1 kb"))]
FGROUPS = [("pseudobulk log2FC", 0, 2), ("Wilcoxon marker test", 2, 4)]
UNGATED = 0.36   # Luminal, 61% promoter in the tumour-up set against 25% in the normal-up set


def panel_f():
    """The promoter shift as a two-dimensional fact, which is why it is not a bar chart.

    THE CLAIM AND ITS WITHDRAWAL. `LAYER4_interpretation.md` asserted that regions gained in
    malignancy flip towards promoters, from 61% in the Luminal tumour-up set against 25% in the
    normal-up set, a delta of +0.36. That comparison is 84,000 tumour nuclei against 8,000 normal
    ones, and its own caveat 2 called the power concern "the most load-bearing caveat in this
    file". Gated to equal N the Luminal delta is -0.002 and not significant. Across every gated
    run on record, the equal-N file and the twelve Wilcoxon tasks, 44 of 48 deltas are NEGATIVE.
    Enrolled as P84 and bannered on 25 September.

    WHY A HEATMAP AND NOT THE GROUPED BARS IT REPLACES. The existing figure,
    `Layer4c_promoter_shift_gating.png`, is two bar panels at 10.4 x 4.6 inches with a suptitle and
    two explanatory sentences drawn inside the axes. Bars put the promoter definition in two
    separate panels and the DAR method in two colours, so the reader has to hold one dimension in
    memory while reading the other. THE INTERACTION IS THE FINDING: on ArchR's peakType there is
    almost nothing anywhere and one cell is positive; on the 1 kb distance rule every subtype is
    negative and most are significant; and the Wilcoxon caller multiplies the size of the effect
    without changing its sign. A grid shows all three at once.

    THE UNGATED CELL IS DRAWN, SATURATED AND SET APART. Deleting the withdrawn number would leave
    the panel arguing against something the reader cannot see. It is one cell, in the one subtype
    it was ever computed for, on the far side of a rule; the scale is clipped to the 95th
    percentile of the GATED values, so it saturates, which is the honest rendering of a quantity
    an order of magnitude larger than everything that replaced it.

    THE DOT MEANS THE PERMUTATION TEST CLEARED 0.05 at the median of the three replicate draws.
    Three cells are not significant under either promoter definition, and two of those are Basal.
    """
    frames = []
    p = pd.read_csv(f"{RNA}/layer4c_subtype_epshift_equalN.csv"); p["method"] = "pseudobulk"
    frames.append(p)
    tasks = sorted(glob.glob(f"{RNA}/layer4c_wilcox_task*.csv"))
    assert len(tasks) == 12, f"expected 12 Wilcoxon task files, found {len(tasks)}"
    w = pd.concat([pd.read_csv(f) for f in tasks], ignore_index=True); w["method"] = "wilcoxon"
    frames.append(w.drop(columns=["method"]).assign(method="wilcoxon"))
    a = pd.concat(frames, ignore_index=True)
    assert len(a) == 48, f"expected 48 gated deltas, found {len(a)}"

    g = a.groupby(["subtype", "method", "def"]).agg(
        delta=("delta_gained_minus_lost", "mean"), p=("perm_p2", "median"),
        reps=("rep", "size"))
    D = np.array([[g.loc[(s, m, d), "delta"] for m, d, _ in FCOLS] for s in SUBS])
    PV = np.array([[g.loc[(s, m, d), "p"] for m, d, _ in FCOLS] for s in SUBS])
    # the ungated column: one real cell and three that were never computed
    U = np.full((len(SUBS), 1), np.nan); U[SUBS.index("Luminal"), 0] = UNGATED
    M = np.hstack([U, D])

    # caption and the method names under the matrix do not fit in a half page: at 85 mm the
    # headings ran into each other as "peakType1 kb of a TSSpeakType", the colourbar caption was
    # cropped at the canvas edge and the method names collided with the key.
    # 85 mm SINGLE COLUMN but 72 mm TALL. The headings are the full definition names, which need
    # two lines each at 11 mm of column, so the height pays for what the width cannot.
    fig = plt.figure(figsize=(PS.mm(90), PS.mm(72)))
    ax = fig.add_axes([0.128, 0.185, 0.660, 0.545])
    # the scale is set by the GATED cells only, so the withdrawn +0.36 saturates rather than
    # flattening the sixteen numbers that replaced it
    lim = float(np.nanpercentile(np.abs(D), 95))
    im = ax.pcolormesh(np.ma.masked_invalid(M), cmap="RdBu_r",
                       norm=TwoSlopeNorm(vcenter=0, vmin=-lim, vmax=lim),
                       edgecolors="white", linewidth=0.6)
    ax.set_facecolor("white")
    ax.invert_yaxis()
    for i in range(len(SUBS)):
        for j in range(M.shape[1]):
            v = M[i, j]
            if np.isnan(v):
                # LEFT BLANK, not labelled "not run", which read as an omission. The ungated
                # column is not a measurement across subtypes: it is THE ORIGINAL CLAIM, and that
                # claim was only ever made for Luminal, 84k tumour nuclei against 8k normal. The
                # other three cells are empty by construction, not by neglect.
                ax.add_patch(Rectangle((j, i), 1, 1, facecolor="white", lw=0, zorder=1))
                continue
            dark = abs(v) > 0.62 * lim
            ax.text(j + 0.5, i + 0.42, f"{v:+.3f}", fontsize=AXIS, ha="center", va="center",
                    color="white" if dark else P.INK, zorder=5)
            if j > 0 and PV[i, j - 1] < 0.05:
                # a MARKER, not a data-space circle: the cells are twice as wide as they are
                # tall, so plt.Circle came out as a visible ellipse
                ax.plot([j + 0.5], [i + 0.78], marker="o", markersize=1.9, zorder=6,
                        color="white" if dark else P.INK, linestyle="none")
    ax.set_yticks(np.arange(len(SUBS)) + 0.5)
    ax.set_yticklabels(SUBS, fontsize=AXIS)
    ax.set_xticks([])
    for t in ax.get_yticklabels():
        t.set_color(P.INK)
    ax.tick_params(length=0, pad=2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    head(ax, 0.5, ("ungated", "84k vs 8k"))
    for j, (_, _, lines) in enumerate(FCOLS):
        head(ax, j + 1.5, lines)
    for name, lo, hi in FGROUPS:
        ax.text(lo + 1 + (hi - lo) / 2, len(SUBS) + 0.30, name, fontsize=AXIS, ha="center",
                va="top", color=P.GRAY)
    ax.axvline(1, color=P.INK, lw=0.9, zorder=7)

    cbar(fig, im, [0.808, 0.185, 0.013, 0.545],
         "promoter fraction,\ngained minus lost")
    fig.text(0.008, 0.070, "the ungated column is the original claim, made for Luminal only",
             fontsize=AXIS, color=P.GRAY, va="baseline")
    fig.text(0.008, 0.026, "dot: permutation p < 0.05 at the median of three replicate draws",
             fontsize=AXIS, color=P.GRAY, va="baseline")

    PS.audit(fig, {"subtypes": AXIS, "definitions": AXIS, "deltas": AXIS, "key": AXIS},
             "S5f withdrawn promoter shift")
    PS.save(fig, f"{outdir('f')}/S5f_promoter_shift_withdrawn")

    d = a["delta_gained_minus_lost"]
    print(f"      {int((d < 0).sum())} of {len(d)} gated deltas negative, "
          f"range {d.min():+.3f} to {d.max():+.3f}")
    print(f"      ungated Luminal reference {UNGATED:+.2f} "
          f"(61% promoter in the tumour-up set against 25% in the normal-up set)")
    for i, s in enumerate(SUBS):
        print(f"      {s:8s} " + "   ".join(
            f"{m[:5]}/{d_:8s} {D[i, j]:+.4f} p {PV[i, j]:.4f}"
            for j, (m, d_, _) in enumerate(FCOLS)))


if __name__ == "__main__":
    want = sys.argv[1:] or ["a", "b", "c", "d", "e", "f"]
    for L in want:
        {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d, "e": panel_e,
         "f": panel_f}[L]()
