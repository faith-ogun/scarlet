"""Builds panels of Figure 3 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

# TICK AND ROW LABELS ARE BLACK, NOT THE CELL-TYPE COLOUR, everywhere in this figure. The
# palette is built for filled marks on white and several entries are pale: Luminal #ffbb78,
# Luminal_AR_high #98df8a, Luminal_Proliferating #ff9896. Set as 7 pt text at print size they
# their colours; only TEXT changes.
ROOT = "/path/to/scarlet"
SRC = f"{ROOT}/analysis/layer1_accessibility/outputs/s3_hierarchy/s3_per_nucleus_scores.csv"
UMAP = f"{ROOT}/analysis/layer1_accessibility/outputs/s3_hierarchy/f3a_umap_with_barcodes.csv"
CHROMVAR = f"{ROOT}/analysis/layer2_motifs/outputs/chromvar_v627812/chromVAR_markerTFs_celltype_v3.csv"
PAN = f"{HERE}/panels"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

# Biological order, basal end first. NOT the order the data is asked to produce; the data is free
# to disagree and panel b is the test of whether it does.
ORDER = ["Basal_Myoepithelial", "Normal_Myoepithelial", "Luminal_Proliferating",
         "Luminal_AR_high", "Normal_Epithelium_Mixed", "Luminal"]
# P81: these two are 167 and 48 nuclei and cannot be ordered against each other.
UNDERPOWERED = {"Luminal_Proliferating", "Luminal_AR_high"}
PROG = {"basal_myoepithelial": ("basal / myoepithelial", "#2C5F8A"),
        "luminal_progenitor":  ("luminal progenitor",    "#E58A00"),
        "mature_luminal":      ("mature luminal",        "#8A1B2E")}
COHORT = {"BhatNakshatri_2024": "Bhat-Nakshatri '24", "ENCODE_2021": "ENCODE '21",
          "Fang_2024": "Fang '24", "Regner2025": "Regner '25"}
NB = 15   # axis bins for the curve panels; 19 and 25 both left a spurious notch at the apex


def outdir(letter):
    # 27 Nov 2026: F3_OUT sends a resized build to the reconstruction bundle instead
    d = os.environ.get("F3_OUT") or f"{PAN}/{letter}"
    os.makedirs(d, exist_ok=True)
    return d


_S = None
def load():
    """Per-nucleus scores, with the axis definition verified rather than assumed."""
    global _S
    if _S is None:
        s = pd.read_csv(SRC)
        gap = np.abs((s["mature_luminal"] - s["basal_myoepithelial"]) - s["differentiation_axis"]).max()
        assert gap < 1e-9, f"the axis is not mature_luminal - basal_myoepithelial; max gap {gap:.2e}"
        print(f"      {len(s):,} nuclei, {s['sample'].nunique()} samples, "
              f"{s['dataset'].nunique()} cohorts; axis = mature_luminal - basal verified to {gap:.1e}")
        _S = s
    return _S


def binned(df, col, nb=NB, lo=None, hi=None):
    """Mean of col in nb equal-width axis bins, with a standard error."""
    lo = df["differentiation_axis"].quantile(0.005) if lo is None else lo
    hi = df["differentiation_axis"].quantile(0.995) if hi is None else hi
    edges = np.linspace(lo, hi, nb + 1)
    mid = (edges[:-1] + edges[1:]) / 2
    idx = np.clip(np.digitize(df["differentiation_axis"], edges) - 1, 0, nb - 1)
    g = df.groupby(idx)[col]
    m = g.mean().reindex(range(nb))
    se = (g.std(ddof=1) / np.sqrt(g.size())).reindex(range(nb))
    return mid, m.to_numpy(), se.to_numpy()


def frame(ax, xlab=None, ylab=None):
    if xlab: ax.set_xlabel(xlab, fontsize=LAB, labelpad=2)
    if ylab: ax.set_ylabel(ylab, fontsize=LAB, labelpad=2)
    ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.4)


def panel_a():
    """The progenitor bulge, with the axis components shown as context and labelled as such.

    BASAL AND MATURE LUMINAL ARE CIRCULAR HERE AND THE PANEL SAYS SO. The axis is defined as
    mature_luminal minus basal_myoepithelial, verified in load() to 1e-14, so those two curves MUST
    fall and rise along it. Drawing them as findings would be the error Figure S3 exists to expose.
    They are drawn thin and grey, on their own right-hand scale, labelled "axis components".

    THE PROGENITOR SCORE IS THE ONLY NON-CIRCULAR CURVE and it gets the left axis to itself, which
    is also the only way the hump is visible: it spans about 0.27 against the components' 2.0.
    """
    s = load()
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(62)))
    ax = fig.add_axes([0.215, 0.180, 0.605, 0.775])
    ax2 = ax.twinx()

    for col, txt, xf, va in (("basal_myoepithelial", "basal", 0.06, "bottom"),
                             ("mature_luminal", "mature luminal", 0.94, "bottom")):
        x, m, _ = binned(s, col)
        ax2.plot(x, m, color="#B8BDC7", lw=0.9, ls=(0, (3.2, 1.6)), zorder=2)
        k = 1 if xf > 0.5 else 0
        ax2.annotate(txt, xy=(x[-1] if k else x[0], m[-1] if k else m[0]),
                     xytext=(0, 3), textcoords="offset points", fontsize=AXIS, color="#8B93A1",
                     ha="right" if k else "left", va=va, zorder=6)
    ax2.set_ylabel("axis components", fontsize=AXIS, color="#8B93A1", labelpad=2)
    ax2.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2, colors="#8B93A1")
    for sp in ("top", "left"):
        ax2.spines[sp].set_visible(False)
    ax2.spines["right"].set_linewidth(0.4); ax2.spines["right"].set_color("#B8BDC7")

    lab, colr = PROG["luminal_progenitor"]
    x, m, se = binned(s, "luminal_progenitor")
    ax.fill_between(x, m - 1.96 * se, m + 1.96 * se, color=colr, alpha=0.22, lw=0, zorder=3)
    ax.plot(x, m, color=colr, lw=1.8, zorder=4, solid_capstyle="round")
    peak = x[int(np.nanargmax(m))]
    ax.axhline(0, color=P.GRAYLT, lw=0.5, zorder=1)
    ax.axvline(peak, color=colr, lw=0.6, ls=(0, (2.2, 1.8)), zorder=2)
    ax.set_zorder(ax2.get_zorder() + 1); ax.patch.set_visible(False)
    frame(ax, "differentiation axis", "mean progenitor score")
    ax.yaxis.label.set_color(colr)
    ax.tick_params(axis="y", colors=colr)
    ax.spines["left"].set_color(colr)

    # NO LEGEND. It carried two sentences justifying the panel, which is body-text work and not
    # already on the canvas: the left axis is orange and says "mean progenitor score", the right
    # axis is grey and says "axis components", and the two grey curves are labelled where they end.
    PS.audit(fig, {"axis": AXIS, "key": AXIS, "right axis": AXIS, "axis labels": LAB},
             "F3a progenitor arch")
    PS.save(fig, f"{outdir('a')}/F3a_progenitor_arch")
    print(f"      progenitor peaks at axis {peak:+.3f}, bin {int(np.nanargmax(m))} of {NB - 1}; "
          f"range {np.nanmin(m):+.3f} to {np.nanmax(m):+.3f}")


def panel_b():
    s = load()
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(62)))
    ax = fig.add_axes([0.405, 0.235, 0.570, 0.735])
    lo, hi = s["differentiation_axis"].quantile([0.005, 0.995])
    grid = np.linspace(lo, hi, 400)
    obs = s.groupby("label")["differentiation_axis"].mean()
    rows = sorted(ORDER, key=lambda L: -obs[L])      # most luminal at the top
    step = 1.0

    from scipy.stats import gaussian_kde
    for i, L in enumerate(rows):
        v = s.loc[s.label == L, "differentiation_axis"].to_numpy()
        y0 = i * step
        dens = gaussian_kde(v)(grid)
        dens = dens / dens.max() * 0.92
        ax.fill_between(grid, y0, y0 + dens, color=P.CELLTYPE[L], alpha=0.80, lw=0, zorder=3 + i)
        ax.plot(grid, y0 + dens, color="white", lw=0.5, zorder=3 + i)
        ax.plot([obs[L], obs[L]], [y0, y0 + 0.34], color="white", lw=0.9, zorder=4 + i)
        # A gaussian KDE of 48 points is as smooth as one of 24,740, which is exactly the thing
        # P81 is about. For the sparse rows, draw the nuclei themselves underneath.
        if len(v) < 500:
            ax.plot(v, np.full(len(v), y0 - 0.055), marker="|", ls="none", ms=3.0, mew=0.5,
                    color=P.CELLTYPE[L], alpha=0.75, clip_on=False, zorder=10 + i)
        tag = f"n = {len(v):,}"
        ax.text(hi, y0 + 0.30, tag, fontsize=AXIS, ha="right", va="bottom",
                color=P.RED if L in UNDERPOWERED else P.GRAY, zorder=20,
                fontweight="bold" if L in UNDERPOWERED else "normal")
    ax.axvline(0, color=P.GRAYLT, lw=0.5, ls=(0, (2.4, 1.8)), zorder=2)
    ax.set_yticks([i * step + 0.12 for i in range(len(rows))])
    ax.set_yticklabels([L.replace("_", " ") for L in rows], fontsize=AXIS)
    for t in ax.get_yticklabels():
        t.set_color(P.INK)
    ax.set_ylim(-0.12, len(rows) * step + 0.10)
    ax.set_xlim(lo, hi)
    frame(ax, "differentiation axis\n(mature luminal minus basal score)")
    ax.tick_params(axis="y", length=0)
    PS.audit(fig, {"labels": AXIS, "n tags": AXIS, "axis": AXIS, "axis label": LAB}, "F3b ridgeline")
    PS.save(fig, f"{outdir('b')}/F3b_label_ordering_ridgeline")
    print("      order top to bottom: " + " > ".join(r.replace('_', ' ') for r in rows))


def quad(x, y):
    """Least-squares quadratic, returning the curvature term, its p, and the vertex."""
    from math import erfc, sqrt
    X = np.column_stack([np.ones_like(x), x, x ** 2])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    se = np.sqrt(np.diag(np.linalg.pinv(X.T @ X)) * (r @ r) / (len(x) - 3))
    return beta, erfc(abs(beta[2] / se[2]) / sqrt(2)), -beta[1] / (2 * beta[2])

def panel_c():
    """The bulge, each cohort on its own panel, with the CURVATURE rather than a tertile split.

    Two changes from the first draft, both because the first draft misled me. Overlaying four
    cohorts on shared axes made their baselines compete when the claim is about SHAPE. And joining
    the binned means with a line made Fang '24 look like it had no hump, when in fact it has the
    STRONGEST curvature of the four; its 9,265 nuclei simply give noisy tail bins. So the bins are
    drawn as points with their standard errors and the LINE IS THE FITTED QUADRATIC.

    Curvature is also the better statistic for this claim than "middle third minus ends". A
    hierarchy predicts a concave curve with an interior peak; a two-state model predicts a monotone
    one. The b2 term tests exactly that, and it is negative with p < 1e-13 in all four cohorts.
    """
    s = load()
    fig = plt.figure(figsize=(PS.mm(float(os.environ.get("F3C_W", 170))),
                              PS.mm(float(os.environ.get("F3C_H", 55)))))
    ks = sorted(COHORT)
    lo, hi = s["differentiation_axis"].quantile([0.02, 0.98])
    L, B, W, H, GX = 0.062, 0.235, 0.202, 0.610, 0.037
    for i, k in enumerate(ks):
        ax = fig.add_axes([L + i * (W + GX), B, W, H])
        d = s[s.dataset == k]
        xv = d["differentiation_axis"].to_numpy()
        yv = d["luminal_progenitor"].to_numpy()
        beta, pval, vertex = quad(xv, yv)
        x, m, se = binned(d, "luminal_progenitor", nb=11, lo=lo, hi=hi)
        off = np.nanmean(m)
        ax.errorbar(x, m - off, yerr=1.96 * se, fmt="o", ms=2.2, lw=0, elinewidth=0.5,
                    color="#8B93A1", ecolor="#C9CFD8", zorder=2)
        gx = np.linspace(x[0], x[-1], 200)
        gy = beta[0] + beta[1] * gx + beta[2] * gx ** 2
        ax.plot(gx, gy - np.mean(beta[0] + beta[1] * x + beta[2] * x ** 2) + (np.nanmean(m) - off),
                color=P.RED, lw=1.4, zorder=3, solid_capstyle="round")
        ax.axhline(0, color=P.GRAYLT, lw=0.5, zorder=1)
        ax.set_title(f"{COHORT[k]}\n{len(d):,} nuclei", fontsize=AXIS, color=P.NAVY,
                     pad=2, loc="left", linespacing=1.35)
        ax.text(0.03, 0.05, f"$b_2$ {beta[2]:+.3f}", transform=ax.transAxes, fontsize=AXIS,
                ha="left", va="bottom", color=P.RED, fontweight="bold")
        ax.set_xlim(lo, hi)
        ax.set_ylim(-0.175, 0.175)
        ax.set_yticks([-0.1, 0.0, 0.1])
        ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
        ax.set_xticks([-1, 0, 1])
        if i: ax.set_yticklabels([])
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_linewidth(0.4)
        print(f"      {COHORT[k]:20s} b2 {beta[2]:+.5f}  p {pval:.1e}  vertex {vertex:+.2f}  "
              f"n {len(d):,}")
    fig.text(0.531, 0.048, "differentiation axis", fontsize=LAB, ha="center")
    fig.text(0.008, 0.575, "progenitor score, centred", fontsize=LAB, va="center", rotation=90)
    PS.audit(fig, {"cohort names": AXIS, "curvature": AXIS, "axis": AXIS, "axis labels": LAB},
             "F3c arch per cohort")
    PS.save(fig, f"{outdir('c')}/F3c_arch_per_cohort")



# =================================================================================================
# d  TF MOTIF MARKER STRENGTH ACROSS THE SIX LABELS, IN AXIS ORDER. 170 x 58 mm.
# =================================================================================================
NSHOW = 14


def panel_d():
    """A dot plot, not a heatmap, for the reason set out at the top of this file.

    THE ROWS ARE MOTIF SUPPORT PATTERNS, NOT INDIVIDUAL MOTIFS, and that is the whole design of
    this panel. Two earlier selection rules both failed on this file, in instructive ways.

    RANKING BY EFFECT SIZE returns the bZIP family and nothing else. JUNB, FOSL1, FOSL2, FOS, JUN,
    JUND, BACH1, BACH2, JDP2, NFE2 and SMARCC1 all sit at MeanDiff 8.3 to 11.7 in exactly ONE
    label, Normal_Myoepithelial, and are absent everywhere else. AP-1 at high z in a single group
    is the textbook dissociation-stress signature, and Normal_Myoepithelial is 44% Fang '24, the
    cohort that forms a disjoint island in the atlas embedding. Putting that block in a
    differentiation figure would be captioning a batch effect. It is excluded by a rule that does
    not mention it: A MOTIF CALLED IN ONLY ONE LABEL CANNOT SPEAK TO AN ORDERING, so a motif must
    be a marker in at least two of the six labels to be eligible. That drops 201 of 728.

    RANKING THE SURVIVORS BY EFFECT SIZE returns eleven forkheads out of sixteen rows. FOXA1,
    FOXA2, FOXA3, FOXB1, FOXB2, FOXC2, FOXD4, FOXD4L2-L6, FOXJ1, FOXJ2, FOXO3, FOXP3, FOXS1 and
    the rest carry the same three-label pattern at slightly different heights, and six of them
    carry NUMERICALLY IDENTICAL values, because these PWMs are not separable by this assay.
    Collapsing on the gene-symbol prefix does not fix it either; those are real distinct
    subfamilies that happen to be indistinguishable here.

    SO THE ROW IS THE PATTERN. Motifs are grouped by WHICH LABELS THEY MARK, the strongest of each
    group is drawn, and the row carries "+n" for how many others share that exact pattern. There
    are 49 distinct patterns among the 527 eligible motifs and the top 14 by effect size fill 61%
    of the grid, against 24% for the naive rule. "+123" on the FOXA1 row is not decoration: it is
    the honest statement that 124 motifs carry one pattern and the panel has one fact, not 124.

    RANKED ON THE FOUR WELL-POWERED LABELS, DISPLAYED ON ALL SIX. Luminal_Proliferating and
    Luminal_AR_high are 167 and 48 nuclei (P81), so letting them choose the rows would let 48
    nuclei pick what the figure is about. Their dots are drawn and their n is printed in red.

    Nothing about breast biology enters the selection, which is what makes the result worth
    printing: TP63 and TP73 land at the basal end and the forkheads at the luminal end anyway.
    """
    s = load()
    obs = s.groupby("label")["differentiation_axis"].mean()
    cols = sorted(ORDER, key=lambda L: obs[L])          # observed, not assumed
    n = s["label"].value_counts()
    powered = [c for c in cols if c not in UNDERPOWERED]

    c = pd.read_csv(CHROMVAR)
    c = c[c.group.isin(cols)].copy()
    c["tf"] = c["name"].str.rsplit("_", n=1).str[0]
    M = c.pivot_table(index="tf", columns="group", values="MeanDiff", aggfunc="max").reindex(columns=cols)
    Q = c.pivot_table(index="tf", columns="group", values="FDR", aggfunc="min").reindex(columns=cols)

    nlab = M.notna().sum(axis=1)
    elig = M[nlab >= 2]
    rank = elig[powered].abs().max(axis=1).sort_values(ascending=False)
    groups = {}
    for tf in rank.index:
        groups.setdefault(tuple(elig.loc[tf].notna()), []).append(tf)
    keys = sorted(groups, key=lambda k: -rank[groups[k][0]])[:NSHOW]
    reps = [groups[k][0] for k in keys]

    def position(tf):
        w = M.loc[tf].fillna(0).clip(lower=0).to_numpy()
        return float(np.average(np.arange(len(cols)), weights=w)) if w.sum() > 0 else len(cols) / 2
    rows = sorted(reps, key=lambda t: -position(t))     # basal end at the top
    share = {t: len(groups[tuple(elig.loc[t].notna())]) - 1 for t in rows}

    WD, HD = float(os.environ.get("F3D_W", 170)), float(os.environ.get("F3D_H", 68))
    compact = WD < 150          # 27 Nov 2026: a 103 mm build laid out in millimetres
    fig = plt.figure(figsize=(PS.mm(WD), PS.mm(HD)))
    ax = fig.add_axes([19.0 / WD, 0.275, 54.0 / WD, 0.575] if compact else [0.112, 0.275, 0.610, 0.575])
    # SAME RAMP AS FIGURE 1C AND FIGURE 2e, WHICH USE RdBu_r CLIPPED AT THE 95TH PERCENTILE, but
    # only its red half, and the reason is a property of the file rather than a design choice.
    # `chromVAR_markerTFs_celltype_v3.csv` is a ONE-SIDED MARKER TEST: all 1,699 of its MeanDiff
    # values are positive, none negative. A diverging map centred at zero would render a blue half
    # that this file can never populate, advertising a direction that was not measured. So the
    # scale runs 0 to the 95th percentile of the drawn values, in RdBu_r's own reds, and the
    # colours are identical to the positive side of 1C.
    cmap = LinearSegmentedColormap.from_list(
        "rdbu_r_pos", plt.get_cmap("RdBu_r")(np.linspace(0.5, 1.0, 256)))
    vals = M.loc[rows].to_numpy()
    lim = float(np.nanpercentile(vals[np.isfinite(vals)], 95))
    for j, L in enumerate(cols):
        for i, tf in enumerate(rows):
            v = M.loc[tf, L]
            if pd.isna(v):
                continue
            q = -np.log10(max(float(Q.loc[tf, L]), 1e-120))
            ax.scatter(j, i, s=8 + 62.0 * min(q, 60) / 60, c=[v], cmap=cmap,
                       vmin=0, vmax=lim, linewidths=0.25, edgecolors="white", zorder=3)
    ax.set_xlim(-0.6, len(cols) - 0.4)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([L.replace("_", " ") for L in cols], fontsize=AXIS, rotation=30,
                       ha="right", rotation_mode="anchor")
    for t in ax.get_xticklabels():
        t.set_color(P.INK)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([t if not share[t] else f"{t}  +{share[t]}" for t in rows],
                       fontsize=AXIS, style="italic")
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(True, color="#EEF0F3", lw=0.4, zorder=0)

    for j, L in enumerate(cols):
        ax.text(j, len(rows) - 0.25, f"{int(n[L]):,}", fontsize=AXIS, ha="center", va="bottom",
                color=P.RED if L in UNDERPOWERED else P.GRAY,
                fontweight="bold" if L in UNDERPOWERED else "normal")
    ax.text(-0.62, len(rows) - 0.25, "nuclei", fontsize=AXIS, ha="right", va="bottom", color=P.GRAY)
    # THE DIRECTION, STATED ONCE AND GRAPHICALLY, which is what the field does and what the
    # 25 Sept build left to the words "differentiation axis" in a caption.
    ax.annotate("", xy=(len(cols) - 0.4, len(rows) + 0.95), xytext=(-0.6, len(rows) + 0.95),
                annotation_clip=False,
                arrowprops=dict(arrowstyle="-|>,head_width=0.10,head_length=0.26", lw=0.7,
                                color=P.GRAY, shrinkA=0, shrinkB=0))
    ax.text(-0.6, len(rows) + 1.25, "labels ordered by mean differentiation axis", fontsize=AXIS,
            ha="left", va="bottom", color=P.GRAY, clip_on=False)

    cax = fig.add_axes([76.0 / WD, 0.400, 1.8 / WD, 0.430] if compact else [0.762, 0.400, 0.012, 0.430])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0, lim), cmap=cmap), cax=cax,
                      extend="max")
    cb.set_label("motif enrichment vs\nall other labels", fontsize=AXIS, labelpad=3)
    cb.ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
    cb.outline.set_linewidth(0.4)

    sx = fig.add_axes([88.5 / WD, 0.400, 13.5 / WD, 0.430] if compact else [0.858, 0.400, 0.085, 0.430])
    sx.axis("off")
    for k, q in enumerate([5, 20, 60]):
        sx.scatter(0.12, 0.70 - k * 0.22, s=8 + 62.0 * min(q, 60) / 60, c="#B8BDC7",
                   linewidths=0.25, edgecolors="white", transform=sx.transAxes, clip_on=False)
        sx.text(0.40, 0.70 - k * 0.22, f"{q}{'+' if q == 60 else ''}", fontsize=AXIS,
                va="center", transform=sx.transAxes, color=P.GRAY)
    sx.text(0.0, 0.90, "$-$log$_{10}$ FDR", fontsize=AXIS, transform=sx.transAxes, color=P.GRAY)
    fig.text(76.0 / WD if compact else 0.762, 0.300,
             "+n = others marking\nthe same set of labels" if compact else "+n = others marking the\nsame set of labels",
             fontsize=AXIS, color=P.GRAY, va="top", linespacing=1.5)

    PS.audit(fig, {"motifs": AXIS, "labels": AXIS, "n": AXIS, "key": AXIS}, "F3d motif cascade")
    PS.save(fig, f"{outdir('d')}/F3d_motif_cascade")
    cov = int(M.loc[rows].notna().sum().sum())
    print(f"      {len(elig)} of {len(M)} motifs eligible (marker in >=2 labels); "
          f"{len(groups)} distinct support patterns, top {NSHOW} shown")
    print(f"      grid fill {cov} of {len(rows)*len(cols)} ({100*cov/(len(rows)*len(cols)):.0f}%); "
          f"largest group +{max(share.values())}")
    print("      top (basal) " + ", ".join(rows[-3:]) + "  ...  " + ", ".join(rows[:3]) + " (luminal)")


if __name__ == "__main__":
    want = sys.argv[1:] or ["a", "b", "c", "d"]
    for L in want:
        {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d}[L]()
