#!/usr/bin/env python3
"""Builds panels of Figure 4 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import collections
import csv
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

# TICK AND ROW LABELS ARE BLACK, NOT THE CELL-TYPE COLOUR, everywhere in this figure. The
# palette is built for filled marks on white and several entries are pale: Luminal #ffbb78,
# Luminal_AR_high #98df8a, Luminal_Proliferating #ff9896. Set as 7 pt text at print size they
# their colours; only TEXT changes.
ROOT = "/path/to/scarlet"
PAN = f"{HERE}/panels"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT
CUR = "TissueType_curated__SEE_README_whitelist_is_source_of_truth"
EPI = ["Basal_Myoepithelial", "Normal_Myoepithelial", "Normal_Epithelium_Mixed",
       "Luminal", "Luminal_Proliferating", "Luminal_AR_high"]
WR = f"{ROOT}/analysis/reactivation/outputs/s5d_within_regner_result.csv"


def outdir(letter):
    d = os.environ.get("F4_OUT") or f"{PAN}/{letter}"   # 27 Nov 2026: final production override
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


# =================================================================================================
# a  THE TWO ARMS OF A POOLED CONTRAST ARE DIFFERENT CELL TYPES. 85 x 85 mm.
# =================================================================================================
def _tissue_by_cell():
    m = pd.read_csv(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv")
    m["tissue"] = (m[CUR].fillna("").str.strip().replace("", pd.NA)
                   .fillna(m["TissueType"].str.strip()))
    return dict(zip(m["Sample"], m["tissue"]))


def panel_a():
    """The two arms of a pooled contrast, drawn on the embedding.

    REPLACES a dumbbell of composition percentages. Following Sundaram et al., Science 385 (2024)
    Fig. 4A, which puts healthy breast cells on a UMAP and projects the cancer samples onto them,
    the argument is made by SHOWING that the arms occupy different territory rather than by
    tabulating how different they are. Same data, no bar chart.
    """
    u = pd.read_csv(f"{ROOT}/analysis/layer1_accessibility/outputs/s3_hierarchy/"
                    "f3a_umap_with_barcodes.csv")
    u["tissue"] = u["sample"].map(_tissue_by_cell())
    epi = u[u.celltype_v3.isin(EPI) & u.tissue.isin(["Tumour", "Normal"])]
    other = u[~u.index.isin(epi.index)]

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(85)))
    ax = fig.add_axes([0.035, 0.115, 0.930, 0.850])
    ax.scatter(other["UMAP1"], other["UMAP2"], s=0.5, c="#EDEFF2", linewidths=0,
               rasterized=True, zorder=1)
    col = {"Normal": "#2E7D52", "Tumour": P.RED}
    sh = epi.sample(frac=1.0, random_state=0)
    ax.scatter(sh["UMAP1"], sh["UMAP2"], s=0.8, c=[col[t] for t in sh["tissue"]],
               linewidths=0, rasterized=True, alpha=0.75, zorder=2)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    n = epi["tissue"].value_counts()
    ax.text(0.015, 0.985, f"{int(n['Normal']):,} normal", transform=ax.transAxes, fontsize=AXIS,
            color="#2E7D52", va="top", ha="left", fontweight="bold")
    ax.text(0.015, 0.940, f"{int(n['Tumour']):,} tumour", transform=ax.transAxes, fontsize=AXIS,
            color=P.RED, va="top", ha="left", fontweight="bold")
    # 27 Nov 2026: these are all nuclei outside the six-state comparison, epithelial ones included
    # under the embedding, in the empty foot of the canvas: the longer, accurate name no longer
    # fits the top-left corner without running into the clusters
    ax.text(0.015, -0.025, f"grey: {len(other):,} nuclei outside the six-state comparison",
            transform=ax.transAxes, fontsize=AXIS, color=P.GRAY, va="top", ha="left")
    PS.audit(fig, {"counts": AXIS}, "F4a arms on the embedding")
    PS.save(fig, f"{outdir('a')}/F4a_arms_on_embedding", dpi=600)
    t = pd.crosstab(epi.celltype_v3, epi.tissue).reindex(EPI).fillna(0)
    d = 100 * t["Tumour"] / t["Tumour"].sum() - 100 * t["Normal"] / t["Normal"].sum()
    print(f"      {len(epi):,} epithelial nuclei with a curated tissue call")
    print(f"      largest composition shift {d.abs().max():.1f} points, "
          f"{d.abs().idxmax().replace('_',' ')}")


# =================================================================================================
# b  THE CONTRAST RUN ONE LINEAGE AT A TIME. 85 x 85 mm.
# =================================================================================================
GM = f"{ROOT}/analysis/reactivation/outputs/s5d_regner_group_means.csv"


def panel_b():
    """Cell type beats tissue, as a correlogram. Stolen from Regner Fig. 4c,d.

    Every one of the 627,812 peaks, in 31 Regner patient-arms, collapsed to the four groups. The
    number that carries the section is off the diagonal: **Luminal normal against Luminal TUMOUR is
    0.939, while Luminal normal against Myoepithelial NORMAL is 0.810.** A luminal cell taken from a
    tumour resembles a luminal cell from normal tissue more than a normal luminal cell resembles a
    normal myoepithelial one. That is what "lineage-restricted" means, in one panel, measured.

    Worth knowing and it goes in the legend rather than on the panel: tumour arms are far more
    variable among themselves than normal arms are, same-cell-type tumour-tumour r = 0.544 against
    normal-normal r = 0.899, because the tumour side is 11 or 12 patients and the normal side is 4.
    """
    gm = pd.read_csv(GM)
    cols = [c for c in gm.columns if "__" in c]
    meta = [tuple(c.split("__")) for c in cols]
    G = {}
    for c, (ct, ti, _) in zip(cols, meta):
        G.setdefault((ct, ti), []).append(c)
    keys = sorted(G)
    M = np.column_stack([gm[G[k]].to_numpy().mean(1) for k in keys])
    C = np.corrcoef(M.T)
    SHORT = {"Luminal": "Luminal", "Normal_Myoepithelial": "Myoepi."}
    lab = [f"{SHORT.get(k[0], k[0])}\n{k[1].lower()}" for k in keys]
    n = len(keys)

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(72)))
    ax = fig.add_axes([0.235, 0.135, 0.580, 0.720])
    # SAME RAMP AS FIGURE 1C, FIGURE 2e AND FIGURE 3d: RdBu_r centred at zero. Correlations are a
    # signed quantity on a fixed [-1, 1] scale, so the scale is fixed there rather than clipped to
    # the data; a correlogram whose colour depends on which cells happen to be in it cannot be
    # compared with the one in the next paper.
    cmap = plt.get_cmap("RdBu_r")
    norm = plt.Normalize(-1, 1)
    RMAX = 0.46
    for i in range(n):
        for j in range(n):
            if j > i:
                continue
            r = C[i, j]
            ax.add_patch(plt.Circle((j, n - 1 - i), RMAX * max(abs(r), 0.18),
                                    facecolor=cmap(norm(r)), lw=0, zorder=2))
            ax.text(j, n - 1 - i, f"{r:.2f}".lstrip("0") if r < 1 else "1",
                    fontsize=AXIS, ha="center", va="center",
                    color="white" if abs(r) > 0.55 else P.INK, zorder=3)
    # the faint cell grid the corrplot idiom uses, which is what makes it read as a matrix
    for k in range(n + 1):
        ax.plot([-0.5, n - 0.5], [k - 0.5, k - 0.5], color="#E5E7EB", lw=0.4, zorder=1)
        ax.plot([k - 0.5, k - 0.5], [-0.5, n - 0.5], color="#E5E7EB", lw=0.4, zorder=1)
    ax.set_xlim(-0.5, n - 0.5); ax.set_ylim(-0.5, n - 0.5)
    ax.set_xticks(range(n)); ax.set_xticklabels(lab, fontsize=AXIS)
    ax.xaxis.set_ticks_position("top"); ax.xaxis.set_label_position("top")
    ax.set_yticks(range(n)); ax.set_yticklabels(lab[::-1], fontsize=AXIS)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_color(P.INK)
    ax.tick_params(length=0, pad=3)
    ax.set_aspect("equal")
    for sp in ax.spines.values():
        sp.set_visible(False)

    cax = fig.add_axes([0.855, 0.190, 0.024, 0.610])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label("Pearson r", fontsize=AXIS, labelpad=2)
    cb.set_ticks([-1, -0.5, 0, 0.5, 1])
    cb.ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
    cb.outline.set_linewidth(0.4)
    fig.text(0.015, 0.035, "all 627,812 peaks, 31 Regner patient-arms",
             fontsize=AXIS, color=P.GRAY, va="baseline")
    PS.audit(fig, {"group names": AXIS, "r values": AXIS, "key": AXIS}, "F4b correlogram")
    PS.save(fig, f"{outdir('b')}/F4b_lineage_beats_tissue")
    for i, a_ in enumerate(lab):
        for j, b_ in enumerate(lab):
            if j < i:
                print(f"      {a_.replace(chr(10),' '):26s} vs {b_.replace(chr(10),' '):26s} r {C[i,j]:.3f}")


# =================================================================================================
# c  THE CHANGE ITSELF, NAMED. 85 x 85 mm.
# =================================================================================================
ANN = f"{ROOT}/analysis/layer4_tumour_normal/outputs/annotated"
SETS = [("Luminal", "Luminal"), ("Normal_Myoepithelial", "Normal Myoepithelial")]
NTOP = 6


def panel_c():
    """The change itself, named. Effect size and confidence on regions a reader can look up.

    REPLACES THE PER-LINEAGE VOLCANOES OF 25 SEPTEMBER, which themselves replaced a mirror bar
    chart. The volcano was the right instinct and the wrong device for this literature.

    A SURVEY OF 26 ACCESSIBILITY-ATLAS PAPERS FOUND THE PHRASE "VOLCANO PLOT" ZERO TIMES IN CORCES
    2018, SUNDARAM 2024 AND IGLESIA 2024, the three flagship tumour-versus-normal chromatin papers,
    and Terekhanova 2023 has none either. Peak-level volcanoes cluster in the lower-profile papers.
    The reason is not fashion: a volcano over 1,832 and 5,101 anonymous points spends most of a
    panel on ink carrying no identity, and the reader cannot look anything up. Where the device is
    used well, Terekhanova Fig. 4a, THE ENTITY COUNT IS SHRUNK FIRST, to about 700 TFs rather than
    500,000 peaks, with roughly ten labels and dot size doing a second job.

    So the entity count is shrunk here instead, to the regions that can be named. Top NTOP gained
    and NTOP lost per lineage by FDR, ties broken on effect size, one row per nearest gene and
    genes deduplicated so one locus cannot occupy three rows. Unnamed LOC identifiers are dropped
    from the LABEL LIST only, never from the analysis, because a row a reader cannot look up does
    not do the job this panel exists for; every count printed is over the full set. Dot area is
    confidence, position is effect, colour is direction. THE TOTALS STAY ON THE PANEL because the
    volcano's one real advantage was showing how many, and a named subset would otherwise hide it.

    THE SIGN CONVENTION IS LOAD-BEARING AND WAS WRONG ONCE. Both DAR files store their effect as
    POSITIVE in their own direction, verified: the lost set runs +1.00 to +7.09. Drawn raw, gained
    and lost both pile onto the right half and the panel means nothing. The lost set is negated
    onto a shared tumour-versus-normal axis, here as in the volcano it replaces.

    THE COUNTS SIT INSIDE THE AXES, IN THE TWO CORNERS THE DOTS CANNOT REACH. Placed above the
    """
    # 110 mm WIDE, NOT 85. A 30% increase asked for on 27 September: at 85 mm the gene names and the
    # dot field were competing for the same horizontal space and the names won, leaving the dots
    # crushed into the right-hand third. Height is unchanged.
    # 27 Nov 2026, final production: F4C_SIDE_W_MM / F4C_SIDE_H_MM put the two lineages side by side
    # at full width for the supplement (same rows, same scale); unset, the stacked 110 x 85 mm build.
    side = "F4C_SIDE_W_MM" in os.environ
    if side:
        WS, HS = float(os.environ["F4C_SIDE_W_MM"]), float(os.environ.get("F4C_SIDE_H_MM", 60.0))
        fig = plt.figure(figsize=(PS.mm(WS), PS.mm(HS)))
        LAB_MM, GAP_MM = 18.0, 8.0
        aw_mm = (WS - 2 * LAB_MM - GAP_MM - 2.0) / 2
        pos = [[(LAB_MM + k * (aw_mm + GAP_MM + LAB_MM)) / WS, 10.0 / HS, aw_mm / WS,
                (HS - 19.0) / HS] for k in range(2)]   # 9 mm on top: the title, then the totals
    else:
        fig = plt.figure(figsize=(PS.mm(110), PS.mm(85)))
    L, B, W, H = 0.240, 0.115, 0.655, 0.365
    for k, (ct, lab) in enumerate(SETS):
        ax = fig.add_axes(pos[k] if side else [L, B + (1 - k) * (H + 0.085), W, H])
        up = pd.read_csv(f"{ANN}/Layer4b_{ct}_Tumour_DARs_annotated.csv")
        dn = pd.read_csv(f"{ANN}/Layer4b_{ct}_Normal_DARs_annotated.csv")
        rows = []
        for d, colr, sign in ((dn, "#2C5F8A", -1.0), (up, P.RED, 1.0)):
            d = d.copy()
            d["fdr"] = pd.to_numeric(d["FDR"], errors="coerce")
            d["fc"] = sign * pd.to_numeric(d["Log2FC"], errors="coerce")
            d = d.dropna(subset=["fdr", "fc", "nearest_gene"])
            d = d[~d["nearest_gene"].astype(str).str.match(r"^LOC\d+$")]
            d = (d.sort_values(["fdr", "fc"], ascending=[True, sign < 0])
                   .drop_duplicates("nearest_gene").head(NTOP))
            for _, r in d.iterrows():
                rows.append((r["nearest_gene"], r["fc"], r["fdr"], colr))
        rows.sort(key=lambda r: r[1])
        y = np.arange(len(rows))
        q = -np.log10(np.clip([r[2] for r in rows], 1e-300, 1))
        ax.scatter([r[1] for r in rows], y, s=6 + 46 * np.clip(q, 0, 12) / 12,
                   c=[r[3] for r in rows], linewidths=0.25, edgecolors="white", zorder=3)
        ax.axvline(0, color=P.GRAYLT, lw=0.5, zorder=1)
        ax.set_yticks(y)
        ax.set_yticklabels([r[0] for r in rows], fontsize=AXIS, style="italic")
        for t, r in zip(ax.get_yticklabels(), rows):
            t.set_color(r[3])
        ax.set_ylim(-0.8, len(rows) - 0.2)
        ax.set_xlim(-8.2, 8.2)
        ax.set_xticks([-6, -3, 0, 3, 6])
        ax.tick_params(axis="y", length=0, pad=1.5)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#F1F3F5", lw=0.4, zorder=0)
        ax.set_title(lab, fontsize=AXIS, color=P.INK, loc="left", pad=11 if side else 2)
        if side:
            # 27 Nov 2026: each total above the half of the axis its regions fall on, lost on the
            # negative side and gained on the positive, instead of in the corners the dots avoid
            ax.text(0.0, 1.015, f"{len(dn):,} lost", transform=ax.transAxes, fontsize=AXIS,
                    ha="left", va="bottom", color="#2C5F8A", fontweight="bold")
            ax.text(1.0, 1.015, f"{len(up):,} gained", transform=ax.transAxes, fontsize=AXIS,
                    ha="right", va="bottom", color=P.RED, fontweight="bold")
        else:
            ax.text(0.02, 0.95, f"{len(dn):,} lost", transform=ax.transAxes, fontsize=AXIS,
                    ha="left", va="top", color="#2C5F8A", fontweight="bold")
            ax.text(0.98, 0.06, f"{len(up):,} gained", transform=ax.transAxes, fontsize=AXIS,
                    ha="right", va="bottom", color=P.RED, fontweight="bold")
        frame(ax, "log2 fold-change, tumour versus normal" if (k == 1 or side) else None)
        ax.tick_params(axis="y", length=0)
        print(f"      {ct:24s} gained {len(up):>6,}  lost {len(dn):>6,}  "
              f"top: {', '.join(r[0] for r in rows[-3:])}")
    PS.audit(fig, {"genes": AXIS, "counts": AXIS, "titles": AXIS, "axis": AXIS,
                   "axis label": LAB}, "F4c named regions")
    PS.save(fig, f"{outdir('c')}/F4c_named_regions")


# =================================================================================================
# c  IT REPRODUCES INSIDE A SINGLE COHORT. 85 x 85 mm.
# =================================================================================================
def panel_d():
    """Each DAR set against the matched background it was tested on.

    TWO WRONG VERSIONS PRECEDED THIS ONE AND BOTH ARE INSTRUCTIVE.

    A forest of four z scores was the first. It tells the reader which passed and shows them
    nothing else.

    A per-patient dot plot was the second, and it was WORSE THAN DULL, IT WAS WRONG. Reading
    `s5d_within_regner_test.py` rather than assuming: the statistic is NOT a patient-level
    comparison. It builds a per-peak tumour-minus-normal axis, takes its mean over the DAR set, and
    compares that to a background expectation matched on measured BREADTH and MEAN ACCESSIBILITY.
    Plotted naively per patient, `Luminal | gained in tumour` comes out at -0.049, below its normal
    patients, because tumour samples sit globally lower on that axis after CPM and log1p. The
    published shift is +0.176 precisely BECAUSE the matched background is subtracted. A per-patient
    panel would have shown a gained set going down.

    So the panel draws what the test actually does: the matched-background distribution, and where
    the observed set falls on it. sd is recovered as shift / z, which is exact because the test is
    a normal approximation. The set that fails is the one sitting inside its own null.
    """
    w = pd.read_csv(WR)
    q1 = w[w.question == "Q1"].copy().reset_index(drop=True)
    # 110 mm WIDE, NOT 85, a 30% increase asked for on 27 September. The four row labels are long
    # ("Normal Myoepithelial gained in tumour") and at 85 mm they were eating the plotting area the
    # null distributions need. Height is unchanged.
    # 27 Nov 2026: F4D_W_MM / F4D_H_MM replot narrower for the supplement, keeping the 28 mm label
    # column; unset, the 110 x 85 mm build.
    WD, HD = float(os.environ.get("F4D_W_MM", 110.0)), float(os.environ.get("F4D_H_MM", 85.0))
    fig = plt.figure(figsize=(PS.mm(WD), PS.mm(HD)))
    L, B, W, H, G = 0.255, 0.15, 0.621, 0.158, 0.05
    if "F4D_W_MM" in os.environ:
        L = 28.05 / WD; W = (WD - 28.05 - 3.0) / WD
    for i, r in q1.iterrows():
        ax = fig.add_axes([L, B + (len(q1) - 1 - i) * (H + G), W, H])
        sd = abs(r["shift"] / r["z"])
        lim = max(abs(r["shift"]) * 1.35, 4.2 * sd)
        x = np.linspace(-lim, lim, 400)
        dens = np.exp(-0.5 * (x / sd) ** 2)
        ok = r["verdict"].strip().upper() == "REPRODUCES"
        col = P.RED if ok else "#8B93A1"
        ax.fill_between(x, 0, dens, color="#D8DCE3", lw=0, zorder=2)
        ax.plot([r["shift"]] * 2, [0, 1.16], color=col, lw=1.6, zorder=4, solid_capstyle="butt")
        # Anchored to the axes, not to the line: centred on the shift it overran the canvas
        # whenever the observation sat far out, which is exactly the interesting case.
        ax.text(0.995, 1.02, f"z {r['z']:+.1f}", transform=ax.transAxes, fontsize=AXIS,
                color=col, ha="right", va="bottom", fontweight="bold" if ok else "normal")
        ax.set_xlim(-lim * 1.02, lim * 1.02); ax.set_ylim(0, 1.75)
        ax.set_yticks([]); ax.set_xticks([])
        ax.text(-lim * 1.08, 0.55, r["cell"].replace("_", " ").replace(" | ", "\n"), fontsize=AXIS,
                ha="right", va="center", color=P.INK)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.axhline(0, color=P.GRAYLT, lw=0.5, zorder=1)
        print(f"      {r['cell']:44s} shift {r['shift']:+8.4f}  sd {sd:.5f}  z {r['z']:+8.2f}  "
              f"{r['verdict']}")
    fig.text(L + W / 2 if "F4D_W_MM" in os.environ else 0.622, 0.045,
             "shift against the matched background", fontsize=LAB, ha="center")
    PS.audit(fig, {"set names": AXIS, "z values": AXIS, "axis label": AXIS},
             "F4d set against its null")
    PS.save(fig, f"{outdir('d')}/F4d_within_cohort_control")


# =================================================================================================
# d  THE REGIONS GAINED IN LUMINAL TUMOUR ARE WHERE INHERITED RISK SITS. 85 x 85 mm.
# =================================================================================================
# ALL THREE BARS ARE THE SAME REGION SET SINCE 27 NOVEMBER 2026. The third bar was
# `Layer4a | all epithelium | gained in tumour` x fachal_overall (2.27-fold, q 0.016), a different
# foreground from the luminal set the legend names, so a reader took a pooled-epithelium result for
# a luminal one. It is now the luminal set against all credible variants, which is NOT significant
# (2.41-fold, q 0.078), and colour now marks q < 0.05 rather than the region set.
QUOTABLE = [("Layer4b | Luminal | gained in tumour", "fachal_ERpos"),
            ("Layer4b | Luminal | gained in tumour", "fachal_strong"),
            ("Layer4b | Luminal | gained in tumour", "fachal_overall")]
# observed, expected, fold, BH q across all 528, as quoted in the Results and Table SM24
EXPECT_F4 = {"fachal_ERpos": (6, 0.563, 10.650, 0.0117), "fachal_strong": (12, 2.471, 4.856, 0.0066),
             "fachal_overall": (14, 5.809, 2.410, 0.0779)}
NICE = {"fachal_ERpos": "ER-positive\ncredible sets", "fachal_strong": "strong\ncredible sets",
        "fachal_overall": "all\ncredible sets"}


def panel_e():
    m = pd.read_csv(f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812/"
                    "l5_measured_breadth_screen.csv")
    rows = []
    for st, tr in QUOTABLE:
        r = m[(m["set"] == st) & (m["trait"] == tr)]
        assert len(r) == 1, f"{st} x {tr} not found once"
        rows.append((st, tr, float(r.fold_measured.iloc[0]), int(r.observed.iloc[0]),
                     float(r.exp_measured.iloc[0]), float(r.padj_measured.iloc[0])))
        o, e, f, q = EXPECT_F4[tr]
        _, _, fold_, obs_, exp_, padj_ = rows[-1]
        assert (obs_, round(exp_, 3), round(fold_, 3), round(padj_, 4)) == (o, e, f, q), \
            f"{tr}: {obs_}, {exp_:.3f}, {fold_:.3f}, {padj_:.4f} drifted from the record {o, e, f, q}"

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(85)))
    ax = fig.add_axes([0.335, 0.175, 0.600, 0.760])
    y = np.arange(len(rows))[::-1]
    for i, (st, tr, fold, obs, exp, padj) in enumerate(rows):
        col = P.RED if padj < 0.05 else "#8B93A1"
        ax.barh(y[i], fold, height=0.58, color=col, lw=0, zorder=2)
        # The observed and expected counts were drawn inside the bar and collided with the fold
        # label on the short ones. They are legend material, not panel material.
        ax.text(fold + 0.30, y[i], f"{fold:.1f}x", fontsize=AXIS, va="center", ha="left",
                color=col, fontweight="bold")
    ax.axvline(1, color=P.GRAYLT, lw=0.6, ls=(0, (2.4, 1.8)), zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels([NICE[t] for _, t, *_ in rows], fontsize=AXIS)
    ax.set_ylim(-0.55, len(rows) - 0.45)
    ax.set_xlim(0, 13.2)
    ax.set_xticks([0, 5, 10])
    frame(ax, "fold enrichment for breast risk variants")
    PS.audit(fig, {"variant sets": AXIS, "folds": AXIS, "axis": AXIS, "notes": AXIS,
                   "axis label": LAB}, "F4e inherited risk")
    PS.save(fig, f"{outdir('e')}/F4e_inherited_risk")
    for st, tr, fold, obs, exp, padj in rows:
        print(f"      {st:46s} {tr:16s} {fold:6.2f}x  {obs:3d} obs / {exp:6.2f} exp  padj {padj:.4f}")
    print("      OMITTED ON PURPOSE: Normal_Myoepithelial gained x gwascat_ERneg at 16.44x, "
          "because that set does not reproduce within cohort (z -1.83)")


# =================================================================================================
# f  THE RESTRICTION TEST, WITH THE NON-MATCHING LINEAGES AS NEGATIVE CONTROLS. 170 x 62 mm.
# =================================================================================================
EPI = ["Basal_Myoepithelial", "Normal_Myoepithelial", "Luminal_Proliferating",
       "Luminal_AR_high", "Normal_Epithelium_Mixed", "Luminal"]
# FULL CELL-TYPE NAMES, NOT ABBREVIATIONS. At 85 mm each column got about 9 mm and the names had
# a reader has to decode is worse than a wider panel. The panel is drawn at 170 mm instead, which
# gives each column about 25 mm and lets the names be set in full.
CPM = f"{ROOT}/analysis/alphagenome/outputs/peak_activity_by_celltype_v3_CPM.tsv.gz"
NPERM = 300


def panel_f():
    """Does each lineage's change stay inside that lineage's own chromatin? THE SECTION'S CLAIM.

    REPLACES THE AREA-PROPORTIONAL VENN OF 25 SEPTEMBER, which was wrong in three separate ways.

    ONE, IT JOINED ON A KEY THAT IS NOT UNIQUE. `idx` is ArchR's per-chromosome peak index, so
    chr2:3222607 and chr19:1074722 are both "735". Twenty-seven idx values in the luminal gained
    set alone appear on more than one chromosome. Intersecting on it OVERSTATED the overlap by
    2.6-fold for gained, 165 against the true 63, and 1.9-fold for lost, 1,297 against 690. Both
    printed Jaccards were inflated. Joining on `peak`, or on (seqnames, start), gives 63 and 690.

    TWO, THE ASYMMETRY IT WAS BUILT AROUND IS AN ARTEFACT OF SET SIZE. Its claim was that loss is
    three times more shared than gain, 5.8% against 1.5%. Against a signal-matched null the two
    are the same: gained 2.18-fold over null, lost 2.33-fold. The raw percentages differ only
    because the lost sets are three times larger. Nothing should be made of the difference.

    THREE, AND FATALLY, A SET-OVERLAP COUNT CANNOT TEST RESTRICTION AT ALL. Of 4,300 regions gained
    by either lineage, 63 are shared. That reads as near-disjoint, but two sets of this size drawn
    from 627,812 peaks would share 7.4 by chance, so the observed overlap is 8.5-fold ABOVE chance,
    not below it. The number points the opposite way from the sentence it was printed under. A
    survey of 26 accessibility-atlas papers reaches the same verdict from the other direction and
    classes overlap panels as "necessary but not sufficient: it shows subtypes differ, not that a
    subtype's change targets its cell of origin".

    WHAT THE FIELD DOES INSTEAD, and what this panel does: put the NON-MATCHING lineages in the
    panel as internal negative controls and show they do not move. Iglesia et al., Nature Cancer
    2024, Fig. 4e/f is the best-in-class version, mirrored row-blocked motif heatmaps in which the
    luminal-progenitor block is red and the luminal-mature block uniformly blue in basal tumours,
    and the reverse in luminal tumours.

    THE STATISTIC. For each changed set, its mean accessibility in EVERY normal epithelial label,
    row-centred so the quantity is "more open here than in the average epithelial label", scored
    against a null of equal size matched on that set's own accessibility distribution in 20 bins,
    300 permutations. USING ALL SIX LABELS AS COLUMNS IS WHY THIS IS ROBUST: an earlier two-pole
    version of the same test flipped sign when the myoepithelial pole was swapped from
    Normal_Myoepithelial to Basal_Myoepithelial, which is the definitional sensitivity that already
    retracted P84's promoter shift. No pole is chosen here, so it cannot arise.

    THE RESULT IS STRONGER THAN "THEY CHANGE DIFFERENT REGIONS". Every luminal set is negative
    across all three myoepithelial and mixed labels, every myoepithelial set is negative across all
    three luminal labels, so neither lineage reaches into the other's chromatin. And the change
    does not merely stay inside a compartment, IT MOVES ALONG ONE: the myoepithelial arm loses
    Normal_Myoepithelial chromatin and gains Basal_Myoepithelial chromatin, while the luminal arm
    gains luminal-specific chromatin and sheds chromatin whose strongest normal home is
    Normal_Myoepithelial. Both lineages end up more lineage-restricted, not less.

    THE SELF-COLUMNS ARE OUTLINED BECAUSE THEY PARTLY RESTATE THEIR OWN DEFINITION. A set defined
    by a contrast run inside label X will score high on label X, and for Luminal the atlas column
    pools 84k tumour against 8k normal nuclei so the circularity is real. Those cells carry a
    dotted border. The claim rests on the other columns, none of which is circular.
    """
    rng = np.random.default_rng(0)
    cpm = pd.read_csv(CPM, sep="\t")
    pos = {p: i for i, p in enumerate(cpm["peak"])}
    X = np.log2(cpm[EPI].to_numpy() + 1)
    Z = X - X.mean(axis=1, keepdims=True)
    sig = np.log1p(cpm[EPI].mean(axis=1).to_numpy())
    nb = 20
    edges = np.quantile(sig, np.linspace(0, 1, nb + 1)); edges[-1] += 1e-9
    b = np.clip(np.digitize(sig, edges) - 1, 0, nb - 1)
    pool = [np.where(b == k)[0] for k in range(nb)]

    def matched(ix):
        c = np.bincount(b[ix], minlength=nb)
        return np.concatenate([rng.choice(pool[k], size=n, replace=False)
                               for k, n in enumerate(c) if n])

    rows = [("Luminal", "Tumour", "Luminal\ngained"), ("Luminal", "Normal", "Luminal\nlost"),
            ("Normal_Myoepithelial", "Tumour", "Myoepithelial\ngained"),
            ("Normal_Myoepithelial", "Normal", "Myoepithelial\nlost")]
    M = np.zeros((len(rows), len(EPI)))
    for r, (ct, arm, _) in enumerate(rows):
        d = pd.read_csv(f"{ANN}/Layer4b_{ct}_{arm}_DARs_annotated.csv")
        ix = np.array([pos[p] for p in d["peak"]])          # `peak`, NEVER `idx`
        obs = Z[ix].mean(axis=0)
        null = np.array([Z[matched(ix)].mean(axis=0) for _ in range(NPERM)])
        M[r] = (obs - null.mean(0)) / null.std(0)
        print(f"      {ct:22s} {arm:7s} n {len(ix):6,}  " +
              " ".join(f"{v:+7.1f}" for v in M[r]))
    # WRITTEN 3 November 2026 so the Results can quote the panel: until then the z matrix was only
    # printed, and the record held the design but no number.
    pd.DataFrame(M, index=[r[2].replace("\n", " ") for r in rows], columns=EPI).round(2).to_csv(
        f"{outdir('f')}/F4f_lineage_restriction_z.csv", index_label="changed_set")

    fig = plt.figure(figsize=(PS.mm(170), PS.mm(62)))
    ax = fig.add_axes([0.132, 0.355, 0.715, 0.545])
    lim = float(np.nanpercentile(np.abs(M), 95))
    im = ax.pcolormesh(M, cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=0, vmin=-lim, vmax=lim),
                       edgecolors="white", linewidth=0.6)
    # the cell whose column is the label the contrast was run in
    for r, (ct, _, _) in enumerate(rows):
        c = EPI.index(ct)
        ax.add_patch(Rectangle((c, r), 1, 1, fill=False, lw=0.8, ls=(0, (1.6, 1.2)),
                               edgecolor=P.INK, zorder=5))
    ax.set_xticks(np.arange(len(EPI)) + 0.5)
    ax.set_xticklabels([l.replace("_", " ") for l in EPI], fontsize=AXIS, rotation=32,
                       ha="right", rotation_mode="anchor")
    for t in ax.get_xticklabels():
        t.set_color(P.INK)
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels([r[2] for r in rows], fontsize=AXIS, linespacing=1.25)
    ax.tick_params(length=0, pad=2)
    ax.invert_yaxis()
    for sp in ax.spines.values():
        sp.set_visible(False)
    # the compartment split, drawn once so the negative controls are visible as a block
    ax.axvline(2, color=P.INK, lw=0.9, zorder=6)
    ax.text(1.0, -0.22, "myoepithelial", fontsize=AXIS, ha="center", va="bottom", color=P.GRAY)
    ax.text(4.0, -0.22, "luminal", fontsize=AXIS, ha="center", va="bottom", color=P.GRAY)

    cax = fig.add_axes([0.876, 0.355, 0.012, 0.545])
    cb = fig.colorbar(im, cax=cax, extend="both")
    cb.set_label("z vs matched null", fontsize=AXIS, labelpad=2)
    cb.ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
    cb.outline.set_linewidth(0.4)
    fig.text(0.008, 0.035, "dotted border: the label the contrast was run in",
             fontsize=AXIS, color=P.GRAY, va="baseline")

    PS.audit(fig, {"labels": AXIS, "sets": AXIS, "key": AXIS}, "F4f restriction")
    PS.save(fig, f"{outdir('f')}/F4f_lineage_restriction")


if __name__ == "__main__":
    want = sys.argv[1:] or ["a", "b", "c", "d", "e", "f"]
    for L in want:
        {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d, "e": panel_e,
         "f": panel_f}[L]()
