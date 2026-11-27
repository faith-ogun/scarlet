#!/usr/bin/env python3
"""Builds panels of Figure 6 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

ROOT = "/path/to/scarlet"
L3 = f"{ROOT}/analysis/layer3_peak2gene/outputs"
L5O = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812"
PAN = f"{HERE}/panels"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

# figure in BioRender and has put f and h into 85 mm columns and i into roughly two thirds of the
# page, so their type shrinks with them: a 7 pt label in an f drawn at 170 mm prints at 3.5 pt once
# f is placed at 85. The panel's OWN size and proportion do not change, only the point sizes drawn
# on it, so that after her scale the type lands on the 7 pt floor rather than under it.
PLACED_MM = {"f": float(os.environ.get("F6_PLACED_F", 85.0)), "g": float(os.environ.get("F6_PLACED_G", 85.0))}  # 27 Nov 2026
DRAWN_MM = {"f": 170.0, "g": 170.0}


def fonts(letter):
    """Set this panel's type from the width it will actually be placed at."""
    global AXIS, LAB
    k = DRAWN_MM.get(letter, 1.0) / PLACED_MM.get(letter, DRAWN_MM.get(letter, 1.0))
    AXIS, LAB = PS.AXIS_PT * k, PS.LABEL_PT * k
    return k
LUM, BAS = P.SUBTYPE["Luminal"], P.SUBTYPE["Basal"]
HER2, TAMR = P.SUBTYPE["HER2"], P.SUBTYPE["Luminal_TamR"]


def outdir(letter):
    d = os.environ.get("F6_OUT") or f"{PAN}/{letter}"   # 27 Nov 2026: final production override
    os.makedirs(d, exist_ok=True)
    return d


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def stack(ax, entries, x=0.03, top=0.97, pitch_mm=2.9, ha="left", va="top"):
    """A tight stacked series key inside an axes, (text, colour) top down, pitch fixed in mm.
    Lifted from the Figure 7 builder with panel f, 2 October 2026, so the panel draws identically
    to the version that was Figure 7b."""
    h_mm = ax.get_position().height * ax.figure.get_size_inches()[1] * PS.MM
    step = pitch_mm / h_mm
    for k, (txt, col) in enumerate(entries):
        ax.text(x, top - k * step, txt, transform=ax.transAxes, fontsize=AXIS, color=col,
                ha=ha, va=va)


def frame(ax, xlab=None, ylab=None):
    if xlab: ax.set_xlabel(xlab, fontsize=LAB, labelpad=2)
    if ylab: ax.set_ylabel(ylab, fontsize=LAB, labelpad=2)
    ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.4)


# =================================================================================================
# a  THE MAP AND ITS CONFIDENCE STRUCTURE. 85 x 58 mm.
#
# The count alone is the least informative thing about this map. 67,301 links sounds like a lot
# until the support structure is drawn: 25,366 of them have NO independent support, and only 101,
# **0.15%**, reach tier 1. A reader choosing links for follow-up needs that shape, not the total.
# =================================================================================================
def panel_a():
    """THE STACKING WAS FAKE AND THAT WAS THE WHOLE PROBLEM. The first version drew a stacked bar of
    support counts inside each tier and gave it a four-colour key. But tier and support count are
    the SAME VARIABLE: T1 is two or three supports, T2 is one or two, T3 is exactly one, T4 is
    none. So every bar was a single solid block, the four colours restated the four tier labels
    already on the axis, and the key sat on top of the T4 bar it was describing.

    What the panel is actually for is one fact: **almost nothing in this map has independent
    support.** So the only encoding that earns its place is whether a link has any support at all,
    which is two colours, and the support range belongs in the tier label where a reader meets it.
    """
    t = pd.read_csv(f"{L3}/TableA7_enhancer_gene_confidence_tiers.csv")
    ct = pd.crosstab(t.confidence_tier, t.n_independent_supports).reindex(["T1", "T2", "T3", "T4"])
    ct = ct.fillna(0)
    tot = ct.sum(axis=1)
    rng = {}
    for tier in ct.index:
        nz = [int(c) for c in ct.columns if ct.loc[tier, c] > 0]
        rng[tier] = (f"{min(nz)} to {max(nz)} supports" if min(nz) != max(nz)
                     else ("no support on any axis" if min(nz) == 0  # 27 Nov 2026 wording
                           else f"{min(nz)} support" + ("s" if min(nz) > 1 else "")))

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(58)))
    # 27 Nov 2026: the labels state the rule in a7_confidence_tiers.py rather than support ranges,
    # which overlapped (T1 "2 to 3", T2 "1 to 2") and did not say why a link sat in its tier.
    RULE = {"T1": "C plus E or N", "T2": "C alone, or E and N", "T3": "E or N alone",
            "T4": "no support"}
    lab = [f"{tier}   {RULE[tier]}" for tier in ct.index]
    L = PS.widest(fig, lab, AXIS) / PS.mm(85) + 0.030
    ax = fig.add_axes([L, 0.193, 0.955 - L, 0.772])
    y = np.arange(len(ct))
    col = [P.RED if tier != "T4" else P.GRAYLT for tier in ct.index]
    ax.barh(y, tot.to_numpy(), height=0.68, color=col, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=AXIS)
    for tk, tier in zip(ax.get_yticklabels(), ct.index):
        tk.set_color(P.INK if tier != "T4" else P.GRAY)
    ax.invert_yaxis(); ax.tick_params(axis="y", length=0)
    for i, v in enumerate(tot):
        pct = 100 * v / len(t)
        ax.text(v + len(t) * 0.014, i, f"{int(v):,}   {pct:.1f}%", va="center", fontsize=AXIS,
                color=P.INK)
    ax.set_xlim(0, tot.max() * 1.62)   # room for the count and percentage at the bar end
    frame(ax, "peak-to-gene links", None)
    for k_, line in enumerate(["support axes", "C  CRISPRi hit", "E  GTEx breast eGene",
                               "N  nearest gene agrees"]):
        ax.text(0.985, 0.97 - k_ * 0.085, line, transform=ax.transAxes, fontsize=AXIS,
                ha="right", va="top", color=P.INK if k_ else P.GRAY,
                fontweight="bold" if k_ == 0 else "normal")
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F6a the map")
    PS.save(fig, f"{outdir('a')}/F6a_map_confidence")
    print(f"      {len(t):,} links, {t.peak.nunique():,} peaks, {t.linked_gene.nunique():,} genes; "
          f"T1 {int(tot['T1'])} ({100*tot['T1']/len(t):.2f}%), "
          f"T4 {int(tot['T4']):,} with no support")


# =================================================================================================
# c  THREE EXTERNAL INSTRUMENTS, FOUR ARROWS THE SAME WAY. 85 x 58 mm.
#
# Four of five paired comparisons favour proximity. **The fifth changed direction on 2 October
# the distal test went from 36.9 against 44.2 to 45.6 against 44.2. The headline is unchanged,
# the links do not OUTPERFORM proximity, but 'every arrow the same way' is no longer true and must
# not be written. Neither direction is significant: McNemar exact p = 0.68 on the paired recall. A dumbbell rather than five bar pairs,
# because the claim is about the DIRECTION of a paired difference and a dumbbell draws exactly
# that. The ENdb rows come from `p49b_endb_top1.py`, the fair one-guess rule; the file on disk
# from 22 September still carries the withdrawn union-rule positive and is not read here.
# =================================================================================================
def _grab(path, pat, what):
    m = re.search(pat, open(path).read())
    if not m:
        raise SystemExit(f"could not read {what} from {path}")
    return float(m.group(1)), float(m.group(2))


def panel_c():
    eq = _grab(f"{L3}/Layer3_eqtl_concordance.txt",
               r"all\s+n=\d+\s+linked=([\d.]+)%\s+nearest=([\d.]+)%", "GTEx")
    cr = open(f"{L3}/Layer3_crispr_benchmark.txt").read()
    blocks = cr.split("==")
    def crispr(tag):
        b = [x for x in blocks if tag in x]
        seg = cr[cr.index(b[0]):] if b else cr
        o = re.search(r"OUR peak-to-gene link\s+: predicted\+ \d+ \(precision ([\d.]+)%", seg)
        n = re.search(r"nearest-gene baseline\s+: predicted\+ \d+ \(precision ([\d.]+)%", seg)
        return float(o.group(1)), float(n.group(1))
    e1 = pd.read_csv(f"{L3}/Layer3_endb_top1_summary.csv")
    rows = [("GTEx breast eQTL", *eq),
            ("CRISPRi, all pairs", *crispr("ALL pairs")),
            ("CRISPRi, distal >10 kb", *crispr("DISTAL")),
            ("ENdb, all", float(e1.pct_top1[0]), float(e1.pct_nearest[0])),
            ("ENdb, breast only", float(e1.pct_top1[1]), float(e1.pct_nearest[1]))]

    # WILSON 95% INTERVALS, which is what the field draws and what this panel lacked. Point
    # estimates alone invite "the gaps are small"; the intervals show whether each gap is real.
    # n is the number of elements scored, which differs per instrument.
    def wilson(p_pct, n):
        if not n:
            return (np.nan, np.nan)
        z, ph = 1.959964, p_pct / 100.0
        d = 1 + z * z / n
        c = (ph + z * z / (2 * n)) / d
        h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
        return (100 * (c - h), 100 * (c + h))

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(58)))
    lab = [r[0] for r in rows]
    L = PS.widest(fig, lab, AXIS) / PS.mm(85) + 0.035
    ax = fig.add_axes([L, 0.193, 0.950 - L, 0.772])
    y = np.arange(len(rows))
    N = {"GTEx breast eQTL": 13158, "CRISPRi, all pairs": 1908, "CRISPRi, distal >10 kb": 1854,
         "ENdb, all": int(e1.n_elements[0]), "ENdb, breast only": int(e1.n_elements[1])}
    for i, (nm, a, b) in enumerate(rows):
        n = N.get(nm, 0)
        for v, colr in ((a, P.RED), (b, P.INK)):
            lo, hi = wilson(v, n)
            if lo == lo:
                ax.plot([lo, hi], [i, i], color=colr, lw=0.7, alpha=0.55, zorder=3,
                        solid_capstyle="butt")
        ax.plot([a, b], [i, i], color=P.BORDER, lw=1.6, zorder=2, solid_capstyle="round")
    ax.scatter([r[1] for r in rows], y, s=14, color=P.RED, zorder=4, linewidths=0)
    ax.scatter([r[2] for r in rows], y, s=14, color=P.INK, zorder=4, linewidths=0)
    ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=AXIS)
    for t in ax.get_yticklabels():
        t.set_color(P.INK)
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0)
    frame(ax, "% naming the benchmark gene", None)  # 27 Nov 2026: was "validated target gene"
    ax.set_xlim(0, 70)
    # top-right: the highest row tops out at 31% and the axis runs to 70, so nothing reaches here
    ax.text(0.98, 0.97, "peak-to-gene link", transform=ax.transAxes, fontsize=AXIS, color=P.RED,
            fontweight="bold", va="top", ha="right")
    ax.text(0.98, 0.86, "nearest gene", transform=ax.transAxes, fontsize=AXIS, color=P.INK,
            fontweight="bold", va="top", ha="right")
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F6c external instruments")
    PS.save(fig, f"{outdir('c')}/F6c_external_instruments")
    print("      " + "; ".join(f"{n} {a:.1f} vs {b:.1f}" for n, a, b in rows))


# =================================================================================================
# d  WHY THE CONTACT RESULT WAS RETRACTED. 85 x 58 mm.
#
# Simpson's paradox drawn rather than described. Pooled, measured contact favours the links; inside
# every quartile of local gene density it reverses. Gene density drives both variables, so the
# pooled difference is composition. This is section 8's "what it does not measure" made visual, and
# it is the panel that shows the control being done rather than asserted.
# =================================================================================================
def panel_d():
    """A PAIRED BAR CHART CANNOT SHOW A REVERSAL AND THAT IS WHY THE FIRST VERSION FAILED. The whole
    point of this panel is that the direction FLIPS: pooled, contact favours the links; inside
    every quartile of local gene density it favours nearest-gene. Drawn as ten bars from a zero
    baseline, the differences are 0.013 to 0.195 on an axis running to 1.7, so a reader is asked to
    compare tiny height differences across five separated groups and the flip is invisible.

    Plotting the DIFFERENCE against zero makes it the only thing on the panel: one point above the
    line, four below it. That is Simpson's paradox drawn rather than described, and the raw medians
    that the bars were spending all their ink on go in the legend where they belong.
    """
    r = pd.read_csv(f"{L3}/A7b_gene_density_stratified.csv")
    r["diff"] = r.oe_reassigned - r.oe_nearest
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(58)))
    ax = fig.add_axes([0.210, 0.253, 0.755, 0.688])
    x = np.arange(len(r))
    ax.axhline(0, color=P.INK, lw=0.6, zorder=2)
    ax.axvline(0.5, color=P.BORDER, lw=0.6, zorder=1)
    for i, v in enumerate(r["diff"]):
        ax.plot([x[i], x[i]], [0, v], color=P.RED if v > 0 else P.INK, lw=0.7, zorder=3)
    ax.scatter(x, r["diff"], s=26, zorder=4, linewidths=0,
               c=[P.RED if v > 0 else P.INK for v in r["diff"]])
    for i, v in enumerate(r["diff"]):
        off = 0.016 if v > 0 else -0.016
        ax.text(x[i], v + off, f"{v:+.3f}", ha="center", fontsize=AXIS, color=P.INK,
                va="bottom" if v > 0 else "top")
    ax.set_xticks(x)
    ax.set_xticklabels(["pooled"] + [f"Q{i}\n{int(d)} genes" for i, d in
                                     zip(range(1, 5), r.median_density[1:])], fontsize=AXIS)
    for t_ in ax.get_xticklabels():
        t_.set_color(P.INK)
    lo, hi = float(r["diff"].min()), float(r["diff"].max())
    ax.set_ylim(lo - 0.10 * (hi - lo) - 0.055, hi + 0.10 * (hi - lo) + 0.055)
    ax.set_xlim(-0.6, len(r) - 0.4)
    frame(ax, "local gene density, TSS within 500 kb",
          "median contact, reassigned minus\nnearest-gene-concordant links")
    # TOP LEFT IS WHERE THE POOLED POINT'S OWN VALUE LABEL SITS, so "links ahead" landed on top of
    # "+0.051". Everything above the zero line to the right of the pooled stem is empty, because
    # only the pooled difference is positive, so the label goes there instead.
    ax.text(0.97, 0.94, "reassigned links ahead", transform=ax.transAxes, fontsize=AXIS, color=P.RED,
            va="top", ha="right", fontweight="bold")
    ax.text(0.03, 0.06, "concordant links ahead", transform=ax.transAxes, fontsize=AXIS, color=P.INK,
            va="bottom", fontweight="bold")
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F6d the retraction")
    PS.save(fig, f"{outdir('d')}/F6d_gene_density_reversal")
    q = r[r.stratum != "POOLED"]
    print(f"      pooled {r['diff'].iloc[0]:+.3f}; quartiles " +
          ", ".join(f"{v:+.3f}" for v in q['diff']) +
          f"; nearest wins {int((q['diff'] < 0).sum())} of 4")


# =================================================================================================
# e  P27, THE WITHIN-PAIR CONTRAST. 85 x 58 mm.
#
# THE DIFFERENCE IS THE RESULT AND THE ABSOLUTE VALUE IS NOT. Every set is negative because the
# basal arm carries more contact overall, an arm-level offset from depth and normalisation, 4
# tumours against 8. The within-pair contrast does not remove it, because it applies equally to
# every pair; it cancels in the comparison BETWEEN sets. So the panel draws the four sets and then
# draws the luminal-against-basal difference explicitly, and a sentence quoting -0.608 would be
# wrong.
# =================================================================================================
def panel_b():
    t = pd.read_csv(f"{L3}/abc_yost/p27_lineage_contact.csv")
    a = t[t.part == "A_dar_lineage_ratio"].set_index("group_or_arm")
    order = ["Luminal", "Luminal_TamR", "HER2", "Basal"]
    col = {"Luminal": LUM, "Luminal_TamR": TAMR, "HER2": HER2, "Basal": BAS}
    s = pd.read_csv(f"{L3}/abc_yost/p36_strata.csv")
    diff = float(s.median_difference.iloc[0]); z = float(s.mwu_z.iloc[0])

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(58)))
    ax = fig.add_axes([0.305, 0.197, 0.590, 0.745])
    y = np.arange(len(order))
    for i, g in enumerate(order):
        r = a.loc[g]
        ax.plot([r.ci_lo_or_bg, r.ci_hi_or_z], [i, i], color=col[g], lw=1.2, zorder=3,
                solid_capstyle="round")
        ax.scatter([r["median"]], [i], s=18, color=col[g], zorder=4, linewidths=0)
        ax.text(r.ci_hi_or_z + 0.012, i, f"n {int(r.n):,}", va="center", fontsize=AXIS,
                color=P.GRAY)
    ax.set_yticks(y)
    ax.set_yticklabels([g.replace("_", " ") for g in order], fontsize=AXIS)
    for t_, g in zip(ax.get_yticklabels(), order):
        t_.set_color(col[g])
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0)
    frame(ax, "log2 luminal contact / basal contact", "peaks opened by")
    # the difference, drawn, because it and not the position is the result
    lo, hi = float(a.loc["Basal", "median"]), float(a.loc["Luminal", "median"])
    ax.annotate("", xy=(hi, -0.62), xytext=(lo, -0.62),
                arrowprops=dict(arrowstyle="<->", color=P.INK, lw=0.6, shrinkA=0, shrinkB=0))
    ax.text((lo + hi) / 2, -0.95, f"+{diff:.3f}, z +{z:.1f}", ha="center", fontsize=AXIS,
            color=P.INK, fontweight="bold")
    ax.set_ylim(len(order) - 0.4, -1.35)
    # 27 Nov 2026, F6B_GENOME_REF=1: the genome-wide median of log2(luminal / basal) over the
    # 13,448,270 within-window cis bin pairs, the zero point these four values are read against
    # (Figure S9b builder, same cache, same median). Unset, the panel is drawn as before.
    if os.environ.get("F6B_GENOME_REF"):
        Z = dict(np.load(f"{os.path.dirname(HERE)}/FigureS11/_cache/matrix_reductions.npz",
                         allow_pickle=True))
        allv = np.concatenate([Z[f"ratio_{d}"] for d in range(1, int(Z["_nd"][0]))])
        assert allv.size == 13_448_270, allv.size
        gref = float(np.median(allv))
        assert abs(gref - (-0.681)) < 0.0005, gref
        ax.axvline(gref, color=P.GRAY, lw=0.7, ls=(0, (2.5, 1.8)), zorder=1)
        ax.text(gref + 0.006, len(order) - 0.55,
                "genome-wide\nmedian, " + f"{gref:.3f}".replace("-", "\u2212"),
                fontsize=AXIS, color=P.GRAY, ha="left", va="bottom", linespacing=1.1)
        print(f"      genome-wide reference line at {gref:.4f} over {allv.size:,} pairs")
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F6b lineage contact")
    PS.save(fig, f"{outdir('b')}/F6b_lineage_contact")
    print(f"      luminal against basal +{diff:.4f}, MWU z +{z:.1f}; four sets order by lineage")


# =================================================================================================
# f  COMPARTMENT FOLLOWS LINEAGE TOO, AND IS NOT THE EXPLANATION. 170 x 66 mm.
#
# Two independent scales agreeing: megabase compartment and 10 kb contact, measured separately.
# Left, the asymmetry: a region a luminal tumour opens is A-in-luminal and B-in-basal far more
# often than the reverse, and a basal-opened region runs the other way. Right, the control: no pair
# in the restricted stratum can have changed compartment between arms, and the effect survives.
# =================================================================================================
def panel_f():
    """TWO COLOURS WERE DOING TWO JOBS AT ONCE AND THAT IS WHY IT READ BADLY. The first version drew
    "A in luminal, B in basal" in blue and the reverse in red, on rows whose labels are coloured by
    SUBTYPE, where blue already means Luminal and red already means Basal. A blue bar on the
    Luminal row therefore meant two different things at the same time.

    The fix is to stop using colour for direction at all. The two quantities are opposites, so a
    diverging bar from a central axis carries the direction by POSITION and leaves colour free to
    keep meaning what it means everywhere else in this figure. The z labels also started on top of
    their own markers; they now sit clear of them.
    """
    k = fonts("f")
    asym = pd.read_csv(f"{L3}/abc_yost/p36_compartment_asymmetry.csv")
    st = pd.read_csv(f"{L3}/abc_yost/p36_strata.csv")
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(66)))
    SUB = {"Luminal": LUM, "Luminal_TamR": TAMR, "HER2": HER2, "Basal": BAS}

    order = ["Luminal", "Luminal_TamR", "HER2", "Basal"]
    asym = asym.set_index("opened_by").reindex(order).reset_index()
    lab = [g.replace("_", " ") for g in order]
    L = PS.widest(fig, lab, AXIS) / PS.mm(170) + 0.014
    ax = fig.add_axes([L, 0.230, 0.425 - L, 0.660])   # 0.395 until 27 Nov 2026: the two headers met
    y = np.arange(len(asym))
    # diverging: right is A-in-luminal, left is A-in-basal. Position carries the direction.
    ax.barh(y, asym.A_lum_B_bas, height=0.62, color=P.INK, zorder=3)
    ax.barh(y, -asym.B_lum_A_bas, height=0.62, color=P.GRAYLT, zorder=3)
    ax.axvline(0, color=P.INK, lw=0.6, zorder=4)
    ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=AXIS)
    for t_, g in zip(ax.get_yticklabels(), order):
        t_.set_color(SUB[g])
    ax.invert_yaxis(); ax.tick_params(axis="y", length=0)
    m = float(max(asym.A_lum_B_bas.max(), asym.B_lum_A_bas.max()))
    ax.set_xlim(-m * 1.30, m * 1.30)
    # AT 2x TYPE FOUR TICKS PRINT AS "105 0 5" AND THE TWO DIRECTION HEADERS MEET IN THE MIDDLE.
    # Three ticks and one-word headers, since the axis label already says the quantity and the
    # side each word sits on is the direction it names.
    ax.set_xticks([-10, 0, 5])
    ax.set_xticklabels(["10", "0", "5"], fontsize=AXIS)
    frame(ax, "% of that set's peaks", None)
    # 27 Nov 2026: each header sits on its own side of the zero line, so at placed size they can no
    # longer run into each other ("basalluminal" in an earlier layout)
    ax.text(0.47, 1.04, "basal", transform=ax.transAxes, fontsize=AXIS, ha="right",
            va="bottom", color=P.GRAY, fontweight="bold")
    ax.text(0.53, 1.04, "luminal", transform=ax.transAxes, fontsize=AXIS, ha="left",
            va="bottom", color=P.INK, fontweight="bold")

    # open-items row for the compartment asymmetry result; it means nothing to a reader and must
    # never reach printed artwork. The mapping below is the only place it is translated, so the CSV
    # keeps its provenance and the figure carries reader-facing wording.
    # open-items row for the compartment asymmetry result; it means nothing to a reader and must
    # never reach printed artwork. This mapping is the only place it is translated, so the CSV keeps
    # its provenance while the figure carries reader-facing wording.
    #
    # THE NAMES ARE ALSO SHORTENED, WHICH IS THE REAL FIX FOR THIS BLOCK. Row labels sized the
    # left gutter through PS.widest, and "compartment IDENTICAL in both arms" reserved 45 of the
    # 50 mm this block had, leaving a 3 mm axis on which the 0.00 and 0.25 ticks printed on top of
    # each other. Row labels name the stratum; what each restriction actually removes belongs in
    # the legend, which is the house rule anyway.
    nice = {"all pairs (this is P27 as published)": "all pairs",
            "compartment IDENTICAL in both arms": "compartment matched",
            "both anchors in A, in both arms": "both anchors in A"}
    st["nice"] = st.stratum.map(lambda v: nice.get(v, v))
    L2 = PS.widest(fig, list(st.nice), AXIS) / PS.mm(170) + 0.014
    ax2 = fig.add_axes([0.455 + L2, 0.245, 0.880 - 0.455 - L2, 0.620])
    y2 = np.arange(len(st))
    ax2.scatter(st.median_difference, y2, s=22, color=P.RED, zorder=4, linewidths=0)
    ax2.set_yticks(y2); ax2.set_yticklabels(st.nice, fontsize=AXIS)
    for t_ in ax2.get_yticklabels():
        t_.set_color(P.INK)
    ax2.invert_yaxis(); ax2.tick_params(axis="y", length=0)
    # the z column below is placed at (i + 0.5) / n of the axes height, so the rows must sit there:
    # matplotlib's automatic margins put them elsewhere and the z values drifted between rows
    ax2.set_ylim(len(st) - 0.5, -0.5)
    ax2.set_xlim(0, float(st.median_difference.max()) * 1.35)
    ax2.set_xticks([0, 0.3])
    ax2.set_xticklabels(["0", "0.3"], fontsize=AXIS)
    frame(ax2, "luminal minus basal", None)
    # z SITS IN ITS OWN COLUMN TO THE RIGHT OF THE AXES, NEVER ON A MARKER. The two group sizes
    # used to sit under it and there is no room for them at 2x type; n is a sample size, which is
    # legend material, and z is the statistic the panel exists to show surviving.
    for i, r in st.iterrows():
        fig.text(0.892, ax2.get_position().y0 + (ax2.get_position().height *
                 (1 - (i + 0.5) / len(st))), f"z +{r.mwu_z:.1f}", fontsize=AXIS, color=P.GRAY,
                 va="center", ha="left")
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F6f compartment control")
    print(f"      drawn at 170 mm for placement at {PLACED_MM['f']:.0f} mm, so type is {k:.2f}x "
          f"and prints at {AXIS/k:.1f} and {LAB/k:.1f} pt")
    PS.save(fig, f"{outdir('f')}/F6f_compartment_control")
    print(f"      luminal-opened {asym.A_lum_B_bas[0]:.1f}% against {asym.B_lum_A_bas[0]:.1f}%; "
          f"survives at z +{st.mwu_z.iloc[1]:.1f}")


# g  THE ER DIAGONAL IN MEASURED CONTACT, ON A DIFFERENT ASSAY
#
# section 9's figure is Figure 6; it was drawn on Figure 7 only because Figure 6 had been built
# before it existed. It sits after e and f deliberately: e is the within-pair lineage contrast,
# f is the compartment control for e, and this is the same lineage signal measured at the risk
# elements themselves, so the three read as one argument.
#
# THE COST OF THE MOVE, which the legend has to pay: Figure 7a's claim is that the ER diagonal
# appears in TWO assays that share no machinery, and its second assay now lives in another figure.
# Figure 7a's legend must name this panel explicitly or that corroboration is lost to a reader
# holding one figure at a time.
#
# Yost et al. 2025 TCGA-HiChIP, 13 primary breast tumours, 8 luminal and 4 basal, HER2 excluded at
# n = 1. For every element one number, the log2 ratio of mean contact in the luminal tumours to the
# basal ones, so any depth or library asymmetry between the two arms applies to both variant
# classes identically and cancels. Drawn as three cumulative distributions because the statistic
# is a median shift and an ECDF shows the whole distribution rather than three dots.
# =================================================================================================
def panel_h():
    print("  h  the ER diagonal in measured 3D contact")
    el = list(csv.DictReader(open(need(f"{L5O}/s9_yost_contact_elements.csv"))))
    v = {c: np.sort(np.array([float(r["log2_lum_over_basal"]) for r in el if r["class"] == c]))
         for c in ("ERpos", "ERneg")}
    hist = list(csv.DictReader(open(need(f"{L5O}/s9_yost_contact_control_hist.csv"))))
    edges = np.array([float(r["bin_lo"]) for r in hist] + [float(hist[-1]["bin_hi"])])
    cnt = np.array([int(r["count"]) for r in hist], dtype=float)
    cum = np.concatenate([[0.0], np.cumsum(cnt) / cnt.sum()])
    summ = {r["class"]: r for r in csv.DictReader(open(need(f"{L5O}/s9_yost_contact.csv")))}
    assert int(summ["ERpos"]["n_elements"]) == len(v["ERpos"]) == 183
    assert int(summ["ERneg"]["n_elements"]) == len(v["ERneg"]) == 79
    med = {c: float(np.median(v[c])) for c in v}
    ctlmed = float(summ["control_noCCV"]["median_log2_lum_over_basal"])
    print(f"      ER+ {len(v['ERpos'])} elements median {med['ERpos']:+.4f}, "
          f"ER- {len(v['ERneg'])} median {med['ERneg']:+.4f}, "
          f"control {int(summ['control_noCCV']['n_elements']):,} median {ctlmed:+.4f}")
    print(f"      difference in medians {med['ERpos'] - med['ERneg']:+.4f} "
          f"(s9_yost_contact_test.py prints U = 9026, one-sided p = 0.000705)")

    W, Hh = 85.0, 62.0
    fig = plt.figure(figsize=(PS.mm(W), PS.mm(Hh)), dpi=200)
    ax = fig.add_axes([13.5 / W, 11.0 / Hh, 68.5 / W, 47.5 / Hh])
    ax.plot(edges, cum, color=P.GRAY, lw=0.7, zorder=2)
    for c, col in (("ERpos", LUM), ("ERneg", BAS)):
        y = np.arange(1, len(v[c]) + 1) / len(v[c])
        ax.step(v[c], y, where="post", color=col, lw=0.9, zorder=3)
        ax.plot([med[c], med[c]], [0.40, 0.60], color=col, lw=0.9, zorder=4)
    ax.plot([ctlmed, ctlmed], [0.44, 0.56], color=P.GRAY, lw=0.7, zorder=4)
    ax.axhline(0.5, color=P.GRAYLT, lw=0.35, ls=(0, (1, 1.8)), zorder=1)
    ax.set_xlim(-2.4, 2.4); ax.set_ylim(0, 1.0)
    ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0", "", "0.5", "", "1"])
    frame(ax, "log$_2$ contact, luminal tumours / basal", "cumulative fraction of elements")
    stack(ax, [("ER-positive risk elements", LUM), ("ER-negative", BAS),
               ("no credible causal variant", P.GRAY)], x=0.035, top=0.97)
    ok = PS.save(fig, f"{outdir('h')}/F6h_er_diagonal_contact")
    PS.audit(fig, {"axis": AXIS, "label": LAB}, "F6h ER diagonal in contact")
    return ok


# =================================================================================================
# h  THE CCND1 EXEMPLAR. 170 x 62 mm.
#
# One locus where the reader can see a single decision the map got right, and why. The element
# carries four ER-positive credible causal variants. Its top-contacted gene is CCND1 at 125 kb
# while the NEAREST gene ranks third, and the contact is 2.79 times the measured decay expectation
# at that separation, in the range where contact carries information. The luminal lean of +0.39 is
# the same direction as panel e, measured at one locus rather than across thousands.
# =================================================================================================
def panel_g():
    """THE NEAREST GENE WAS NAMED IN A CAPTION AND NOT MARKED, so the panel's one claim was the one
    thing a reader could not see. The left block now marks it, which makes "CCND1 ranks first and
    the nearest gene ranks third" readable off the bars instead of off a sentence.

    The right block also had a label sitting on a neighbouring point. Labels are now placed on the
    side with room, chosen per point and MEASURED against the axes box, so a label near the left
    edge cannot be pushed off the panel into the y-axis title.
    """
    k = fonts("g")
    j = json.load(open(f"{L3}/abc_yost/p28_locus_card_contact.json"))
    card = j[0] if isinstance(j, list) else j
    g = pd.DataFrame(card["reaches"]).sort_values("luminal", ascending=False).reset_index(drop=True)
    nearest = g.loc[g.distance.idxmin(), "gene"]
    nrank = int(g.index[g.gene == nearest][0]) + 1

    # THE BAR LIST IS TRUNCATED, THE SCATTER IS NOT. Ten rows of gene names at 2x type do not fit
    # in 64 mm; the bars overlapped their own labels and the corner note sat on them. The claim is
    # the ranking at the top, CCND1 first and the nearest gene third, so the bars show the top
    # NBAR and the note keeps the true denominator. Every one of the ten genes is still drawn in
    # the scatter, so nothing is hidden, only the redundant tail of the ranking.
    NBAR = 5
    gb = g.head(NBAR)
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(64)))
    L = PS.widest(fig, list(gb.gene), AXIS) / PS.mm(170) + 0.014
    ax = fig.add_axes([L, 0.230, 0.430 - L, 0.660])
    y = np.arange(len(gb))
    colb = [P.RED if x == "CCND1" else (P.NAVY if x == nearest else P.GRAYLT) for x in gb.gene]
    col = [P.RED if x == "CCND1" else (P.NAVY if x == nearest else P.GRAYLT) for x in g.gene]
    ax.barh(y, gb.luminal, height=0.62, color=colb, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(gb.gene, fontsize=AXIS)
    for t_, gene in zip(ax.get_yticklabels(), gb.gene):
        t_.set_color(P.RED if gene == "CCND1" else (P.NAVY if gene == nearest else P.GRAY))
    ax.invert_yaxis(); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, float(g.luminal.max()) * 1.10)
    frame(ax, "contact in the luminal arm", None)
    # NO NOTE ON THE PANEL. At 2x type five full-width bars leave no corner free, and the bars
    # already show the ranking: CCND1 red at rank 1 and the nearest gene navy at rank 3. That the
    # denominator is 10 is a sentence, so it goes in the legend where sentences go.

    ax2 = fig.add_axes([0.605, 0.230, 0.360, 0.660])
    ax2.scatter(g.distance / 1000, g.luminal, s=18 * k, zorder=4, linewidths=0, c=col)
    frame(ax2, "distance to TSS (kb)", "contact")
    ax2.set_xlim(0, float(g.distance.max() / 1000) * 1.12)
    # 1.75 headroom (1.30 until 27 Nov 2026) so the note in the top corner clears the CCND1 label
    ax2.set_ylim(0, float(g.luminal.max()) * 1.75)

    # CHOOSING THE SIDE WITH ROOM FROM THE NEIGHBOURING POINTS ALONE IS NOT ENOUGH. LOC102724265
    # sits 89 kb along a 520 kb axis with a neighbour to its right, so "the side with room" sent a
    # thirteen-character label left, off the axes and through the y-axis title. The panel bounds are
    # the other constraint and they were never consulted. Each candidate placement is now MEASURED
    # against the axes box with the renderer: right if it fits, else left if it fits, else centred
    # above the point, which is always inside because the y limit carries 30% headroom.
    xs = (g.distance / 1000).to_numpy(); ys = g.luminal.to_numpy()
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    box = ax2.get_window_extent(renderer=rend)
    PAD = 6 * fig.dpi / 72.0

    def label_width(s_):
        t_ = fig.text(0, 0, s_, fontsize=AXIS)
        w_ = t_.get_window_extent(renderer=rend).width
        t_.remove()
        return w_

    for i, r in g.iterrows():
        if r.gene not in ("CCND1", nearest):
            continue
        px = ax2.transData.transform((xs[i], ys[i]))[0]
        w = label_width(r.gene)
        crowded_right = any((xs > xs[i]) & (xs - xs[i] < 90) & (abs(ys - ys[i]) < 0.35))
        fits_right = (px + PAD + w) <= box.x1 and not crowded_right
        fits_left = (px - PAD - w) >= box.x0
        if fits_right:
            dx, dy, ha = 6, 4, "left"
        elif fits_left:
            dx, dy, ha = -6, 4, "right"
        else:
            # centred above, but clamped: a label wider than twice the point's distance from the
            # left edge still overhangs when centred, which is what happened to LOC102724265 once
            # the type doubled. Anchor it left at the axes edge in that case.
            dy, ha = 7, "center"
            dx = 0
            if px - w / 2 < box.x0:
                ha = "left"
                dx = (box.x0 + 0.03 * (box.x1 - box.x0) - px) / (fig.dpi / 72.0)
        ax2.annotate(r.gene, (xs[i], ys[i]), textcoords="offset points", xytext=(dx, dy),
                     fontsize=AXIS, ha=ha,
                     color=P.RED if r.gene == "CCND1" else P.NAVY)
    cc = g[g.gene == "CCND1"].iloc[0]
    ax2.text(0.97, 0.97, f"{cc.residual:.2f}x expected\nat {int(cc.distance/1000)} kb",
             transform=ax2.transAxes, fontsize=AXIS, ha="right", va="top", color=P.INK,
             linespacing=1.15)
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F6g CCND1 exemplar")
    print(f"      drawn at 170 mm for placement at {PLACED_MM['g']:.0f} mm, so type is {k:.2f}x "
          f"and prints at {AXIS/k:.1f} and {LAB/k:.1f} pt")
    PS.save(fig, f"{outdir('g')}/F6g_ccnd1_exemplar")
    print(f"      {card['region']}: {card['genes_in_window']} genes; CCND1 rank 1, "
          f"nearest gene {nearest} rank {nrank}")




if __name__ == "__main__":
    # b and i have their own builders (build_F6e_link_range.py, build_F6i_ccnd1_tracks.py)
    #
    # fonts(L) BEFORE EVERY PANEL, NOT ONLY INSIDE THE SCALED ONES. `fonts()` writes the module
    # globals AXIS and LAB and nothing used to put them back, so a panel that does not call it
    # inherited whatever the previous panel in the same process had set. That was harmless only
    # because of the old letter order: the two 2x panels happened to run last. The moment the
    # contact panel landed after the compartment panel on 2 October 2026 it was drawn at 2x and
    # PS.save reported it CLIPPED AT ALL FOUR EDGES. A letter absent from PLACED_MM/DRAWN_MM gives
    # k = 1.0, so this call is also the reset, and panel output no longer depends on build order.
    for L in (sys.argv[1:] or ["a", "c", "d", "e", "f", "g", "h"]):
        # 27 Nov 2026: the font scale follows the PANEL drawn, not the dispatch letter. Letter g
        # dispatches panel_h (the ER contact ECDF, drawn at 85 mm), and fonts('g') gave it the 2x
        # type meant for panel_g (the CCND1 exemplar, drawn at 170 for placement at 85), so the
        # ECDF printed at 14 pt and clipped. panel_g and panel_f still set their own 2x scale.
        fonts({"e": "b", "g": "h", "h": "g"}.get(L, L))
        {"a": panel_a, "c": panel_c, "d": panel_d, "e": panel_b, "f": panel_f,
         "g": panel_h, "h": panel_g}[L]()
