#!/usr/bin/env python3
"""Builds panels of Figure S11 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import collections
import csv
import gzip
import math
import os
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
L3 = f"{ROOT}/analysis/layer3_peak2gene"
YOST = f"{L3}/outputs/abc_yost"
WANG = f"{L3}/outputs/abc_wang"
NPZ = f"{L3}/data/yost_contact/yost_contact_10kb_bylineage.npz"
COMP = f"{L3}/data/yost_contact/yost_compartments_100kb.npz"
SCRIPTS = f"{L3}/scripts"
PAN = f"{HERE}/panels"
CACHE = f"{HERE}/_cache"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

LUM, BAS = P.SUBTYPE["Luminal"], P.SUBTYPE["Basal"]
HER2, TAMR = P.SUBTYPE["HER2"], P.SUBTYPE["Luminal_TamR"]
ARMCOL = {"Luminal": LUM, "Luminal_TamR": TAMR, "HER2": HER2, "Basal": BAS}
ORDER = ["Luminal", "Luminal_TamR", "HER2", "Basal"]
PSEUDO = 0.05          # P27's floor; every log2 ratio here uses it so the statistics are the same
LINE_MM = 2.9          # the house key pitch, fixed in millimetres so two panels cannot drift apart


def outdir(letter):
    d = os.environ.get("S9_OUT") or f"{PAN}/{letter}"   # 27 Nov 2026: final production override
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


def stack(ax, entries, x=0.04, top=0.96, pitch_mm=LINE_MM, va="top", ha="left"):
    """A tight stacked key inside an axes, (text, colour) top down, pitch fixed in millimetres."""
    h_mm = ax.get_position().height * ax.figure.get_size_inches()[1] * PS.MM
    step = pitch_mm / h_mm
    for k, (txt, colr) in enumerate(entries):
        ax.text(x, top - k * step, txt, transform=ax.transAxes, fontsize=AXIS, color=colr,
                ha=ha, va=va)


def swatchkey(fig, entries, x0, y, gap_mm=3.0, sw_mm=1.9):
    """A key line of small filled squares with INK labels, for series whose colour is too pale to
    carry its own word. Two of panel c's four classes are light greys; set as coloured text at
    7 pt they were illegible, and recolouring the word would break the link to the segment. This
    is Figure 6f's solution, which used `ax.legend` handles and INK text for the same reason.
    """
    w_in, h_in = fig.get_size_inches()
    sw, pad = sw_mm / PS.MM / w_in, 0.9 / PS.MM / w_in
    x = x0
    for txt, colr in entries:
        fig.patches.append(plt.Rectangle((x, y - 0.20 * sw_mm / PS.MM / h_in),
                                         sw, sw_mm / PS.MM / h_in, facecolor=colr,
                                         edgecolor=P.INK, linewidth=0.18,
                                         transform=fig.transFigure, figure=fig, zorder=4))
        fig.text(x + sw + pad, y, txt, fontsize=AXIS, color=P.INK, va="baseline", ha="left")
        x += sw + pad + PS.text_in(fig, txt, AXIS)[0] / w_in + gap_mm / PS.MM / w_in


def rowkey(fig, entries, x0, y, gap_mm=2.2, right=False):
    """One key line across a figure. Widths come off the renderer, never from a guessed offset."""
    w_in = fig.get_size_inches()[0]
    wid = [PS.text_in(fig, t, AXIS)[0] / w_in for t, _ in entries]
    gap = gap_mm / PS.MM / w_in
    x = x0 - (sum(wid) + gap * (len(wid) - 1)) if right else x0
    for (txt, colr), w in zip(entries, wid):
        fig.text(x, y, txt, fontsize=AXIS, color=colr, va="baseline", ha="left")
        x += w + gap


# =================================================================================================
# THE CONTACT MATRIX, READ ONCE AND CACHED.
#
# `yost_contact_10kb_bylineage.npz` is 171 MB and every derived quantity below is a few kilobytes,
# so the reductions are cached rather than the matrix. THE COVERAGE DENOMINATOR IS TAKEN FROM
# `hpc/FERR/scripts/yost_dense_merge.py` LINES 96 TO 101 AND NOT REINVENTED: it is `kr.size` over
# every stored (bin, offset) cell with no trimming of the band's overhang, counting `kr > 0`. That
# definition, and only that definition, reproduces the recorded 83.5 / 80.4 / 61.8; trimming the
# overhang gives 83.7 / 80.6 / 62.0 and dropping the diagonal gives 83.3 / 80.2 / 61.4. The build
# asserts the three recorded values to 0.1 rather than trusting the arithmetic.
# =================================================================================================
def matrix_reductions():
    f = f"{CACHE}/matrix_reductions.npz"
    if os.path.exists(f):
        return dict(np.load(f, allow_pickle=True))
    os.makedirs(CACHE, exist_ok=True)
    z = np.load(NPZ, allow_pickle=False)
    chroms = [str(c) for c in z["_chroms"]]
    ARMS = ("luminal", "basal", "HER2")
    ND = int(z[f"kr_luminal_{chroms[0]}"].shape[1])          # 51 offsets, 0 to 500 kb at 10 kb

    cov_hit = {a: np.zeros(ND) for a in ARMS}                # per offset, cells with kr > 0
    cov_tot = np.zeros(ND)
    whole_hit = {a: 0.0 for a in ARMS}                       # the merge script's own denominator
    whole_tot = 0.0
    ratio = [[] for _ in range(ND)]                          # log2(luminal / basal) per offset

    for c in chroms:
        arrs = {a: np.nan_to_num(z[f"kr_{a}_{c}"]) for a in ARMS}
        n = arrs["luminal"].shape[0]
        whole_tot += arrs["luminal"].size
        for a in ARMS:
            whole_hit[a] += float((arrs[a] > 0).sum())
        for d in range(ND):
            cov_tot[d] += n
            for a in ARMS:
                cov_hit[a][d] += float((arrs[a][:, d] > 0).sum())
            if d == 0:
                continue
            vl, vb = arrs["luminal"][:n - d, d], arrs["basal"][:n - d, d]
            m = (vl > 0) | (vb > 0)
            ratio[d].append(np.log2((vl[m] + PSEUDO) / (vb[m] + PSEUDO)).astype(np.float32))

    out = {f"cov_{a}": 100 * cov_hit[a] / cov_tot for a in ARMS}
    out |= {f"whole_{a}": np.array([100 * whole_hit[a] / whole_tot]) for a in ARMS}
    for d in range(1, ND):
        out[f"ratio_{d}"] = np.sort(np.concatenate(ratio[d]))
    out["_nd"] = np.array([ND])
    np.savez_compressed(f, **out)
    return dict(np.load(f, allow_pickle=True))


def p27_pairs():
    """P27's 8,811 pairs, from the producing script's own builder, never from a retyped table."""
    sys.path.insert(0, SCRIPTS)
    from p27_lineage_contact import build_pairs
    p = build_pairs()
    n = collections.Counter(x["group"] for x in p)
    want = {"Luminal": 915, "Luminal_TamR": 2054, "HER2": 1955, "Basal": 3887}
    if dict(n) != want:
        raise SystemExit(f"P27 pair counts drifted: {dict(n)} against the published {want}")
    return p


def weighted_median(pools, counts):
    """Median of the genome background drawn to a set's own distance distribution, exactly.

    Every genome value at offset d is given weight n_set(d) / len(pool_d), so the result is the
    median the set WOULD have if its pairs were ordinary bin pairs at the same separations. Exact
    and deterministic: an earlier version sampled 200x and moved in the fourth decimal between
    seeds, which is not a zero point anything should be measured from.
    """
    vals, wts = [], []
    for d, k in counts.items():
        pool = pools[d]
        vals.append(pool)
        wts.append(np.full(pool.size, k / pool.size, dtype=np.float64))
    v = np.concatenate(vals)
    w = np.concatenate(wts)
    o = np.argsort(v, kind="stable")
    cw = np.cumsum(w[o])
    return float(v[o][np.searchsorted(cw, cw[-1] / 2.0)])


# =================================================================================================
# a  THE INSTRUMENT. 85 x 56 mm.
#
# HER2 being excluded from every statistic is currently an assertion with one number behind it.
# This is the measurement: the HER2 arm starts lower and falls faster, and by 500 kb fewer than
# half its bin pairs carry any contact at all against nearly three quarters of the luminal arm's.
#
# THE COMPETITOR HAS NO PANEL LIKE THIS. van den Brand 2025 draws no contact-probability curve and
# no per-sample depth, coverage or resolution panel anywhere; their Methods give an average read
# count in prose and their Limitations concede depth without quantifying it. So a coverage curve is
# uncontested ground against the direct competitor, which is worth a sentence in the section.
# =================================================================================================
def panel_a():
    R = matrix_reductions()
    nd = int(R["_nd"][0])
    x = np.arange(1, nd) * 10                     # separation in kb, the diagonal excluded
    series = [("luminal", LUM, "-", 8), ("basal", BAS, "-", 4), ("HER2", HER2, "--", 1)]
    whole = {a: float(R[f"whole_{a}"][0]) for a, _, _, _ in series}
    for a, want in (("luminal", 83.5), ("basal", 80.4), ("HER2", 61.8)):
        if abs(whole[a] - want) > 0.1:
            raise SystemExit(f"{a} whole-window coverage {whole[a]:.2f}% against the recorded {want}%")

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(56)))
    ax = fig.add_axes([0.155, 0.215, 0.815, 0.735])
    for a, colr, ls, _ in series:
        ax.plot(x, R[f"cov_{a}"][1:], ls, color=colr, lw=1.0, zorder=3, solid_capstyle="round")
    ax.set_xlim(0, 505)
    ax.set_ylim(38, 100)
    ax.set_xticks([0, 100, 200, 300, 400, 500])
    frame(ax, "separation (kb)", "bin pairs with measured contact (%)")
    # LOWER LEFT, WHICH IS THE ONE EMPTY CORNER: the three curves run from 93% down to 46% and all
    # of them are above 79% over the left half, so nothing here can touch a line.
    stack(ax, [(f"{a}, {n} tumour{'s' if n > 1 else ''}   {whole[a]:.1f}%", colr)
               for a, colr, _, n in series], x=0.035, top=0.235)
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "S9a the instrument")
    PS.save(fig, f"{outdir('a')}/S9a_hichip_coverage")
    print(f"      whole window: luminal {whole['luminal']:.1f}%  basal {whole['basal']:.1f}%  "
          f"HER2 {whole['HER2']:.1f}%; at 500 kb "
          + "  ".join(f"{a} {R[f'cov_{a}'][50]:.1f}%" for a, _, _, _ in series))


# =================================================================================================
# b  THE ARM-LEVEL OFFSET, MEASURED, AND THE ORDERING INSIDE EVERY DISTANCE STRATUM. 85 x 56 mm.
#
# THIS IS THE PANEL THAT MAKES FIGURE 6e READABLE. Figure 6e's four values are all negative and the
# record forbids reading them as positions. What it does not draw is the position they are negative
# RELATIVE TO. Over 13,448,270 within-window cis bin pairs the genome-wide median log2(luminal /
# basal) is -0.681, and distance-matched to each peak set it is -0.677 for all four sets alike. So
# -0.608 is +0.069 ABOVE the genome and -0.918 is -0.241 below it, and the +0.310 difference
# decomposes as 22% from the luminal arm and 78% from the basal.
#
# AND IT ADDS A STRATIFICATION FIGURE 6e POOLS AWAY. The four sets keep their order in all four
# distance bins, twelve comparisons with no exception, which is a stronger statement than one
# pooled ordering and is the discipline the rest of this layer was held to.
#
# THE WINDOW IS 10 TO 250 kb AND THE AXIS SAYS SO. No P27 pair exceeds 249,897 bp because
# `getPeak2GeneLinks` runs at `maxDist = 250000`; the 500 kb elsewhere is the matrix window.
# =================================================================================================
BINS = [(10_000, 50_000, "10-50"), (50_000, 100_000, "50-100"),
        (100_000, 200_000, "100-200"), (200_000, 250_001, "200-250")]


def panel_b():
    R = matrix_reductions()
    pools = {d: R[f"ratio_{d}"] for d in range(1, int(R["_nd"][0]))}
    pairs = p27_pairs()
    if max(p["dist"] for p in pairs) > 250_000:
        raise SystemExit("a P27 pair exceeds 250 kb; the window assumption in this panel is wrong")

    # per-set, per-bin medians, and the genome background distance-matched to the same bin
    med = {g: [] for g in ORDER}
    nper = {g: [] for g in ORDER}
    bg = []
    for lo, hi, _ in BINS:
        offs = range(max(1, lo // 10_000), hi // 10_000 if hi <= 250_000 else 25)
        bg.append(float(np.median(np.concatenate([pools[d] for d in offs]))))
        for g in ORDER:
            v = [p["log2_lum_basal"] for p in pairs if p["group"] == g and lo <= p["dist"] < hi]
            med[g].append(float(np.median(v)))
            nper[g].append(len(v))

    # the whole-set numbers, which are what the legend and the section quote
    delta, whole_bg = {}, {}
    for g in ORDER:
        sub = [p for p in pairs if p["group"] == g]
        cnt = collections.Counter(max(1, min(50, int(round(p["dist"] / 10_000)))) for p in sub)
        whole_bg[g] = weighted_median(pools, cnt)
        delta[g] = float(np.median([p["log2_lum_basal"] for p in sub])) - whole_bg[g]
    genome = float(np.median(np.concatenate([pools[d] for d in pools])))

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(56)))
    lab = {g: f"{g.replace('_', ' ')}, {len(([p for p in pairs if p['group'] == g])):,}"
           for g in ORDER}
    lab["_bg"] = "all cis bin pairs"
    Rw = PS.widest(fig, list(lab.values()), AXIS) / PS.mm(85) + 0.012
    ax = fig.add_axes([0.175, 0.285, 0.965 - Rw - 0.175, 0.665])
    xs = np.arange(len(BINS))
    ax.plot(xs, bg, color=P.GRAY, lw=1.6, zorder=2, solid_capstyle="round", alpha=0.85)
    for g in ORDER:
        ax.plot(xs, med[g], "o-", color=ARMCOL[g], lw=0.9, ms=2.4, zorder=4,
                markeredgewidth=0, solid_capstyle="round")
    ax.set_xlim(-0.22, len(BINS) - 0.78)
    ax.set_ylim(min(min(med[g]) for g in ORDER) - 0.035, max(max(med[g]) for g in ORDER) + 0.030)
    ax.set_xticks(xs)
    ax.set_xticklabels([b[2] for b in BINS], fontsize=AXIS)
    frame(ax, "separation (kb)", "log2 contact,\nluminal / basal")
    # END LABELS, NOT A LEGEND BOX. At the last bin the five series sit 0.041 or more apart, which
    # is 3.2 mm against a 2.5 mm line, so they cannot collide; at the FIRST bin the background and
    # Luminal TamR are 0.003 apart and would.
    ends = [(bg[-1], lab["_bg"], P.GRAY)] + [(med[g][-1], lab[g], ARMCOL[g]) for g in ORDER]
    for y, txt, colr in ends:
        ax.annotate(txt, xy=(len(BINS) - 1, y), xytext=(4, 0), textcoords="offset points",
                    fontsize=AXIS, color=colr, va="center", ha="left", annotation_clip=False)
    # THE WHOLE-SET DELTAS, WHICH ARE WHAT THE SECTION QUOTES. Each set's own distance-matched
    # background, not the per-bin one drawn above, so the two cannot be confused: the grey line is
    # the zero point and these are the distances from it over all of that set's pairs.
    rowkey(fig, [("against the background:", P.GRAY),
                 (f"Luminal {delta['Luminal']:+.3f}", LUM),
                 (f"Basal {delta['Basal']:+.3f}", BAS),
                 (f"span {delta['Luminal'] - delta['Basal']:+.3f}", P.INK)], 0.022, 0.038)
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "S9b the arm offset")
    PS.save(fig, f"{outdir('b')}/S9b_arm_offset_by_distance")
    print(f"      genome-wide median {genome:+.4f} over {sum(pools[d].size for d in pools):,} "
          f"cis bin pairs; distance-matched background "
          + " ".join(f"{g[:3]} {whole_bg[g]:+.4f}" for g in ORDER))
    print("      delta against the background: "
          + "  ".join(f"{g.replace('_', ' ')} {delta[g]:+.4f}" for g in ORDER)
          + f"   (span {delta['Luminal'] - delta['Basal']:+.4f})")
    print("      per-bin n: " + "  ".join(f"{g[:3]} {nper[g]}" for g in ORDER))


# =================================================================================================
# c  THE COMPARTMENT SWITCHING BACKGROUND P36 HAS NO CONTROL FOR. 85 x 56 mm.
#
# Figure 6f draws the two SWITCH columns of P36's table. What the table has no row for is the
# genome, and without it neither the asymmetry nor the denominators can be read. Both are here:
#
#   * The genome switches NEARLY SYMMETRICALLY, 7.57% A-luminal/B-basal against 6.13% the other
#     way, a ratio of 1.24. The luminal-opened set runs 29x and the basal-opened 0.20x. So the
#     asymmetry is a property of the peak sets and not of these two compartment tracks.
#   * Peaks are 90.9% A-in-both-arms against the genome's 40.8%. That is the H3K27ac and
#     accessibility bias made visible rather than asserted, and it is the honest context for every
#     contact number in this section.
#
# COLOUR. van den Brand draw A red and B blue. That collides head-on with `P.SUBTYPE`, where
# Luminal is blue and Basal is red, and this panel has to show both at once. The two non-switching
# classes take greys and the two switch classes take the lineage colours, which also ties the panel
# to Figure 6f.
# =================================================================================================
def panel_c():
    a = pd.read_csv(f"{YOST}/p36_compartment_asymmetry.csv").set_index("opened_by").reindex(ORDER)
    z = np.load(COMP)
    L, B = [], []
    for c in [str(x) for x in z["_chroms"]]:
        kl, kb = f"ev_luminal_{c}", f"ev_basal_{c}"
        if kl not in z.files or kb not in z.files:
            continue
        n = min(len(z[kl]), len(z[kb]))
        L.append(z[kl][:n]); B.append(z[kb][:n])
    L, B = np.concatenate(L), np.concatenate(B)
    m = np.isfinite(L) & np.isfinite(B)
    L, B = L[m], B[m]
    gen = [100 * float(((L > 0) & (B > 0)).mean()), 100 * float(((L < 0) & (B < 0)).mean()),
           100 * float(((L > 0) & (B < 0)).mean()), 100 * float(((L < 0) & (B > 0)).mean())]
    r = float(np.corrcoef(L, B)[0, 1])

    rows = [("all 100 kb bins", gen, P.INK)] + [
        (g.replace("_", " "), [float(a.loc[g, k]) for k in
                               ("A_both", "B_both", "A_lum_B_bas", "B_lum_A_bas")], ARMCOL[g])
        for g in ORDER]
    for name, v, _ in rows:
        if abs(sum(v) - 100) > 0.05:
            raise SystemExit(f"{name} composition sums to {sum(v):.2f}, not 100")

    SEG = [("A in both arms", "#D3D8E0"), ("B in both arms", P.GRAYLT),
           ("A luminal, B basal", LUM), ("B luminal, A basal", BAS)]
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(56)))
    Lw = PS.widest(fig, [x[0] for x in rows], AXIS) / PS.mm(85) + 0.030
    ax = fig.add_axes([Lw, 0.215, 0.860 - Lw, 0.620])
    y = np.arange(len(rows))
    for i, (_, v, _) in enumerate(rows):
        left = 0.0
        for val, (_, colr) in zip(v, SEG):
            ax.barh(i, val, left=left, height=0.62, color=colr, zorder=3,
                    edgecolor=P.INK, linewidth=0.18)
            left += val
        ax.text(101.5, i, f"{v[2]:.1f}", fontsize=AXIS, color=LUM, va="center", ha="left")
        ax.text(112.5, i, f"{v[3]:.1f}", fontsize=AXIS, color=BAS, va="center", ha="left")
    ax.set_xlim(0, 122)
    ax.set_ylim(len(rows) - 0.45, -0.55)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_yticks(y)
    ax.set_yticklabels([x[0] for x in rows], fontsize=AXIS)
    for t_, (_, _, colr) in zip(ax.get_yticklabels(), rows):
        t_.set_color(colr)
    ax.tick_params(axis="y", length=0)
    frame(ax, "% of the set's peaks, or of the genome", None)
    # TWO KEY LINES, FLUSH LEFT. Four entries on one line measured 96 mm against an 85 mm canvas
    # and ran off the right edge; PS.audit did not report it and the saved PNG did.
    swatchkey(fig, [SEG[0], SEG[1]], 0.022, 0.950)
    swatchkey(fig, [SEG[2], SEG[3]], 0.022, 0.883)
    fig.text(Lw, 0.038, f"PC1 luminal against basal, r {r:.2f} over {L.size:,} bins",
             fontsize=AXIS, color=P.GRAY, va="baseline", ha="left")
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "S9c compartment background")
    PS.save(fig, f"{outdir('c')}/S9c_compartment_background")
    print(f"      genome A/A {gen[0]:.2f}  B/B {gen[1]:.2f}  A-lum/B-bas {gen[2]:.2f}  "
          f"B-lum/A-bas {gen[3]:.2f}  (ratio {gen[2] / gen[3]:.2f}), PC1 r {r:.3f}")
    print(f"      luminal-opened switch ratio {a.loc['Luminal', 'A_lum_B_bas'] / a.loc['Luminal', 'B_lum_A_bas']:.1f}x, "
          f"basal-opened {a.loc['Basal', 'A_lum_B_bas'] / a.loc['Basal', 'B_lum_A_bas']:.2f}x")


# =================================================================================================
# d  P37, THE DISTANCE-PRESERVING SHUFFLE, AT THE TWO SCALES IT NEEDS. 85 x 58 mm.
#
# P37 changed the claim and it has to be drawn in a way that keeps BOTH halves. P24 explained its
# negative by saying a contact map is largely a distance map. Permuting contact values among pairs
# at the same separation destroys that explanation: 0 of 200 permutations reached the real value, so
# the map carries pair-specific information. AND the size of that information is 0.00045 against a
# 0.06435 gap to distance alone, which is 144 times too small to matter.
#
# TWO AXES AT TWO SCALES IS THE ONLY HONEST CHART HERE. On one scale the real and shuffled values
# are the same point, which is the second half; on the zoom they separate cleanly, which is the
# first. Drawing either alone would be drawing half the result.
#
# NO p-VALUE, DELIBERATELY. The record says so in as many words: with 2.8 million pairs the null is
# extremely tight, so a negligible effect is significant. Report the effect size, not the p. The
# competitor prints no p anywhere in six figures for a related reason.
#
# THE NULL IS AN INTERVAL, NOT A HISTOGRAM, AND THAT IS A LIMITATION OF THE OUTPUT FILE. The target
# venue's accepted form (Gao 2026, Fig 2e) is a permutation histogram with the observed value on
# it. `p37_distance_preserving_shuffle.py` writes the mean and the 95% range and not the 200 values.
# =================================================================================================
def panel_d():
    t = pd.read_csv(f"{YOST}/p37_distance_preserving_shuffle.csv").set_index("quantity").value
    dist = float(t["auprc_distance_only"])
    real = float(t["auprc_abc_real_contact"])
    null = float(t["auprc_abc_shuffled_mean"])
    lo, hi = float(t["shuffled_ci_lo"]), float(t["shuffled_ci_hi"])
    nperm, nge = int(t["n_permutations"]), int(t["n_perm_ge_real"])
    gap_big, gap_small = dist - real, real - null

    rows = [("distance only", dist, P.GRAY),
            ("ABC, measured contact", real, P.RED),
            ("distance-matched shuffle", null, P.GRAYLT)]
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(58)))
    Lw = PS.widest(fig, [r[0] for r in rows], AXIS) / PS.mm(85) + 0.040

    # TOP, THE FULL SCALE. The two ABC bars are the same length here and that IS the second half of
    # the result: whatever the map carries beyond distance is invisible next to the gap to distance.
    ax = fig.add_axes([Lw, 0.600, 0.860 - Lw, 0.330])
    y = np.arange(len(rows))
    ax.barh(y, [r[1] for r in rows], height=0.56, color=[r[2] for r in rows], zorder=3)
    for i, (_, v, c) in enumerate(rows):
        ax.text(v + 0.0035, i, f"{v:.5f}", va="center", ha="left", fontsize=AXIS, color=c)
    ax.set_xlim(0, 0.146)
    ax.set_ylim(len(rows) - 0.42, -0.58)
    ax.set_xticks([0, 0.05, 0.10])
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=AXIS)
    for t_, (_, _, c) in zip(ax.get_yticklabels(), rows):
        t_.set_color(c)
    ax.tick_params(axis="y", length=0)
    frame(ax, None, None)

    # BOTTOM, THE SAME TWO QUANTITIES AT A HUNDRED TIMES THE MAGNIFICATION, where they come apart.
    # No repeated row labels: the two colours are already keyed above, which is the house idiom and
    # buys the width back.
    ax2 = fig.add_axes([Lw, 0.300, 0.860 - Lw, 0.100])
    ax2.add_patch(plt.Rectangle((lo, -0.5), hi - lo, 1.0, facecolor=P.GRAYLT, edgecolor="none",
                                zorder=2))
    ax2.plot([null, null], [-0.5, 0.5], color=P.GRAY, lw=0.8, zorder=3)
    ax2.plot([real, real], [-0.62, 0.62], color=P.RED, lw=1.1, zorder=4)
    ax2.set_xlim(0.05035, 0.05130)
    ax2.set_ylim(-0.85, 0.85)
    ax2.set_yticks([])
    ax2.set_xticks([0.0505, 0.0510])
    frame(ax2, "area under the precision-recall curve", None)
    ax2.spines["left"].set_visible(False)

    # the magnification, said once, as a measurement rather than as a sentence
    fig.text(0.860, 0.432, f"magnified x{0.146 / (0.05130 - 0.05035):.0f}", fontsize=AXIS,
             color=P.GRAY, va="baseline", ha="right")
    rowkey(fig, [(f"gap to distance {gap_big:.5f}", P.INK),
                 (f"gain over the shuffle {gap_small:.5f}", P.INK)], 0.022, 0.078)
    rowkey(fig, [(f"{nge} of {nperm} permutations reached it", P.GRAY),
                 (f"{gap_big / gap_small:.0f} times the gain", P.INK)], 0.022, 0.022)
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "S9d distance-preserving shuffle")
    PS.save(fig, f"{outdir('d')}/S9d_distance_preserving_shuffle")
    print(f"      real {real:.5f} against shuffled {null:.5f} [{lo:.5f}, {hi:.5f}], {nge}/{nperm}; "
          f"gap to distance {gap_big:.5f}, which is {gap_big / gap_small:.0f}x the gain")


# =================================================================================================
# e  P42, THE ANTIBODY-FREE REPLICATION, AND THE POSITIVE CONTROL. 170 x 58 mm.
#
# WHY THIS IS IN A SUPPLEMENT ABOUT PRIMARY TUMOURS. The structural variants and the neo-loops are
# out of this figure because they are cell-line RESULTS offered as findings. P42 is a cell-line
# CONTROL on a primary-tumour finding, which is the opposite use of the same substrate, and the
# record is explicit that P27 must carry it: it reproduces in an antibody-free map at z +2.9, the
# trend tracks accessibility effect size in the expected direction in both arms, and the effect
# outside HiChIP is several-fold smaller than inside it. All three sentences, not the first alone,
# which is why the positive control sits beside the attenuation rather than in the legend.
#
# LEFT, THE ATTENUATION, AS A LOG SLOPEGRAPH. The argument is that the two lines are NOT PARALLEL.
# HiChIP concentrates reads at acetylated anchors while plain Hi-C spreads them genome-wide, so a
# compressed ratio was expected and would have been benign: under pure measurement compression
# signal and noise shrink together. They do not. A card can say "signal shrank seven times more
# than noise"; only a picture shows the divergence.
#
# RIGHT, THE POSITIVE CONTROL, WHICH IS WHAT MAKES THE LEFT INTERPRETABLE. Accessibility effect
# size comes from the Layer 1a differential test on the peak matrix and has never seen a contact
# map. If the contact ratio tracks it, the map is seeing real signal. Luminal-opened must run
# positive and Basal-opened negative, and all four points are correctly signed. Quartiles were the
# first version of this test and they misled, so the per-pair Spearman is the primary read and the
# quartile table is deliberately not drawn.
# =================================================================================================
def panel_e():
    rep = pd.read_csv(f"{WANG}/p42_antibody_free_replication.csv").set_index("group")
    pc = pd.read_csv(f"{WANG}/p42_positive_control.csv")
    perm = pc[pc.stratum == "label_permutation"].iloc[0].cellline_z

    # The shared 8,708-pair set, rebuilt with the producing scripts' own constants and loaders so
    # only the row loop is duplicated. That is the same precedent `p27_lineage_contact.build_pairs`
    # set when it duplicated its own `main()` rather than editing a published result.
    sys.path.insert(0, SCRIPTS)
    import p42_positive_control as PC42
    import p27_lineage_contact as P27
    lum, bas = PC42.load_contact("MCF7"), PC42.load_contact("MDAMB231")
    fc = {}
    for r in csv.DictReader(open(PC42.ANN)):
        if r.get("layer") == "Layer1a" and r.get("direction") == "opened":
            try:
                fc[(r["seqnames"], int(r["start"]), int(r["end"]), r["group"])] = float(r["Log2FC"])
            except (ValueError, KeyError):
                pass
    yost = {(r["chrom"], r["peak_mid"], r["tss"]): r["log2_lum_basal"] for r in P27.build_pairs()}

    cell, yo, trend_rows = collections.defaultdict(list), collections.defaultdict(list), []
    with gzip.open(PC42.PAIRS, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = r["openedBy"]
            c, s, e = r["chrom"], int(r["chromStart"]), int(r["chromEnd"])
            mid, tss = (s + e) // 2, int(r["startTSS"])
            k = (c, mid, tss)
            a, b = lum.get(k), bas.get(k)
            if a is None or b is None or a != a or b != b or (a <= 0 and b <= 0):
                continue
            cv = math.log2((a + PC42.PSEUDO) / (b + PC42.PSEUDO))
            cell[g].append(cv)
            if yost.get(k) is not None:
                yo[g].append(yost[k])
            L2 = fc.get((c, s, e, g))
            if L2 is not None and g in ("Luminal", "Basal"):
                trend_rows.append((g, L2, cv, yost.get(k)))
    n_shared = sum(len(v) for v in cell.values())
    if n_shared != 8708:
        raise SystemExit(f"the shared P42 pair set is {n_shared}, not the recorded 8,708")
    for g in ORDER:
        if abs(float(np.median(cell[g])) - float(rep.loc[g, "median_log2_luminal_over_basal"])) > 5e-4:
            raise SystemExit(f"{g} cell-line median does not reproduce the released value")

    def centred_iqr(d):
        v = np.concatenate([np.asarray(d[g]) - np.median(d[g]) for g in ORDER])
        return float(np.subtract(*np.percentile(v, [75, 25])))

    sig = [float(np.median(yo["Luminal"]) - np.median(yo["Basal"])),
           float(np.median(cell["Luminal"]) - np.median(cell["Basal"]))]
    noi = [centred_iqr(yo), centred_iqr(cell)]
    std = [sig[0] / noi[0], sig[1] / noi[1]]

    from scipy.stats import spearmanr
    rho = {}
    for g in ("Luminal", "Basal"):
        v = [r for r in trend_rows if r[0] == g]
        x = np.array([r[1] for r in v])
        rho[(g, "cell")] = spearmanr(x, np.array([r[2] for r in v]))
        ok = np.array([r[3] is not None for r in v])
        rho[(g, "yost")] = spearmanr(x[ok], np.array([r[3] for r in v if r[3] is not None]))
        rho[(g, "n")] = int(ok.sum())

    fig = plt.figure(figsize=(PS.mm(170), PS.mm(58)))
    # ---- left: the slopegraph, normalised to 1 at the HiChIP measurement ----
    ax = fig.add_axes([0.088, 0.300, 0.230, 0.610])
    for k in (0, 1):
        ax.axvline(k, color=P.BORDER, lw=0.4, zorder=1)
    ax.plot([0, 1], [1.0, noi[1] / noi[0]], "o-", lw=0.9, ms=2.4, color=P.GRAY, zorder=3,
            markeredgewidth=0, solid_capstyle="round")
    ax.plot([0, 1], [1.0, sig[1] / sig[0]], "o-", lw=0.9, ms=2.4, color=P.RED, zorder=4,
            markeredgewidth=0, solid_capstyle="round")
    ax.set_yscale("log")
    ax.set_xticks([0, 1])
    # 27 Nov 2026: the comparison uses the 8 luminal and 4 basal tumours; the cohort has 13 (one HER2)
    ax.set_xticklabels(["H3K27ac HiChIP\n8 luminal, 4 basal", "plain Hi-C\n2 cell lines"], fontsize=AXIS,
                       linespacing=1.3)
    ax.set_xlim(-0.16, 1.10)
    ax.set_ylim(sig[1] / sig[0] * 0.62, 1.55)
    ax.set_yticks([1, 0.1, sig[1] / sig[0]])
    ax.set_yticklabels(["1", "1/10", f"1/{sig[0] / sig[1]:.0f}"], fontsize=AXIS)
    ax.minorticks_off()
    frame(ax, None, "relative to the\nHiChIP measurement")
    # THE TWO LABELS GO IN THE ONE CORNER NEITHER LINE ENTERS, right-aligned to the plotting area.
    # Anchored to their own end points they sat ON the grey line, and a key over the data is the
    stack(ax, [(f"signal, {sig[0] / sig[1]:.0f}-fold smaller", P.RED),
               (f"noise, {noi[0] / noi[1]:.0f}-fold smaller", P.GRAY)],
          x=0.975, top=0.975, ha="right")
    # NO BOTTOM SPINE: a slopegraph has two categories and no continuous x, so a rule between them
    # measures nothing. The two faint verticals do the anchoring, which is the slopegraph's idiom.
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", length=0)
    fig.text(0.024, 0.075, f"standardised effect {std[0]:.3f} to {std[1]:.3f}", fontsize=AXIS,
             color=P.NAVY, va="baseline", ha="left", fontweight="bold")
    fig.text(0.024, 0.022, f"difference {sig[0]:+.4f} to {sig[1]:+.4f} on {n_shared:,} shared pairs",
             fontsize=AXIS, color=P.GRAY, va="baseline", ha="left")

    # ---- right: the positive control ----
    names = {"Luminal": "Luminal-opened", "Basal": "Basal-opened"}
    Lw = PS.widest(fig, list(names.values()), AXIS) / PS.mm(170) + 0.012
    ax2 = fig.add_axes([0.470 + Lw, 0.300, 0.955 - 0.470 - Lw, 0.610])
    ax2.axvline(0, color=P.BORDER, lw=0.6, zorder=2)
    # THE FILLED p SITS ABOVE ITS POINT AND THE OPEN p BELOW. Both above, the Basal pair overlapped:
    # the two rho values are 0.025 apart, which is 4 mm here, against two 11 mm labels.
    for i, g in enumerate(("Luminal", "Basal")):
        for tag, filled in (("yost", True), ("cell", False)):
            r_, p_ = rho[(g, tag)]
            ax2.scatter([r_], [i], s=19, zorder=4, linewidths=0.6,
                        color=ARMCOL[g] if filled else "none", edgecolors=ARMCOL[g])
            ax2.annotate(f"p {p_:.2g}", xy=(r_, i), xytext=(0, 4.2 if filled else -4.6),
                         textcoords="offset points", fontsize=AXIS, color=P.GRAY, ha="center",
                         va="bottom" if filled else "top")
    ax2.set_yticks([0, 1])
    ax2.set_yticklabels([names[g] for g in ("Luminal", "Basal")], fontsize=AXIS)
    for t_, g in zip(ax2.get_yticklabels(), ("Luminal", "Basal")):
        t_.set_color(ARMCOL[g])
    ax2.set_ylim(1.62, -0.72)
    ax2.tick_params(axis="y", length=0)
    ax2.set_xlim(-0.105, 0.195)
    frame(ax2, "Spearman rho, contact ratio against accessibility effect size", None)
    # UPPER LEFT, which is the empty half: every rho but one is positive and the Basal pair sits
    # on the lower row.
    stack(ax2, [("filled  H3K27ac HiChIP", P.INK), ("open  plain Hi-C", P.GRAY)],
          x=0.015, top=0.985, ha="left")
    fig.text(0.470 + Lw, 0.075, f"200 label permutations, z mean {float(perm.split()[1]):+.2f} "
             f"sd {float(perm.split()[3]):.2f}", fontsize=AXIS, color=P.GRAY, va="baseline",
             ha="left")
    fig.text(0.470 + Lw, 0.022, f"n {rho[('Luminal', 'n')]:,} Luminal-opened and "
             f"{rho[('Basal', 'n')]:,} Basal-opened", fontsize=AXIS, color=P.GRAY,
             va="baseline", ha="left")
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "S9e antibody-free replication")
    PS.save(fig, f"{outdir('e')}/S9e_antibody_free_control")
    print(f"      signal {sig[0]:.4f} to {sig[1]:.4f} ({sig[0]/sig[1]:.1f}x), noise {noi[0]:.4f} "
          f"to {noi[1]:.4f} ({noi[0]/noi[1]:.1f}x), standardised {std[0]:.3f} to {std[1]:.3f}")
    for g in ("Luminal", "Basal"):
        print(f"      {g}-opened  Yost rho {rho[(g,'yost')][0]:+.4f} p {rho[(g,'yost')][1]:.2g}   "
              f"cell line rho {rho[(g,'cell')][0]:+.4f} p {rho[(g,'cell')][1]:.2g}")


if __name__ == "__main__":
    for letter in (sys.argv[1:] or ["a", "b", "c", "d", "e"]):
        {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d, "e": panel_e}[letter]()
