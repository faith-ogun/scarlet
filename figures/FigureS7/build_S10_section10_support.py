#!/usr/bin/env python3
"""Builds panels of Figure S7 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import bisect
import collections
import csv
import itertools
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

ROOT = "/path/to/scarlet"
L5 = f"{ROOT}/analysis/layer5_gwas"
VDIR = f"{L5}/data"
OUT5 = f"{L5}/outputs/precision_v627812"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
TABLEA7 = f"{ROOT}/analysis/layer3_peak2gene/outputs/TableA7_enhancer_gene_confidence_tiers.csv"
ANN = f"{ROOT}/analysis/layer4_tumour_normal/outputs/annotated"
CNVDIR = f"{ROOT}/analysis/cnv_malignancy/outputs"
PAN = f"{HERE}/panels"
CACHE = f"{HERE}/_cache"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

LUMC, BASC = P.SUBTYPE["Luminal"], P.SUBTYPE["Basal"]
NEUTRAL = P.GRAY            # ER-neutral: a real phenotype class, but not a lineage, so not a hue
RESTC = "#D8DBE0"           # moderate / unflagged remainder
FACHC, CATC = P.NAVY, "#0E7C7B"     # the two SOURCES; teal is the null colour Figure 2d settled on
LINE_MM = 2.9               # the house key pitch, fixed in mm so two panels cannot drift apart

# The 12 epithelial foregrounds of the lineage-matched design, taken from l5_locus_level_null.py's
# own LUM/BAS lists rather than reconstructed, so panel b cannot drift from Figure 7a.
LUM_FG = [("Layer1a", "Luminal", "opened"), ("Layer1a", "Luminal_TamR", "opened"),
          ("Layer1b", "Luminal", "opened"), ("Layer1b", "Luminal_AR_high", "opened"),
          ("Layer1b", "Luminal_Proliferating", "opened"), ("Layer1b", "Luminal_TamR", "opened"),
          ("Layer4b", "Luminal", "gained in tumour")]
BAS_FG = [("Layer1a", "Basal", "opened"), ("Layer1b", "Basal_Myoepithelial", "opened"),
          ("Layer1b", "Basal_like_EMT", "opened"), ("Layer1b", "Normal_Myoepithelial", "opened"),
          ("Layer4b", "Normal_Myoepithelial", "gained in tumour")]
LIN = {k: "luminal" for k in LUM_FG} | {k: "basal" for k in BAS_FG}

SETS = ["fachal_overall", "fachal_strong", "fachal_ERpos", "fachal_ERneg", "fachal_ERneutral",
        "gwas_breast_overall", "gwas_breast_ERpos", "gwas_breast_ERneg"]
NICE = {"fachal_overall": "Fachal, all credible variants", "fachal_strong": "Fachal, strong signals",
        "fachal_ERpos": "Fachal, ER-positive", "fachal_ERneg": "Fachal, ER-negative",
        "fachal_ERneutral": "Fachal, ER-neutral", "gwas_breast_overall": "GWAS Catalog, all breast",
        "gwas_breast_ERpos": "GWAS Catalog, ER-positive", "gwas_breast_ERneg": "GWAS Catalog, ER-negative"}

# What the record says these must come to. Asserted, never assumed.
RECORDED_PEAKS = {"fachal_overall": 1750, "fachal_ERpos": 186, "fachal_ERneg": 84,
                  "fachal_strong": 770, "gwas_breast_ERpos": 36, "gwas_breast_ERneg": 48}
RECORDED_OMNIBUS = (2.0798, 0.0012)
RECORDED_COPYCLEAN = {"fachal_strong": (4.88, 4.47), "fachal_ERpos": (10.65, 6.68),
                      "fachal_overall": (2.42, 2.28)}


def outdir(letter):
    d = f"{PAN}/{letter}"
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
    carry its own word. Panel a's remainder class is a light grey; a light grey word at 7 pt is
    illegible and recolouring it would break the link to the segment. S9c reached the same place.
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


# =================================================================================================
# THE PEAK SET AND THE VARIANT OVERLAPS, READ ONCE AND CACHED.
#
# THE OVERLAP RULE IS THE PROJECT'S AND IS NOT REINVENTED: `s <= ve <= e` on the
# half-open BED interval, which is what `l5_locus_level_null.py` and `l5_copyclean_rerun.py` both
# before anything is drawn. Positions are deduplicated on (chrom, end) first, because
# `gwas_breast_overall.bed` carries 5,699 lines over 5,578 distinct positions and the Methods
# quotes the distinct count.
# =================================================================================================
def peak_universe():
    keys, breadth = [], []
    with open(BREADTH) as fh:
        for r in csv.DictReader(fh):
            keys.append((r["seqnames"], int(r["start"]), int(r["end"])))
            breadth.append(int(r["breadth"]))
    return keys, np.array(breadth)


def variant_overlaps():
    """Per set: distinct positions, positions inside a peak, and the peak mask. Cached."""
    f = f"{CACHE}/variant_overlaps.npz"
    keys, breadth = peak_universe()
    if os.path.exists(f):
        z = dict(np.load(f, allow_pickle=True))
        if int(z["_npk"][0]) == len(keys):
            return keys, breadth, z
    os.makedirs(CACHE, exist_ok=True)
    pos = {k: i for i, k in enumerate(keys)}
    npk = len(keys)
    bystart = collections.defaultdict(list)
    for (c, s, e), i in pos.items():
        bystart[c].append((s, e, i))
    for c in bystart:
        bystart[c].sort()

    z = {"_npk": np.array([npk])}
    for name in SETS:
        m = np.zeros(npk, dtype=bool)
        seen, inside = set(), 0
        chrom_end = []
        for line in open(f"{VDIR}/{name}.bed"):
            p = line.split()
            if len(p) < 3:
                continue
            c, vs, ve = p[0], int(p[1]), int(p[2])
            if (c, ve) in seen:
                continue
            seen.add((c, ve))
            chrom_end.append(f"{c}:{ve}")
            hit = False
            for s, e, i in bystart.get(c, []):
                if s <= ve <= e:  # peaks are 1-based closed, variant at BED end
                    m[i] = True
                    hit = True
            inside += hit
        z[f"mask_{name}"] = m
        z[f"n_{name}"] = np.array([len(seen)])
        z[f"in_{name}"] = np.array([inside])
        z[f"ids_{name}"] = np.array(chrom_end)
    np.savez_compressed(f, **z)
    return keys, breadth, z


def peaks_reached_closed(name, keys):
    """Peaks holding a variant, with peaks as 1-based closed intervals and the variant at the BED end."""
    bychrom = collections.defaultdict(list)
    for c, s, e in keys:
        bychrom[c].append((s, e))
    for c in bychrom:
        bychrom[c].sort()
    hit = set()
    for line in open(f"{VDIR}/{name}.bed"):
        p = line.split()
        if len(p) < 3:
            continue
        c, pos = p[0], int(p[2])
        L = bychrom.get(c, [])
        i = max(0, bisect.bisect_right(L, (pos, float("inf"))) - 3)
        for s, e in L[i:i + 6]:
            if s <= pos <= e:
                hit.add((c, s))
    return len(hit)


def assert_provenance(z):
    """The recorded peak counts, and the nesting Fachal's own paper asserts. Fail loudly."""
    for name, want in RECORDED_PEAKS.items():
        got = int(z[f"mask_{name}"].sum())
        if got != want:
            raise SystemExit(f"{name} reaches {got} peaks against the recorded {want}")
    ids = {n: set(z[f"ids_{n}"].tolist()) for n in SETS}
    cls = ids["fachal_ERpos"] | ids["fachal_ERneg"] | ids["fachal_ERneutral"]
    if cls != ids["fachal_strong"]:
        raise SystemExit("the three Fachal phenotype classes do not partition the strong set")
    for a, b in itertools.combinations(["fachal_ERpos", "fachal_ERneg", "fachal_ERneutral"], 2):
        if ids[a] & ids[b]:
            raise SystemExit(f"{a} and {b} share {len(ids[a] & ids[b])} positions; not disjoint")
    if not ids["fachal_strong"] <= ids["fachal_overall"]:
        raise SystemExit("the Fachal strong set is not inside the overall set")
    return ids


# =================================================================================================
# a  THE EIGHT VARIANT SETS. 170 x 56 mm.
#
# THE PAPER MOVES BETWEEN THESE AND NEVER DRAWS THEM. Figure 4d leads on `fachal_ERpos`, P86 says
# `fachal_strong` is the more robust of the two and the one to lead with, Figure S3b's funnel runs
# all eight, and the Catalog arms are the three that contribute nothing. A reader has no picture of
# what any of them is.
#
# NOT A FUNNEL, DELIBERATELY. Figure S3b is a funnel and Figure 7's plan rejected a second one. The
# left half is a composition to scale and the right half is a magnitude on a log axis; no test
# survives or fails anywhere on this panel and no padj appears on it.
#
# THE HONEST HEADLINE IS THE SPARSITY, and it is the stated limit of the whole section:
# 1,236 ER-positive credible causal variants reach 186 of 627,812 peaks and 646 ER-negative reach
# =================================================================================================
def panel_a():
    keys, breadth, z = variant_overlaps()
    ids = assert_provenance(z)
    n = {s: int(z[f"n_{s}"][0]) for s in SETS}
    inp = {s: int(z[f"in_{s}"][0]) for s in SETS}
    pk = {s: int(z[f"mask_{s}"].sum()) for s in SETS}
    # 18 Nov 2026: the two "all" bars are drawn as the released screen counts them (Table SM24:
    # Fachal 1,750, Catalog 932). Peaks are 1-based closed, so a variant on a peak's first base
    # counts; the half-open rule above misses it (1,743 and 929).
    for s in ("fachal_overall", "gwas_breast_overall"):
        pk[s] = peaks_reached_closed(s, keys)
    assert (pk["fachal_overall"], pk["gwas_breast_overall"]) == (1750, 932), pk
    shared = len(ids["fachal_overall"] & ids["gwas_breast_overall"])
    cat_both = len(ids["gwas_breast_ERpos"] & ids["gwas_breast_ERneg"])
    rest_f = n["fachal_overall"] - n["fachal_strong"]
    # THE CATALOG'S TWO ER SETS OVERLAP IN 8 POSITIONS. Drawing 179 + 196 + remainder double-counts
    # those 8 and the bar comes to 5,586 rather than to the 5,578 it is drawing. The 8 are assigned
    # once, to the ER-positive segment, so the stack sums to the set; the legend says so, because a
    # fifth key entry for eight variants would be a key entry nobody can see the segment for.
    cat_segs = [(n["gwas_breast_ERpos"], LUMC),
                (n["gwas_breast_ERneg"] - cat_both, BASC),
                (n["gwas_breast_overall"] - len(ids["gwas_breast_ERpos"] | ids["gwas_breast_ERneg"]),
                 RESTC)]

    fig = plt.figure(figsize=(PS.mm(170), PS.mm(56)))
    axL = fig.add_axes([0.050, 0.245, 0.300, 0.460])
    axR = fig.add_axes([0.590, 0.245, 0.310, 0.700])

    # ---- left: composition of the two SOURCES, to a common variant scale -------------------------
    comp = [("Fachal 2020, fine-mapped", FACHC,
             [(n["fachal_ERpos"], LUMC), (n["fachal_ERneg"], BASC),
              (n["fachal_ERneutral"], NEUTRAL), (rest_f, RESTC)]),
            ("GWAS Catalog 2026/07/10", CATC, cat_segs)]
    for k, (lab, labc, segs) in enumerate(comp):
        y, x0 = 1 - k, 0
        for v, colr in segs:
            axL.barh(y, v, left=x0, height=0.40, color=colr, edgecolor=P.INK, linewidth=0.18,
                     zorder=3)
            x0 += v
        axL.text(x0 + 200, y, f"{x0:,}", fontsize=AXIS, color=P.INK, va="center", ha="left")
        axL.text(0, y + 0.33, lab, fontsize=AXIS, color=labc, va="baseline", ha="left")
    axL.set_ylim(-0.55, 1.46)
    axL.set_xlim(0, 12400)
    axL.set_yticks([])
    axL.set_xticks([0, 4000, 8000, 12000])
    axL.set_xticklabels(["0", "4,000", "8,000", "12,000"])
    frame(axL, "credible causal variants / catalogue positions", None)
    axL.spines["left"].set_visible(False)
    # THE KEY GOES ABOVE THE COMPOSITION BARS AND IS TWO LINES, NOT ONE. On one line it is 78 mm
    # and the panel gives it 51 before the right-hand axis's tick labels begin, so the last entry
    # was landing on them. Two lines of two sit inside the composition half and touch nothing.
    swatchkey(fig, [("ER-positive", LUMC), ("ER-negative", BASC)], 0.050, 0.930)
    swatchkey(fig, [("ER-neutral", NEUTRAL), ("moderate or unlabelled", RESTC)], 0.050, 0.845)

    # ---- right: peaks reached, on a log axis, grouped by source ---------------------------------
    order = ["fachal_overall", "fachal_strong", "fachal_ERneutral", "fachal_ERpos", "fachal_ERneg",
             "gwas_breast_overall", "gwas_breast_ERneg", "gwas_breast_ERpos"]
    short = {"fachal_overall": "all credible", "fachal_strong": "strong signals",
             "fachal_ERneutral": "ER-neutral", "fachal_ERpos": "ER-positive",
             "fachal_ERneg": "ER-negative", "gwas_breast_overall": "all breast",
             "gwas_breast_ERneg": "ER-negative", "gwas_breast_ERpos": "ER-positive"}
    barc = {"fachal_ERpos": LUMC, "fachal_ERneg": BASC, "fachal_ERneutral": NEUTRAL,
            "gwas_breast_ERpos": LUMC, "gwas_breast_ERneg": BASC,
            "fachal_overall": FACHC, "fachal_strong": FACHC, "gwas_breast_overall": CATC}
    # a half-row gap between the two sources, so the grouping reads without a rule across the bars
    ypos = np.array([len(order) - 1 - i - (0.6 if i >= 5 else 0.0) for i in range(len(order))])
    for y, s in zip(ypos, order):
        axR.barh(y, pk[s], left=1, height=0.58, color=barc[s], edgecolor=P.INK, linewidth=0.18,
                 zorder=3)
        axR.text(pk[s] * 1.25, y, f"{pk[s]:,}", fontsize=AXIS, color=P.INK, va="center", ha="left")
    axR.set_xscale("log")
    axR.set_xlim(1, 9000)
    axR.set_ylim(ypos.min() - 0.7, ypos.max() + 0.5)
    axR.set_yticks(ypos)
    axR.set_yticklabels([short[s] for s in order], fontsize=AXIS)
    axR.set_xticks([1, 10, 100, 1000])
    axR.set_xticklabels(["1", "10", "100", "1,000"])
    axR.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())   # unlabelled decade ticks only
    frame(axR, "peaks of 627,812 reached", None)
    axR.spines["left"].set_visible(False)
    axR.tick_params(axis="y", length=0)
    # THE SOURCE NAMES ARE ROTATED IN THE MARGIN LEFT OF THE TICK LABELS, so neither the bars nor
    # the numbers are ever crossed by a word. The column width comes off the renderer.
    w_in = fig.get_size_inches()[0]
    lw = PS.widest(fig, [short[s] for s in order], AXIS) / w_in
    xs = axR.get_position().x0 - lw - 2.6 / PS.MM / w_in
    for name, colr, rows in (("Fachal", FACHC, ypos[:5]), ("Catalog", CATC, ypos[5:])):
        yc = axR.transAxes.inverted().transform(
            axR.transData.transform((1, float(np.mean(rows)))))[1]
        pos = axR.get_position()
        fig.text(xs, pos.y0 + yc * pos.height, name, fontsize=AXIS, color=colr,
                 rotation=90, va="center", ha="center")

    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "S10a the variant sets")
    PS.save(fig, f"{outdir('a')}/S10a_variant_set_anatomy")
    print(f"      Fachal strong = ERpos {n['fachal_ERpos']:,} + ERneg {n['fachal_ERneg']:,} + "
          f"ERneutral {n['fachal_ERneutral']:,} = {n['fachal_strong']:,}, disjoint and exact")
    print(f"      Fachal overall {n['fachal_overall']:,}, of which {rest_f:,} moderate or unlabelled")
    print(f"      Catalog overall {n['gwas_breast_overall']:,}; its two ER sets share {cat_both} "
          f"positions, so they are NOT disjoint")
    print(f"      Fachal and Catalog share only {shared} positions of {n['fachal_overall']:,} and "
          f"{n['gwas_breast_overall']:,}")
    print("      " + "  ".join(f"{s.replace('gwas_breast', 'cat').replace('fachal', 'fac')} "
                               f"{inp[s]:,}/{n[s]:,}={100*inp[s]/n[s]:.1f}%" for s in order))
    print(f"      Methods:874 says Fachal 1,750/186/84 and Catalog 932/36/48; it is "
          f"{pk['fachal_overall']:,}/{pk['fachal_ERpos']}/{pk['fachal_ERneg']} and "
          f"{pk['gwas_breast_overall']}/{pk['gwas_breast_ERpos']}/{pk['gwas_breast_ERneg']}")


# =================================================================================================
# b  THE RECEPTOR-CLASS CONTROL. 85 x 70 mm.
#
# THE QUESTION. Figure 7a's diagonal pairs ER-positive variants with luminal chromatin and
# ER-negative with basal. Is that a property of the RECEPTOR LABELS or of the design? Fachal's
# fine-mapping assigns every strong signal to one of THREE phenotype classes and the largest of
# them, ER-neutral at 3,230 variants, has sat in the 528-test screen since 14 September and has
# never been drawn or discussed. An ER-neutral variant is a breast-cancer credible causal variant
# that does not distinguish the receptor classes, so it shares the ascertainment, the fine-mapping,
# the liftOver and the confidence tier of the two sets that do. It is the comparator the design
# wants, and it is better than the field's usual unrelated-trait control for exactly that reason.
#
# BOTH SUBSTITUTIONS ARE DRAWN AND ONLY ONE OF THEM IS COMFORTABLE, which is why both are here.
# Substituted for ER-NEGATIVE the diagonal is gone, 1.05 at p 0.41, so the basal half is genuinely
# carried by ER-negative variants. Substituted for ER-POSITIVE, 1.66 at p 0.021 survives, so the
# luminal half is not exclusively receptor-positive. Breast cancer is majority ER-positive, so a
# variant that does not discriminate receptor status is still predominantly a variant for
# ER-positive disease; a partial luminal lean is what that predicts and the per-lineage folds order
# exactly that way.
#
# THE RANDOMISATION IS THE PUBLISHED ONE. Each of the 12 foregrounds contributes exactly one matched
# and one crossed cell, so the admissible randomisation swaps the two labels within each foreground
# independently: 2^12 = 4,096 arrangements, enumerated exactly rather than sampled. That is
# real design comes back at 2.0798 and p 0.0012 before drawing either substitution.
# =================================================================================================
def screen_cells():
    """(foreground, trait) -> (observed, expected) on measured accessibility breadth."""
    cell = {}
    with open(f"{OUT5}/l5_measured_breadth_screen.csv") as fh:
        for r in csv.DictReader(fh):
            parts = [x.strip() for x in r["set"].split("|")]
            k = (parts[0], parts[1], parts[2])
            if k in LIN:
                cell[(k, r["trait"])] = (int(r["observed"]), float(r["exp_measured"]))
    fgs = [k for k in LIN if (k, "fachal_ERpos") in cell]
    if len(fgs) != 12:
        raise SystemExit(f"{len(fgs)} foregrounds reconstructed, not the design's 12")
    return cell, fgs


def omnibus(cell, fgs, lum_m, lum_c, bas_m, bas_c):
    """Paired-exact matched-over-crossed ratio and its upper-tail p over 2^12 arrangements."""
    pair = [(cell[(k, lum_m if LIN[k] == "luminal" else bas_m)],
             cell[(k, lum_c if LIN[k] == "luminal" else bas_c)]) for k in fgs]

    def ratio(flips):
        mo = me = co = ce = 0.0
        for (m, c), f in zip(pair, flips):
            a, b = (c, m) if f else (m, c)
            mo += a[0]; me += a[1]; co += b[0]; ce += b[1]
        return (mo / me) / (co / ce)

    obs = ratio([0] * len(pair))
    nulls = [ratio(f) for f in itertools.product([0, 1], repeat=len(pair))]
    p = sum(1 for v in nulls if v >= obs) / len(nulls)
    mo = sum(a[0] for a, _ in pair); me = sum(a[1] for a, _ in pair)
    co = sum(b[0] for _, b in pair); ce = sum(b[1] for _, b in pair)
    return dict(ratio=obs, p=p, mo=mo, me=me, co=co, ce=ce, n=len(nulls))


def panel_b():
    cell, fgs = screen_cells()
    real = omnibus(cell, fgs, "fachal_ERpos", "fachal_ERneg", "fachal_ERneg", "fachal_ERpos")
    if abs(real["ratio"] - RECORDED_OMNIBUS[0]) > 5e-4 or abs(real["p"] - RECORDED_OMNIBUS[1]) > 5e-4:
        raise SystemExit(f"the real omnibus came back {real['ratio']:.4f} at p {real['p']:.4f} "
                         f"against the recorded {RECORDED_OMNIBUS}")
    subN = omnibus(cell, fgs, "fachal_ERpos", "fachal_ERneutral",
                   "fachal_ERneutral", "fachal_ERpos")
    subP = omnibus(cell, fgs, "fachal_ERneutral", "fachal_ERneg",
                   "fachal_ERneg", "fachal_ERneutral")

    TR = ["fachal_ERpos", "fachal_ERneutral", "fachal_ERneg"]
    TRC = {"fachal_ERpos": LUMC, "fachal_ERneutral": NEUTRAL, "fachal_ERneg": BASC}
    fold = {}
    for lin in ("luminal", "basal"):
        for t in TR:
            o = sum(cell[(k, t)][0] for k in fgs if LIN[k] == lin)
            e = sum(cell[(k, t)][1] for k in fgs if LIN[k] == lin)
            fold[(lin, t)] = (o, e, o / e)

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(70)))
    axT = fig.add_axes([0.300, 0.615, 0.650, 0.285])
    axB = fig.add_axes([0.300, 0.125, 0.650, 0.285])

    # ---- top: per-lineage fold by phenotype class, on a log axis ---------------------------------
    axT.axvline(1.0, color=P.GRAYLT, lw=0.4, zorder=1)
    for y, lin in ((1, "luminal"), (0, "basal")):
        for j, t in enumerate(TR):
            axT.plot(fold[(lin, t)][2], y + 0.22 - 0.22 * j, "o", ms=3.6, color=TRC[t],
                     mec=P.INK, mew=0.18, zorder=3)
    axT.set_yticks([1, 0])
    axT.set_yticklabels(["luminal\nforegrounds", "basal\nforegrounds"], fontsize=AXIS)
    axT.set_xscale("log")
    axT.set_xlim(0.7, 3.6)
    axT.set_xticks([0.8, 1, 1.5, 2, 3])
    axT.set_xticklabels(["0.8", "1", "1.5", "2", "3"])
    axT.set_ylim(-0.55, 1.55)
    frame(axT, "fold over breadth-matched expectation", None)
    axT.tick_params(axis="y", length=0)
    axT.spines["left"].set_visible(False)

    # ---- bottom: the omnibus under the real design and the two substitutions ---------------------
    # THE LINE TAKES THE COLOUR OF THE CLASS THAT WAS REMOVED, so the key at the top reads across
    # both halves of the panel: the red row is the one with ER-negative taken out.
    rows = [("the receptor\ndesign", real, P.INK),
            ("ER-neutral for\nER-negative", subN, BASC),
            ("ER-neutral for\nER-positive", subP, LUMC)]
    axB.axvline(1.0, color=P.GRAYLT, lw=0.4, zorder=1)
    for k, (lab, d, colr) in enumerate(rows):
        y = 2 - k
        axB.plot([1.0, d["ratio"]], [y, y], "-", color=colr, lw=0.9, zorder=2,
                 solid_capstyle="round")
        axB.plot(d["ratio"], y, "o", ms=4.0, color=colr, mec=P.INK, mew=0.18, zorder=3)
        axB.text(d["ratio"] + 0.055, y, f"{d['ratio']:.2f}, p {d['p']:.4f}", fontsize=AXIS,
                 color=P.INK, va="center", ha="left")
    axB.set_yticks([2, 1, 0])
    axB.set_yticklabels([lab for lab, _, _ in rows], fontsize=AXIS)
    axB.set_xlim(0.88, 2.90)
    axB.set_xticks([1.0, 1.5, 2.0, 2.5])
    axB.set_ylim(-0.6, 2.6)
    frame(axB, "matched fold / crossed fold", None)
    axB.tick_params(axis="y", length=0)
    axB.spines["left"].set_visible(False)
    # the key sits at the TOP EDGE, outside both axes, which is the one band no marker enters
    # the key starts LEFT of the axes, over the empty band above the tick labels, so it ends
    #19 mm short of the panel's right edge rather than running to it: at 85 mm two half-width
    # panels abut, and a key that reaches the edge collides with its neighbour's panel letter
    swatchkey(fig, [("ER-positive", LUMC), ("ER-neutral", NEUTRAL), ("ER-negative", BASC)],
              0.215, 0.950)

    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "S10b the receptor-class control")
    PS.save(fig, f"{outdir('b')}/S10b_receptor_class_control")
    for lab, d, _ in rows:
        print(f"      {lab.replace(chr(10), ' '):30} matched {d['mo']:.0f}/{d['me']:.2f}={d['mo']/d['me']:.3f}  "
              f"crossed {d['co']:.0f}/{d['ce']:.2f}={d['co']/d['ce']:.3f}  "
              f"ratio {d['ratio']:.4f}  p {d['p']:.4f}  over {d['n']:,} arrangements")
    for lin in ("luminal", "basal"):
        print("      " + f"{lin:8}" + "  ".join(
            f"{t.replace('fachal_', ''):10} {fold[(lin, t)][0]:.0f}/{fold[(lin, t)][1]:.2f}="
            f"{fold[(lin, t)][2]:.3f}" for t in TR))


# =================================================================================================
# c  THE COPY-NUMBER CONTROL, P86. 85 x 70 mm.
#
# THE QUESTION, AND IT IS THE BIGGEST HOLE UNDER SECTION 10. `Layer4b | Luminal | gained in tumour`
# is the strongest risk-enriched set in the project. It is Figure 4d's headline and it is one of
# the 24 cells of Figure 7a. A region can gain ATAC signal by being present in more copies, and
# 15.4% of that set sits in copy-gained territory against 3.5% of the lost arm from the same
# samples. So the enrichment has to be tested on the copy-clean part.
#
# THE TRAP THE RECORD RECORDS, AND THE REASON THE TOP HALF OF THIS PANEL EXISTS. A crude version
# was run first: drop the flagged regions from the FOREGROUND and rescale the expected count by the
# flagged share. It gave p 0.058 and was reported as a failure. It is inconsistent: the expected
# count still came from a null drawn over a universe that still contained the removed regions.
# Restricting the universe too also shrinks the expected count, which is why the fold falls from
# 10.7 to 6.7 rather than collapsing. **When you remove regions from a set, remove them from the
# null's universe in the same breath.** The composition bars are what make that visible.
#
# THE MYOEPITHELIAL ARM IS THE INTERNAL CONTROL AND IT RUNS THE OTHER WAY, 4.27% gained against
# 11.20% lost, odds ratio 0.35. The confound is specific to the luminal arm, which is also the arm
# carrying the claim, which is exactly why the test had to be done.
#
# NO UNRESTRICTED FOLD IS DRAWN ON ITS OWN. Every point in the lower half is one end of a
# before-and-after pair. Figure 4d owns the unrestricted bars.
# =================================================================================================
ARMS = {"Luminal": ("Luminal", "Tumour"), "Normal_Myoepithelial": ("Normal_Myoepithelial", "Tumour")}
CC_TRAITS = ["fachal_strong", "fachal_ERpos", "fachal_overall"]
CC_SCRIPT = f"{L5}/scripts/l5_copyclean_rerun.py"
CC_ROW = re.compile(
    r"^(?P<set>\S.*?)\s{2,}(?P<trait>fachal_\w+)\s+(?P<uni>all peaks|copy-clean)\s+"
    r"(?P<n>[\d,]+)\s+(?P<obs>\d+)\s+(?P<exp>[-\d.]+)\s+(?P<fold>[-\d.]+)\s+(?P<p>[\d.]+)")
CC_HDR = re.compile(
    r"^\s+(?P<arm>\S+)\s+threshold\s+(?P<thr>[+-][\d.]+)\s+(?P<bins>\d+) gained bins\s+"
    r"(?P<flag>[\d,]+) of (?P<tot>[\d,]+) peaks flagged \((?P<pct>[\d.]+)%\)")


def copyclean():
    """P86, run from its own script and PARSED, never reimplemented.

    THE REASON THIS SHELLS OUT INSTEAD OF RECOMPUTING. A first version copied the screen out of
    `l5_copyclean_rerun.py` and reproduced every FOLD exactly, 4.88 -> 4.47, 10.65 -> 6.68,
    2.42 -> 2.28, and moved the p-values in the fourth decimal: 0.0107 became 0.0118. Nothing was
    wrong with the arithmetic. The script draws 20,000 hypergeometrics per stratum from ONE seeded
    generator and walks four region sets by four traits by two universes, so the draws a given test
    receives depend on how many tests ran before it. A copy that computes only the rows it draws
    gets a different stream and therefore a different empirical p.

    A panel that prints a p must print the p the record carries, so this runs the producing script
    whole and reads its table. 31 seconds, cached. The composition numbers come out of the same
    output: `n` under `all peaks` minus `n` under `copy-clean` is the flagged count for that set,
    and the per-arm genome rate is in the script's own header lines.
    """
    import json
    f = f"{CACHE}/copyclean.json"
    if os.path.exists(f):
        return json.load(open(f))
    os.makedirs(CACHE, exist_ok=True)
    import subprocess
    print(f"      running {os.path.relpath(CC_SCRIPT, ROOT)} (about 30 s; cached afterwards)")
    r = subprocess.run([sys.executable, CC_SCRIPT], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"l5_copyclean_rerun.py failed:\n{r.stderr}")
    out = {"rows": {}, "genome": {}, "raw": r.stdout}
    for line in r.stdout.splitlines():
        h = CC_HDR.match(line)
        if h:
            out["genome"][h["arm"]] = dict(threshold=float(h["thr"]), bins=int(h["bins"]),
                                           flagged=int(h["flag"].replace(",", "")),
                                           total=int(h["tot"].replace(",", "")),
                                           pct=float(h["pct"]))
            continue
        m = CC_ROW.match(line)
        if m:
            out["rows"][f"{m['set'].strip()}||{m['trait']}||{m['uni']}"] = dict(
                n=int(m["n"].replace(",", "")), obs=int(m["obs"]), exp=float(m["exp"]),
                fold=float(m["fold"]), p=float(m["p"]))
    if len(out["genome"]) != 2 or len(out["rows"]) < 20:
        raise SystemExit(f"parsed {len(out['genome'])} headers and {len(out['rows'])} rows from "
                         f"l5_copyclean_rerun.py; the output format has changed")
    json.dump(out, open(f, "w"), indent=1)
    return out


def panel_c():
    R = copyclean()

    def row(setname, trait, uni):
        k = f"{setname}||{trait}||{uni}"
        if k not in R["rows"]:
            raise SystemExit(f"l5_copyclean_rerun.py printed no row for {k}")
        return R["rows"][k]

    for tr, (want_all, want_clean) in RECORDED_COPYCLEAN.items():
        ga = row("Luminal | gained in tumour", tr, "all peaks")["fold"]
        gc = row("Luminal | gained in tumour", tr, "copy-clean")["fold"]
        if abs(ga - want_all) > 0.02 or abs(gc - want_clean) > 0.02:
            raise SystemExit(f"{tr} came back {ga:.2f} -> {gc:.2f} against P86's "
                             f"{want_all} -> {want_clean}")

    setrows = [("Luminal", "gained in tumour", LUMC), ("Luminal", "lost in tumour", LUMC),
               ("Normal_Myoepithelial", "gained in tumour", BASC),
               ("Normal_Myoepithelial", "lost in tumour", BASC)]
    comp = []
    for arm, direction, colr in setrows:
        nm = f"{arm} | {direction}"
        # every set is printed against fachal_overall first, and `n` is the set size inside the
        # universe, so all peaks minus copy-clean IS the flagged count for that set
        n_all = row(nm, "fachal_overall", "all peaks")["n"]
        n_cln = row(nm, "fachal_overall", "copy-clean")["n"]
        comp.append((arm, direction, colr, n_all, n_all - n_cln))
    odds = {}
    for arm in ARMS:
        g = [c for c in comp if c[0] == arm and c[1] == "gained in tumour"][0]
        l = [c for c in comp if c[0] == arm and c[1] == "lost in tumour"][0]
        odds[arm] = (g[4] / (g[3] - g[4])) / (l[4] / (l[3] - l[4]))
    genome = {a: R["genome"][a]["pct"] for a in ARMS}
    gmean = float(np.mean(list(genome.values())))

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(70)))
    axT = fig.add_axes([0.330, 0.655, 0.615, 0.255])
    axB = fig.add_axes([0.330, 0.120, 0.615, 0.330])

    # ---- top: how much of each Layer4b set sits in copy-gained territory -------------------------
    ypos = np.arange(len(comp))[::-1]
    for y, (arm, direction, colr, nset, nfl) in zip(ypos, comp):
        pct = 100 * nfl / nset
        axT.barh(y, pct, height=0.60, color=colr, alpha=0.90 if "gained" in direction else 0.35,
                 edgecolor=P.INK, linewidth=0.18, zorder=3)
        axT.text(pct + 0.5, y, f"{pct:.1f}%", fontsize=AXIS, color=P.INK, va="center", ha="left")
    axT.axvline(gmean, color=P.GRAYLT, lw=0.4, ls="--", zorder=1)
    axT.set_yticks(ypos)
    axT.set_yticklabels([f"{'Luminal' if a == 'Luminal' else 'Myoepi.'} {d.split()[0]}"
                         for a, d, _, _, _ in comp], fontsize=AXIS)
    axT.set_xlim(0, 20.5)
    axT.set_ylim(-0.55, len(comp) + 0.30)
    axT.set_xticks([0, 5, 10, 15, 20])
    frame(axT, "regions in copy-gained territory (%)", None)
    axT.tick_params(axis="y", length=0)
    axT.spines["left"].set_visible(False)
    # THE REFERENCE LABEL SAT AT THE HEIGHT OF THE LAST BAR AND RAN THROUGH IT. "Myoepi. lost"
    # reaches 11.2% and the label started at 6.2%, so the two overlapped for five percentage
    # points of the axis. It goes to the TOP of the axes, right of its own dashed line, where the
    # longest bar reaches 15.4 on an axis running to 20.5 and nothing else is drawn.
    axT.text(gmean + 0.4, len(comp) - 0.42, f"all 627,812 peaks, {gmean:.1f}%", fontsize=AXIS,
             color=P.GRAY, va="bottom", ha="left")

    # ---- bottom: the enrichment before and after restricting BOTH the set and the universe -------
    ypos = np.arange(len(CC_TRAITS))[::-1]
    for y, tr in zip(ypos, CC_TRAITS):
        a = row("Luminal | gained in tumour", tr, "all peaks")
        c = row("Luminal | gained in tumour", tr, "copy-clean")
        axB.plot([a["fold"], c["fold"]], [y, y], "-", color=P.GRAYLT, lw=0.9, zorder=2,
                 solid_capstyle="round")
        axB.plot(a["fold"], y, "o", ms=3.8, color="white", mec=P.GRAY, mew=0.9, zorder=3)
        axB.plot(c["fold"], y, "o", ms=3.8, color=LUMC, mec=P.INK, mew=0.18, zorder=4)
        # the value goes ABOVE the pair, never beside it: beside, the widest pair pushes its text
        # off the right edge and the narrowest pair pushes it onto the tick label
        axB.text(0.5 * (a["fold"] + c["fold"]), y + 0.24, f"{c['fold']:.2f}x, p {c['p']:.4f}",
                 fontsize=AXIS, color=P.INK, va="bottom", ha="center")
    axB.axvline(1.0, color=P.GRAYLT, lw=0.4, zorder=1)
    # DIRECT LABELS, NOT A KEY, and they sit on the one row whose two markers are far apart
    wide = max(CC_TRAITS, key=lambda t: abs(row("Luminal | gained in tumour", t, "all peaks")["fold"]
                                            - row("Luminal | gained in tumour", t, "copy-clean")["fold"]))
    yw = ypos[CC_TRAITS.index(wide)]
    axB.text(row("Luminal | gained in tumour", wide, "copy-clean")["fold"], yw - 0.26,
             "copy-clean", fontsize=AXIS, color=LUMC, va="top", ha="center")
    axB.text(row("Luminal | gained in tumour", wide, "all peaks")["fold"], yw - 0.26,
             "all peaks", fontsize=AXIS, color=P.GRAY, va="top", ha="center")
    axB.set_yticks(ypos)
    axB.set_yticklabels(["Fachal strong", "Fachal ER-positive", "Fachal all variants"],
                        fontsize=AXIS)
    axB.set_xlim(0.0, 12.4)
    axB.set_ylim(-0.75, len(CC_TRAITS) - 0.35)
    axB.set_xticks([0, 4, 8, 12])
    frame(axB, "fold over breadth-matched expectation", None)
    axB.tick_params(axis="y", length=0)
    axB.spines["left"].set_visible(False)

    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "S10c the copy-number control")
    PS.save(fig, f"{outdir('c')}/S10c_copynumber_control")
    for arm, direction, _, nset, nfl in comp:
        print(f"      {arm} | {direction:18} {nfl:>5,} of {nset:>6,} flagged "
              f"({100*nfl/nset:5.2f}%), arm genome rate {genome[arm]:.1f}% at threshold "
              f"{R['genome'][arm]['threshold']:+.4f} over {R['genome'][arm]['bins']} gained bins")
    for arm in ARMS:
        print(f"      {arm} gained-vs-lost odds ratio {odds[arm]:.2f}")
    for tr in CC_TRAITS:
        a = row("Luminal | gained in tumour", tr, "all peaks")
        c = row("Luminal | gained in tumour", tr, "copy-clean")
        print(f"      {tr:16} all {a['n']:>5,} peaks, {a['obs']:>2} obs, {a['exp']:5.2f} exp, "
              f"{a['fold']:5.2f}x, p {a['p']:.4f}   clean {c['n']:>5,}, {c['obs']:>2}, "
              f"{c['exp']:5.2f}, {c['fold']:5.2f}x, p {c['p']:.4f}")


# =================================================================================================
# d  IS THE MAP SPECIFICALLY BAD AT RISK LOCI? NO. 170 x 56 mm.
#
# THE QUESTION FIGURE 7b OPENS AND DOES NOT ANSWER. 85 of the 129 variant-carrying fine-mapping
# windows reach no gene at all, drawn as grey lines to the floor. A referee reads that as a
# property of risk loci. It is a property of the map.
#
# Peak-to-gene link coverage over all 627,812 peaks is 7.26%, and it is almost entirely a function
# of MEASURED ACCESSIBILITY BREADTH: 0.02% at breadth 0, 1.21% at breadth 1, 12.77% at breadth 23.
# That is not surprising and it is not a defect. A correlation across cells needs variance across
# cells, and a peak open in one cell type out of 23 barely has any. It is the whole reason the
# coverage is what it is, and no figure has shown it.
#
# THE RISK SETS ARE THEN MEASURED AGAINST THEIR OWN BREADTH-MATCHED EXPECTATION, on the same
# stratified exact hypergeometric null the enrichment screen uses, with the same strata edges, seed
# and 20,000 draws. `fachal_strong` is linked at 8.87% against 7.83% expected, fold 1.13 at
# p 0.154. Slightly better than matched chromatin and indistinguishable from it.
#
# COVERAGE, NEVER ACCURACY. Section 8 measured the map losing to the nearest-gene rule on five
# external benchmarks and Figure 7's plan forbids reversing it. This panel asks only how often the
# map says anything at all, and nothing here compares it to proximity.
# =================================================================================================
def link_mask(keys):
    pos = {k: i for i, k in enumerate(keys)}
    m = np.zeros(len(keys), dtype=bool)
    nlink = 0
    with open(TABLEA7) as fh:
        for r in csv.DictReader(fh):
            c, se = r["peak"].split(":")
            s, e = se.split("-")
            i = pos.get((c, int(s), int(e)))
            nlink += 1
            if i is not None:
                m[i] = True
    return m, nlink


def panel_d():
    keys, breadth, z = variant_overlaps()
    lm, nlink = link_mask(keys)
    if int(lm.sum()) != 45556 or nlink != 67301:
        raise SystemExit(f"{nlink:,} links over {int(lm.sum()):,} peaks against the released "
                         f"67,301 over 45,556")
    strong = z["mask_fachal_strong"]
    if int((strong & lm).sum()) != 68:
        raise SystemExit(f"{int((strong & lm).sum())} linked strong-set peaks against Figure 7e's 68")

    strat = np.digitize(breadth, [1, 2, 3, 5, 9, 17])
    rng = np.random.default_rng(1)
    NPERM = 20000

    def matched(m):
        obs = int((m & lm).sum()); n = int(m.sum()); exp = 0.0
        draws = np.zeros(NPERM, dtype=np.int64)
        for s in np.unique(strat):
            st = strat == s
            ns = int((st & m).sum())
            if ns == 0:
                continue
            good = int((st & lm).sum()); tot = int(st.sum())
            exp += ns * good / tot
            draws += rng.hypergeometric(good, tot - good, min(ns, tot), size=NPERM)
        return n, obs, exp, obs / exp, (1 + int((draws >= obs).sum())) / (NPERM + 1)

    order = ["fachal_strong", "fachal_ERpos", "fachal_ERneutral", "fachal_ERneg"]
    res = {s: matched(z[f"mask_{s}"]) for s in order}
    colr = {"fachal_strong": P.NAVY, "fachal_ERpos": LUMC, "fachal_ERneutral": NEUTRAL,
            "fachal_ERneg": BASC}

    fig = plt.figure(figsize=(PS.mm(170), PS.mm(56)))
    axL = fig.add_axes([0.065, 0.215, 0.410, 0.720])
    axR = fig.add_axes([0.700, 0.215, 0.180, 0.660])

    # ---- left: coverage against measured breadth, over the whole peak set ------------------------
    bs = np.arange(0, 24)
    cov = np.array([100 * (lm & (breadth == b)).sum() / max((breadth == b).sum(), 1) for b in bs])
    q1, q3 = np.percentile(breadth[strong], [25, 75])
    # THE BAND IS THE RISK PEAKS' OWN BREADTH RANGE AND CARRIES NO COVERAGE CLAIM. An earlier
    # version put each set's OBSERVED coverage as a marker on this curve, which reads as a
    # comparison and is not one: a set spans many breadths and its pooled coverage is not the
    # curve's value at its median. The comparison is the right-hand half, where the expectation is
    # matched stratum by stratum.
    axL.axvspan(q1, q3, color=P.NAVY, alpha=0.08, lw=0, zorder=1)
    axL.plot(bs, cov, "-", color=P.NAVY, lw=1.0, zorder=3, solid_capstyle="round")
    axL.plot(bs, cov, "o", ms=2.2, color=P.NAVY, mec="none", zorder=4)
    axL.axhline(100 * lm.mean(), color=P.GRAYLT, lw=0.4, ls="--", zorder=2)
    axL.set_xlim(-0.6, 23.6)
    axL.set_ylim(0, 14.4)
    axL.set_xticks([0, 4, 8, 12, 16, 20, 23])
    # THE AXIS LABEL IS SHORT ON PURPOSE. "peaks carrying a peak-to-gene link (%)" is 48 mm of type
    # against a 40 mm axis, so it overran the canvas at both ends and PS.bleed caught it.
    frame(axL, "measured accessibility breadth (cell types open, of 23)", "peaks linked (%)")
    # the key sits in the UPPER LEFT, which the curve leaves empty: it is at 0.02% at breadth 0 and
    # does not reach 9% until breadth 11
    stack(axL, [(f"all 627,812 peaks, {100*lm.mean():.2f}% overall", P.NAVY),
                (f"middle half of the {int(strong.sum())} strong-set risk peaks", P.GRAY)],
          x=0.035, top=0.96)

    # ---- right: observed against breadth-matched expectation, per set ----------------------------
    order = ["fachal_strong", "fachal_ERpos", "fachal_ERneutral", "fachal_ERneg"]
    ypos = np.arange(len(order))[::-1]
    for y, s in zip(ypos, order):
        n, obs, exp, fold, p = res[s]
        axR.plot([100 * exp / n, 100 * obs / n], [y, y], "-", color=P.GRAYLT, lw=0.9, zorder=2,
                 solid_capstyle="round")
        axR.plot(100 * exp / n, y, "o", ms=3.6, color="white", mec=P.GRAY, mew=0.9, zorder=3)
        axR.plot(100 * obs / n, y, "D", ms=3.4, color=colr[s], mec=P.INK, mew=0.18, zorder=4)
        # the value column sits OUTSIDE the data axis, so no label can ever sit on a marker
        axR.text(13.4, y, f"{fold:.2f}x, p {p:.3f}", fontsize=AXIS, color=P.INK, va="center",
                 ha="left", clip_on=False)
    axR.set_yticks(ypos)
    axR.set_yticklabels([f"{NICE[s].split(', ')[1]}, {res[s][0]:,} pk" for s in order],
                        fontsize=AXIS)
    axR.set_xlim(5.6, 12.8)
    axR.set_ylim(-0.7, len(order) - 0.3)
    axR.set_xticks([6, 9, 12])
    frame(axR, "peaks linked (%)", None)
    axR.tick_params(axis="y", length=0)
    axR.spines["left"].set_visible(False)
    # two words above the axis rather than a key inside it: the four rows span the full width and
    # there is no empty corner left
    pos = axR.get_position()
    fig.text(pos.x0, pos.y1 + 3.0 / PS.MM / fig.get_size_inches()[1], "breadth-matched",
             fontsize=AXIS, color=P.GRAY, va="baseline", ha="left")
    fig.text(pos.x1, pos.y1 + 3.0 / PS.MM / fig.get_size_inches()[1], "observed",
             fontsize=AXIS, color=P.INK, va="baseline", ha="right")

    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "S10d link coverage at risk elements")
    PS.save(fig, f"{outdir('d')}/S10d_link_coverage_at_risk_elements")
    print(f"      atlas-wide {int(lm.sum()):,} of {len(keys):,} peaks linked, {100*lm.mean():.2f}%; "
          f"breadth 1 {cov[1]:.2f}%, breadth 23 {cov[23]:.2f}%")
    for s in order:
        n, obs, exp, fold, p = res[s]
        print(f"      {s:18} {obs:>3} of {n:>5,} linked, {100*obs/n:5.2f}% against "
              f"{100*exp/n:5.2f}% breadth-matched, {fold:.2f}x, p {p:.4f}")


PANELS = {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d}

if __name__ == "__main__":
    want = [a for a in sys.argv[1:] if a in PANELS] or list(PANELS)
    for L in want:
        print(f"[{L}]")
        PANELS[L]()
