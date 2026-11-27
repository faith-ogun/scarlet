#!/usr/bin/env python3
"""Builds panels of Figure 7 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import collections
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

ROOT = "/path/to/scarlet"
L5 = f"{ROOT}/analysis/layer5_gwas"
L5O = f"{L5}/outputs/precision_v627812"
VDIR = f"{L5}/data"
A7 = f"{ROOT}/analysis/layer3_peak2gene/outputs/TableA7_enhancer_gene_confidence_tiers.csv"
CONS = f"{ROOT}/analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
TSS = f"{ROOT}/build/annotation_rna/outputs/gene_tss.csv"
PAN = f"{HERE}/panels"
CACHE = f"{HERE}/_cache"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

LUMC, BASC = P.SUBTYPE["Luminal"], P.SUBTYPE["Basal"]
IMMC, STRC = P.COMPARTMENT["Immune"], P.SUBTYPE["Luminal_TamR"]
LINE_MM = 2.9                      # the house key pitch, fixed in mm so panels cannot drift apart

# The twelve epithelial foregrounds of the lineage-matched design, exactly as
# `l5_locus_level_null.py` defines them. A luminal foreground is MATCHED against ER-positive
# variants and CROSSED against ER-negative, and a basal one the reverse, which is why each
# foreground contributes exactly one of each and why the permutation is paired.
LUM_FG = ["Layer1a | Luminal | opened", "Layer1a | Luminal_TamR | opened",
          "Layer1b | Luminal | opened", "Layer1b | Luminal_AR_high | opened",
          "Layer1b | Luminal_Proliferating | opened", "Layer1b | Luminal_TamR | opened",
          "Layer4b | Luminal | gained in tumour"]
BAS_FG = ["Layer1a | Basal | opened", "Layer1b | Basal_Myoepithelial | opened",
          "Layer1b | Basal_like_EMT | opened", "Layer1b | Normal_Myoepithelial | opened",
          "Layer4b | Normal_Myoepithelial | gained in tumour"]
LINEAGE = {k: "luminal" for k in LUM_FG}
LINEAGE.update({k: "basal" for k in BAS_FG})

# Compartment grouping for panel f's columns. Immune membership is `scarlet_palette.IMMUNE`'s own
# eleven states; the epithelial split is luminal-family against basal and myoepithelial, which is
# the axis every other Layer 5 result is stated on.
# THE COLUMN BLOCKS ARE NOW THE ATLAS'S FOUR COMPARTMENTS, IN `P.COMPARTMENT`, MEMBERSHIP COPIED
# FROM Figure1/panels/E/build_E_compartment_umaps.py. They used to be a bespoke LINEAGE split,
# luminal epithelial / basal-myoepithelial / immune / stromal, drawn in the SUBTYPE palette, and
# two things were wrong with that.
#
# 1. It disagreed with every other figure. Blue here meant "luminal epithelial"; in `P.COMPARTMENT`
#    blue means STROMAL and red means MALIGNANT EPITHELIAL. Nothing on the panel said which axis
#    was being grouped, so a reader coming from Figure 1 reads the wrong thing.
#    epithelial": because a bespoke call had been made that HER2 disease is luminal-lineage. Under
#    the compartments there is no such call to make. HER2_Epithelial is malignant epithelial, with
#    every Luminal state and Basal_like_EMT, and Basal_Myoepithelial and Normal_Myoepithelial are
#    normal epithelial, which is what they are in Figure 1.
#
# The luminal-versus-basal read survives as ORDER inside the malignant block, luminal states first
# and Basal_like_EMT last, and panels a, b and d carry the ER-to-lineage claim itself.
BLOCKS = [("malignant epithelial", P.COMPARTMENT["Malignant epithelial"],
           ["Luminal", "Luminal_AR_high", "Luminal_Proliferating", "Luminal_TamR",
            "HER2_Luminal", "HER2_Epithelial", "Basal_like_EMT"]),
          ("normal epithelial", P.COMPARTMENT["Normal epithelial"],
           ["Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"]),
          ("immune", P.COMPARTMENT["Immune"],
           ["B_cell", "CD4_T", "CD8_T", "Treg", "NK", "Plasma", "Macrophage", "Monocyte",
            "DC", "Mast"]),
          ("stromal", P.COMPARTMENT["Stromal"], ["Endothelial", "Stromal_CAF"])]
BLOCK_OF = {ct: (i, nm, col) for i, (nm, col, cts) in enumerate(BLOCKS) for ct in cts}
BAND_OF = {ct: col for nm, col, cts in BLOCKS for ct in cts}
SHORT = {"Luminal_AR_high": "Luminal AR-high", "Luminal_Proliferating": "Luminal prolif.",
         "Luminal_TamR": "Luminal TamR", "HER2_Luminal": "HER2 luminal",
         "HER2_Epithelial": "HER2 epithelial", "Basal_Myoepithelial": "Basal myoepi.",
         "Normal_Myoepithelial": "Normal myoepi.", "Basal_like_EMT": "Basal-like EMT",
         "B_cell": "B cell", "CD4_T": "CD4 T", "CD8_T": "CD8 T", "Stromal_CAF": "Stromal CAF"}


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def outdir(letter):
    d = os.environ.get("F7_OUT") or f"{PAN}/{letter}"   # 27 Nov 2026: final production override
    os.makedirs(d, exist_ok=True)
    return d


def frame(ax, xlab=None, ylab=None):
    if xlab:
        ax.set_xlabel(xlab, fontsize=LAB, labelpad=2)
    if ylab:
        ax.set_ylabel(ylab, fontsize=LAB, labelpad=2)
    ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.4)


def bare(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def stack(ax, entries, x=0.03, top=0.97, pitch_mm=LINE_MM, ha="left", va="top"):
    """A tight stacked series key inside an axes, (text, colour) top down, pitch fixed in mm."""
    h_mm = ax.get_position().height * ax.figure.get_size_inches()[1] * PS.MM
    step = pitch_mm / h_mm
    for k, (txt, col) in enumerate(entries):
        ax.text(x, top - k * step, txt, transform=ax.transAxes, fontsize=AXIS, color=col,
                ha=ha, va=va)


def rowkey(fig, entries, x0, y, gap_mm=2.6, right=False):
    """One key line across a figure. Widths come off the renderer, never from a guessed offset."""
    w_in = fig.get_size_inches()[0]
    wid = [PS.text_in(fig, t, AXIS)[0] / w_in for t, _ in entries]
    gap = gap_mm / PS.MM / w_in
    x = x0 - (sum(wid) + gap * (len(wid) - 1)) if right else x0
    for (txt, col), w in zip(entries, wid):
        fig.text(x, y, txt, fontsize=AXIS, color=col, va="baseline", ha="left")
        x += w + gap


def glyphkey(ax, entries, x=0.035, top=0.97, pitch_mm=LINE_MM):
    """A key whose glyph carries the marker convention, because 'filled against open' cannot be
    said in coloured words: in panel a the fill means matched-or-crossed and the colour means
    lineage, and two encodings need two channels in the key as well as in the data."""
    h_mm = ax.get_position().height * ax.figure.get_size_inches()[1] * PS.MM
    w_mm = ax.get_position().width * ax.figure.get_size_inches()[0] * PS.MM
    step = pitch_mm / h_mm
    for k, (txt, filled) in enumerate(entries):
        y = top - k * step
        ax.scatter([x + 1.1 / w_mm], [y], s=12, transform=ax.transAxes, zorder=6,
                   facecolor=P.INK if filled else "white", edgecolor=P.INK,
                   linewidths=0.3 if filled else 0.55)
        ax.text(x + 4.2 / w_mm, y, txt, transform=ax.transAxes, fontsize=AXIS, color=P.INK,
                ha="left", va="center")


def onesided(v):
    """One-sided quantities take the UPPER half of RdBu_r, per the house rule."""
    return plt.get_cmap("RdBu_r")(0.5 + 0.5 * float(np.clip(v, 0.0, 1.0)))


# =================================================================================================
# THE JOIN, BUILT ONCE AND CACHED.
#
# Three tables have to meet before any panel can be drawn: the 627,812-peak universe with its
# measured breadth, the Fachal credible causal variants, and the peak-to-gene map. The 128 MB
# consolidated annotation table is the slow one and everything taken from it is a few kilobytes,
# so it is parsed once into `_cache/`. Deleting the cache directory rebuilds it.
#
# TWO ASSERTIONS GUARD THE JOIN, and both reproduce a number the record already states. The ER
# sets must land in 186 and 84 peaks, which is what the released screen and both conservation
# tests report; and their 1-Mb windows must be 51 and 24, of which 42 and 22 touch a peak, which
# is what the Methods' locus-level paragraph records. If either drifts, the overlap has changed
# and every number in this figure is wrong.
# =================================================================================================
def peak_universe():
    keys = []
    for r in csv.DictReader(open(need(BREADTH))):
        keys.append((r["seqnames"], int(r["start"]), int(r["end"])))
    bychr = collections.defaultdict(list)
    for c, s, e in keys:
        bychr[c].append((s, e))
    for c in bychr:
        bychr[c].sort()
    st = {c: np.array([x[0] for x in v]) for c, v in bychr.items()}
    en = {c: np.array([x[1] for x in v]) for c, v in bychr.items()}
    return keys, st, en


def ccv_peaks(st, en, fn):
    """peak string -> set of rsids, for one variant BED. Peaks are disjoint and fixed width."""
    out = collections.defaultdict(set)
    nv = 0
    for line in open(need(f"{VDIR}/{fn}")):
        p = line.split()
        if len(p) < 4:
            continue
        c, s, rs = p[0], int(p[1]), p[3]
        nv += 1
        if c not in st:
            continue
        pos = s + 1   # 1-based variant position; peaks are 1-based closed [start, end]
        i = int(np.searchsorted(st[c], pos, side="right")) - 1
        if i >= 0 and pos <= en[c][i]:
            out[f"{c}:{int(st[c][i])}-{int(en[c][i])}"].add(rs)
    return out, nv


def load_links():
    links = collections.defaultdict(list)
    for r in csv.DictReader(open(need(A7))):
        links[r["peak"]].append(r)
    return links


def load_tss():
    t = collections.defaultdict(list)
    for r in csv.DictReader(open(need(TSS))):
        t[r["chr"]].append((int(r["tss"]), r["symbol"]))
    for c in t:
        t[c].sort()
    return t, {c: np.array([x[0] for x in v]) for c, v in t.items()}


def celltype_membership(want):
    """Which Layer1b one-versus-rest OPENED marker sets each wanted peak belongs to.

    Cached. `opened` only: a peak that is CLOSED in a cell type is not that cell type's element,
    and panel f is asking where the element is active, not where it is absent.
    """
    os.makedirs(CACHE, exist_ok=True)
    cf = f"{CACHE}/ccv_celltype_membership.json"
    if os.path.exists(cf):
        d = json.load(open(cf))
        if set(d.get("_peaks", [])) == set(want):
            return {k: set(v) for k, v in d.items() if k != "_peaks"}
    print("      parsing the 128 MB consolidated annotation table (cached after this) ...")
    out = collections.defaultdict(set)
    wantset = set(want)
    for r in csv.DictReader(open(need(CONS))):
        if r["layer"] != "Layer1b" or r["direction"] != "opened":
            continue
        k = f'{r["seqnames"]}:{r["start"]}-{r["end"]}'
        if k in wantset:
            out[k].add(r["group"])
    d = {k: sorted(v) for k, v in out.items()}
    d["_peaks"] = sorted(wantset)
    json.dump(d, open(cf, "w"))
    return {k: set(v) for k, v in d.items() if k != "_peaks"}


_DATA = {}


def data():
    if _DATA:
        return _DATA
    keys, st, en = peak_universe()
    assert len(keys) == 627812, f"peak universe is {len(keys)}, expected 627,812"
    H, NV = {}, {}
    for t in ("strong", "ERpos", "ERneg"):
        H[t], NV[t] = ccv_peaks(st, en, f"fachal_{t}.bed")
    assert len(H["ERpos"]) == 186 and len(H["ERneg"]) == 84, (
        f'ER sets land in {len(H["ERpos"])} and {len(H["ERneg"])} peaks, expected 186 and 84')
    print(f"      {NV['strong']:,} strong CCVs in {len(H['strong'])} peaks; "
          f"ER+ {NV['ERpos']:,} in {len(H['ERpos'])}, ER- {NV['ERneg']:,} in {len(H['ERneg'])}")
    links = load_links()
    tssd, tssp = load_tss()
    _DATA.update(keys=keys, st=st, en=en, H=H, NV=NV, links=links, tss=tssd, tssp=tssp)
    return _DATA


def er_of(peak, H):
    if peak in H["ERpos"]:
        return "ER+"
    if peak in H["ERneg"]:
        return "ER-"
    return "ER-neutral"


# =================================================================================================
# a  THE ER DIAGONAL IN ACCESSIBILITY
#
# Twenty-four cells: twelve epithelial foregrounds, each tested against ER-positive and against
# ER-negative credible causal variants, one of the two being MATCHED to its lineage and the other
# CROSSED. Drawn as observed against breadth-matched expected, because the aggregate ratio IS the
# slope of the two totals and a slope through the origin is the honest way to draw a ratio.
# =================================================================================================
def panel_a():
    print("  a  the ER diagonal in accessibility")
    rows = {(r["set"], r["trait"]): r
            for r in csv.DictReader(open(need(f"{L5O}/l5_measured_breadth_screen.csv")))}
    pts, agg = [], {"MATCHED": [0, 0.0], "CROSSED": [0, 0.0]}
    for k in LUM_FG + BAS_FG:
        for tr in ("fachal_ERpos", "fachal_ERneg"):
            r = rows[(k, tr)]
            role = ("MATCHED" if (LINEAGE[k], tr) in (("luminal", "fachal_ERpos"),
                                                      ("basal", "fachal_ERneg")) else "CROSSED")
            o, e = int(r["observed"]), float(r["exp_measured"])
            pts.append((e, o, role, LINEAGE[k], k))
            agg[role][0] += o
            agg[role][1] += e
    fm = agg["MATCHED"][0] / agg["MATCHED"][1]
    fc = agg["CROSSED"][0] / agg["CROSSED"][1]
    ratio = fm / fc
    assert abs(ratio - 2.0798) < 0.002, f"omnibus rebuilt at {ratio:.4f}, expected 2.080"
    print(f"      matched {agg['MATCHED'][0]} obs vs {agg['MATCHED'][1]:.2f} exp = {fm:.3f}x")
    print(f"      crossed {agg['CROSSED'][0]} obs vs {agg['CROSSED'][1]:.2f} exp = {fc:.3f}x")
    print(f"      ratio {ratio:.4f}x   (l5_locus_level_null.py prints 2.080x, exact p 0.0012)")

    W, Hh = 85.0, 62.0
    fig = plt.figure(figsize=(PS.mm(W), PS.mm(Hh)), dpi=200)
    ax = fig.add_axes([14.5 / W, 11.0 / Hh, 67.5 / W, 47.5 / Hh])
    xmax, ymax = 9.2, 15.4
    # Only the two aggregate slopes are drawn. A y = x line would sit on top of the crossed slope,
    # because crossed IS 1.08-fold and therefore essentially at expectation, and two lines one pixel
    # apart read as a rendering fault rather than as the result. The legend says 1.08.
    ax.plot([0, xmax], [0, fm * xmax], color=P.INK, lw=0.7, zorder=2)
    ax.plot([0, xmax], [0, fc * xmax], color=P.GRAY, lw=0.7, ls=(0, (3, 1.5)), zorder=2)
    for e, o, role, lin, k in pts:
        col = LUMC if lin == "luminal" else BASC
        if role == "MATCHED":
            ax.scatter([e], [o], s=15, facecolor=col, edgecolor=P.INK, linewidths=0.3, zorder=4)
        else:
            ax.scatter([e], [o], s=13, facecolor="white", edgecolor=col, linewidths=0.55, zorder=3)
    ax.set_xlim(0, xmax); ax.set_ylim(0, ymax)
    ax.set_xticks([0, 2, 4, 6, 8]); ax.set_yticks([0, 5, 10, 15])
    frame(ax, "regions expected to carry a variant", "regions observed")
    # BOTH KEYS GO INSIDE THE AXES ON THE RIGHT. The lineage key was a figure-level row UNDER the
    # The lower right of this panel is empty: every point sits above the crossed line, so nothing
    # reaches the bottom right corner.
    glyphkey(ax, [("matched to lineage", True), ("crossed", False)], x=0.035, top=0.955)
    stack(ax, [("luminal foreground", LUMC), ("basal foreground", BASC)],
          x=0.985, top=0.17, ha="right")
    ok = PS.save(fig, f"{outdir('a')}/F7a_er_diagonal_accessibility")
    PS.audit(fig, {"axis": AXIS, "label": LAB}, "a")
    return ok


# =================================================================================================
# b  THE NARROWING, PER RISK LOCUS
#
# One line per 1-Mb fine-mapping window that has a credible causal variant inside an accessible
# peak: on the left every gene whose TSS lies within 500 kb of the window's variant span, on the
# right the genes the peak-to-gene map actually reaches from those peaks. A slopegraph and not a
# funnel, because Figure S3b is already a funnel and because the interesting quantity here is the
# spread across loci, not a total. The loci that end at zero are the honest cost and are drawn.
#
# The ER diagonal in measured 3D contact is a section 9 result and section 9's figure is Figure 6;
# it is now Figure 6 panel g. The consequence to carry: panel a's claim and that panel are now in
# two different figures, so **panel a's legend must cross-reference Figure 6g by name**, or the
# two-assay corroboration is lost to a reader who does not hold both figures at once.
# =================================================================================================
_BLOCKS = None


def _locus_key(c, pos):
    """The figure's one definition of a locus: the approximately independent LD block.

    BOTH panel b and panel d use this. They used a fixed 1 Mb grid, which is a proxy: Fachal's own
    region is 1 Mb CENTRED on the lead and merged where overlapping, so a fixed grid splits some
    single signals across two bins. Panel d's leave-one-out is the one that actually depends on
    the unit, because it is an independence correction, but a figure cannot use two different
    definitions of "locus" in two panels without misleading a reader, so both moved together.
    """
    global _BLOCKS
    if _BLOCKS is None:
        _BLOCKS = collections.defaultdict(list)
        for line in open(need(f"{VDIR}/ldblocks/deCODE_EUR_LD_blocks_GRCh38.bed")):
            ch, a, b = line.split()[:3]
            _BLOCKS[ch].append((int(a), int(b)))
        for ch in _BLOCKS:
            _BLOCKS[ch].sort()
        n = sum(len(v) for v in _BLOCKS.values())
        assert n == 1361, f"expected 1,361 autosomal EUR LD blocks, read {n}"
    for a, b in _BLOCKS.get(c, []):
        if a <= pos < b:
            return (c, a)
    return (c, pos // 1_000_000 * 1_000_000)      # outside every block, its own unit


def _locus_table():
    d = data()
    H, links, tss, tssp = d["H"], d["links"], d["tss"], d["tssp"]
    per = collections.defaultdict(lambda: {"pos": [], "pk": set()})
    for line in open(need(f"{VDIR}/fachal_strong.bed")):
        p = line.split()
        if len(p) < 4:
            continue
        c, s = p[0], int(p[1])
        per[_locus_key(c, s)]["pos"].append(s)
    for pk in H["strong"]:
        c, rest = pk.split(":")
        a = int(rest.split("-")[0])
        per[_locus_key(c, a)]["pk"].add(pk)
    out = []
    for L, v in per.items():
        if not v["pk"]:
            continue
        c = L[0]
        lo, hi = min(v["pos"]), max(v["pos"])
        arr = tssp.get(c, np.array([]))
        i = int(np.searchsorted(arr, lo - 500_000)); j = int(np.searchsorted(arr, hi + 500_000))
        win = {tss[c][k][1] for k in range(i, j)}
        nom = set()
        for pk in v["pk"]:
            for r in links.get(pk, []):
                nom.add(r["linked_gene"])
        out.append(dict(locus=f"{c}:{L[1] / 1e6:.1f}Mb", nwin=len(win), nnom=len(nom),
                        win=win, nom=nom, npk=len(v["pk"]), nccv=len(v["pos"])))
    out.sort(key=lambda r: -r["nwin"])
    return out


def panel_b():
    """A SLOPEGRAPH OF 155 LINES ASKS A READER TO TRACE LINES AND THEY CANNOT. the author's verdict was
    that it is impossible to read, and she is right: the only things that carried were the two
    aggregate means, and 155 individual paths were drawn over them.

    The distribution is the readable form and it is also the more honest one, because the headline
    is not the narrowing, it is HOW OFTEN THERE IS NO NARROWING AT ALL. 72 of 113 loci nominate
    nothing. Twenty-seven nominate exactly one. Drawing that as counts puts the failure first,
    where a slopegraph buried it in grey lines running to zero.
    (The 85 of 129 and the thirty written here until 1 October 2026 predated the locus unit moving
    to LD blocks; the panel was always computing the current numbers, only this
    docstring was stale.)
    """
    print("  b  what the map returns per locus")
    d = data()
    tab = _locus_table()
    # the two locus counts the Methods records, asserted rather than trusted
    for t, want_tot, want_pk in (("ERpos", 51, 42), ("ERneg", 24, 22)):
        tot, touched = set(), set()
        for line in open(need(f"{VDIR}/fachal_{t}.bed")):
            pp = line.split()
            if len(pp) < 4:
                continue
            tot.add((pp[0], int(pp[1]) // 1_000_000))
        for pk in d["H"][t]:
            c_, rest = pk.split(":")
            touched.add((c_, int(rest.split("-")[0]) // 1_000_000))
        assert (len(tot), len(touched)) == (want_tot, want_pk), (
            f"{t}: {len(tot)} windows, {len(touched)} touching a peak; "
            f"the Methods records {want_tot} and {want_pk}")

    nn = np.array([r["nnom"] for r in tab])
    nw = np.array([r["nwin"] for r in tab])
    bins = [(0, "none"), (1, "1"), (2, "2"), (3, "3"), (4, "4 or more")]
    cnt = [int((nn == 0).sum()), int((nn == 1).sum()), int((nn == 2).sum()),
           int((nn == 3).sum()), int((nn >= 4).sum())]
    assert sum(cnt) == len(tab)
    nom = nn > 0

    # 27 Nov 2026: F7B_W_MM / F7B_H_MM replot as a strip for the supplement; unset, 85 x 62 mm
    W_MM, Hh = float(os.environ.get("F7B_W_MM", 85.0)), float(os.environ.get("F7B_H_MM", 62.0))
    fig = plt.figure(figsize=(PS.mm(W_MM), PS.mm(Hh)))
    lab = [b[1] for b in bins]
    Lm = PS.widest(fig, lab, AXIS) * 25.4 + 5.5   # tick labels AND the rotated axis label
    ax = fig.add_axes([(Lm + 1.0) / W_MM, 11.5 / Hh,
                       (W_MM - Lm - 4.5) / W_MM, (Hh - 21.0) / Hh])
    y = np.arange(len(bins))
    col = [P.GRAYLT] + [LUMC] * (len(bins) - 1)
    ax.barh(y, cnt, height=0.66, color=col, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=AXIS)
    ax.invert_yaxis(); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, max(cnt) * 1.30)
    ax.set_ylim(len(bins) - 0.35, -0.65)     # half a bar of air top and bottom
    for k, v in enumerate(cnt):
        ax.text(v + max(cnt) * 0.025, k, f"{v}", va="center", ha="left", fontsize=AXIS,
                color=P.INK)
    frame(ax, xlab="risk loci", ylab="candidate target genes")

    # NO EXPLANATORY PARAGRAPH ON THE PANEL. Both notes that used to sit here are readable off the
    # bars: "44 of 129 reach a gene" is just 129 minus the 85 in the none row, and the median
    # window size is background a reader needs once, in the legend, not on the artwork. A figure
    # that needs a paragraph inside it to be understood is the wrong figure.

    print(f"      {len(tab)} loci; {cnt[0]} nominate nothing, {cnt[1]} nominate one, "
          f"{int(nom.sum())} nominate at least one")
    print(f"      window median {np.median(nw):.0f} genes overall, {np.median(nw[nom]):.0f} among "
          f"the loci that nominate; max nominated {int(nn.max())}")
    ok = PS.save(fig, f"{outdir('b')}/F7b_locus_narrowing")
    PS.audit(fig, {"axis": AXIS, "label": LAB}, "b")
    return ok


# =================================================================================================
# c  THE WORKED LOCUS, 16q23.2
#
# NOT CCND1: that element is Figure 6h and 6i and is not redrawn. This is the opposite case. At
# CCND1 the correlation map cannot arbitrate, its own strongest link being LTO1, and only measured
# contact separates the two. Here three independent credible-causal-variant elements each reach
# CDYL2, it is the only gene any of them reaches more than once, two of those three links are the
# ONLY tier-1 links anywhere in the shortlist, and the nearest-gene call at all five peaks here is
# LINC01227, a lincRNA.
#
# TWO AXES, because one cannot hold both scales. The 14 variants sit in 8.3 kb and CDYL2's TSS is
# 190 kb away, so the upper axes is the 350 kb reach and the lower one is the 8.3 kb neighbourhood.
# =================================================================================================
LOCUS = dict(chrom="chr16", lo=80_500_000, hi=80_860_000, zlo=80_608_000, zhi=80_620_000)


def panel_c():
    """PANEL c IS BUILT BY `build_F7c_cdyl2_tracks.py`, NOT HERE. The version that lived in this
    file had arcs and a schematic gene row and nothing else, and it looked nothing like the browser
    views this project already builds. It is rebuilt on Figure 6i's machinery, which solves the
    band geometry, the type scaling, the gene-row packing and the per-subtype coverage. Running
    `build_F7_risk_to_genes.py c` used to overwrite the good panel with the old one, so it raises
    instead."""
    raise SystemExit(
        "panel c is built by writing/figures/Figure7/build_F7c_cdyl2_tracks.py, on Figure 6i's\n"
        "browser-view machinery. Run that instead; this entry point only exists to stop the old\n"
        "schematic overwriting it.")


# =================================================================================================
# d  LEAVE ONE RISK SIGNAL OUT, ALL 60 OF THEM
#
# Credible causal variants are not independent draws: 1,236 ER-positive variants come from 51
# distinct 1-Mb windows and 646 ER-negative from 24, of which 42 and 22 contain a credible causal variant
# that itself falls inside a peak, so the
# effective sample size is of order 64 signals and not 1,882 variants. SCARLET has already killed
# one of its own legs on exactly this argument, so the same standard applies here.
#
# THE NUMBERS DRAWN ARE THE MEASURED-BREADTH ONES, because P72 closed the manuscript onto that
# null. The Methods' locus-level paragraph leads with the DAR-set-membership proxy, where the
# two-locus drop is 0.1230; on the null the manuscript actually quotes it is 0.0322. Both belong
# in the legend and only the quoted one is drawn.
# =================================================================================================
def panel_d():
    print("  d  leave-one-locus-out over all 60 LD-block loci")
    rows = list(csv.DictReader(open(need(f"{L5O}/l5_locus_level_null.csv"))))
    rows.sort(key=lambda r: -float(r["p"]))
    p = np.array([float(r["p"]) for r in rows])
    # THE UNIT IS THE LD BLOCK NOW, NOT THE 1 Mb WINDOW, so this is 60 rather than 64. The window
    # was a proxy and it was mildly anti-conservative: Fachal's own region is 1 Mb centred on the
    # lead and merged where overlapping, so a fixed 1 Mb grid splits some single signals in two.
    # The result does not move, which is the point of recording the change: 0 of 60 above 0.05,
    # and the worst two together still 1.631x at p 0.0322. The released window run is kept beside
    # it as l5_locus_level_null_1mb.csv.
    assert len(rows) == 60, f"{len(rows)} loci in the leave-one-out table, expected 60"
    head, two = 0.0012, 0.0322          # l5_locus_level_null.py, re-run 30 September 2026
    print(f"      {len(rows)} single-locus drops, worst {rows[0]['locus']} at p {p[0]:.4f}, "
          f"best {rows[-1]['locus']} at p {p[-1]:.5f}")
    print(f"      {(p > 0.05).sum()} of {len(p)} lose nominal significance; "
          f"headline p {head}, worst two together p {two}")

    # AT 85 mm THIS IS A DIFFERENT PANEL, NOT A SCALED ONE. Sixty-five points across a 66 mm plot
    # area sit 1 mm apart, which is less than the marker diameter at the old size, so the markers
    # shrink and lose their outline weight. Seven x ticks became four, because "1 11 21 31 41 51
    # 61" cannot be set at 7 pt in 66 mm without the labels touching. The three named loci keep
    # their leader lines but drop to one column at the left, where the curve has already fallen
    # away, instead of stepping down the middle of the panel.
    W, Hh = 85.0, 52.0
    fig = plt.figure(figsize=(PS.mm(W), PS.mm(Hh)), dpi=200)
    ax = fig.add_axes([13.0 / W, 14.0 / Hh, 68.5 / W, 34.0 / Hh])
    x = np.arange(len(p))
    ax.axhline(0.05, color=P.GRAY, lw=0.5, ls=(0, (3, 1.6)), zorder=1)
    ax.axhline(head, color=P.INK, lw=0.5, zorder=1)
    nomloci = {r["locus"] for r in _locus_table() if r["nnom"]}
    for xi, r in zip(x, rows):
        isnom = r["locus"] in nomloci
        ax.scatter([xi], [float(r["p"])], s=4.2,
                   facecolor=LUMC if isnom else "white", edgecolor=LUMC if isnom else P.GRAY,
                   linewidths=0.32, zorder=4)
    ax.scatter([-7.0], [two], s=15, marker="D", facecolor=P.RED, edgecolor=P.INK,
               linewidths=0.3, zorder=5)
    for i, ly in ((0, 0.0330), (1, 0.0180), (2, 0.0098)):
        ax.annotate(rows[i]["locus"], (x[i], p[i]), xytext=(6.0, ly), textcoords="data",
                    fontsize=AXIS, color=P.INK, ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.3, color=P.GRAYLT,
                                    shrinkA=1.0, shrinkB=1.5))
    ax.set_yscale("log")
    ax.set_ylim(1.4e-4, 0.34); ax.set_xlim(-10.5, len(p) + 1.5)
    ax.set_yticks([1e-3, 1e-2, 1e-1]); ax.set_yticklabels(["0.001", "0.01", "0.1"])
    ax.set_xticks([-7.0, 0, 20, 40])
    ax.set_xticklabels(["worst\ntwo", "1", "21", "41"])
    frame(ax, "risk signal removed", "exact p of the omnibus")
    stack(ax, [("locus nominates a gene", LUMC), ("does not", P.GRAY)],
          x=0.985, top=0.97, ha="right")
    ok = PS.save(fig, f"{outdir('d')}/F7d_leave_one_locus_out")
    PS.audit(fig, {"axis": AXIS, "label": LAB}, "d")
    return ok


# =================================================================================================
# f  THE SHORTLIST
#
# Every candidate target gene reached from a credible-causal-variant element that carries at least
# one independent support, against the cell types whose open chromatin the element belongs to.
#
# WHY THIS IS NOT CIRCULAR, and the legend has to say so. The column is where the ELEMENT is open;
# the row is a gene the correlation map reaches from it. Nothing ties a gene's known lineage to
# the cell type of its element, so the correspondences that appear are a check rather than a
# construction: LYL1 and LGMN, haematopoietic genes, land in immune columns; CASP8 in lymphoid;
# TOX3, CCND1, MUC1 and GRHL2 in luminal; LGR6 and LINC01376, both reached from ER-negative
# variants, in the basal and myoepithelial block.
# =================================================================================================
def _shortlist():
    d = data()
    H, links = d["H"], d["links"]
    linked = sorted(pk for pk in H["strong"] if pk in links)
    mem = celltype_membership(linked)
    g = collections.defaultdict(lambda: {"sup": 0, "tier": "T4", "ct": set(), "er": set(),
                                         "pk": set(), "r": 0.0})
    nall = 0
    for pk in linked:
        er = er_of(pk, H)
        for r in links[pk]:
            nall += 1
            if int(r["n_independent_supports"]) < 1:
                continue
            e = g[r["linked_gene"]]
            e["sup"] = max(e["sup"], int(r["n_independent_supports"]))
            e["tier"] = min(e["tier"], r["confidence_tier"])
            e["ct"] |= mem.get(pk, set())
            e["er"].add(er)
            e["pk"].add(pk)
            e["r"] = max(e["r"], float(r["correlation"]))
    return g, len(linked), nall


def panel_f():
    print("  f  the shortlist")
    g, nlinked, nall = _shortlist()
    cols = [ct for _, _, cts in BLOCKS for ct in cts if any(ct in v["ct"] for v in g.values())]
    order = {ct: i for i, ct in enumerate(cols)}

    def rank(item):
        name, v = item
        if not v["ct"]:
            return (9, 0, 0, name)
        dom = min(BLOCK_OF[c][0] for c in v["ct"])
        return (dom, int(v["tier"][1:]), -v["sup"], name)

    rows = sorted(g.items(), key=rank)
    filled = sum(len(v["ct"]) for _, v in rows)
    print(f"      {nlinked} credible-causal-variant elements carry {nall} gene nominations; "
          f"{len(rows)} genes have >= 1 independent support")
    print(f"      matrix {len(rows)} genes x {len(cols)} cell types, {filled} filled "
          f"({100 * filled / (len(rows) * len(cols)):.1f}%); "
          f"{sum(1 for _, v in rows if not v['ct'])} genes are in no cell-type marker set")

    # transposed earlier the same day to make it wider than tall; she preferred the original and
    # said so, and she is the one who lays the figure out. Genes are ROWS again and cell types are
    # columns, at 170 x 173 mm. The transposed build is in `_superseded/` with a WHY, so the
    # geometry is recoverable if the question is ever reopened rather than having to be rederived.
    W = 170.0
    KEYW = 34.0                    # the key column on the right
    CELL, RH = 4.35, 3.30
    LEFT, GAP, EV = 26.0, 3.2, 4.35
    ERW = 2.2                      # the ER status strip, left of the grid
    top_mm, bot_mm = 33.0, 5.0     # the bands are at the TOP now, so the foot is just margin
    Hh = top_mm + RH * len(rows) + bot_mm
    fig = plt.figure(figsize=(PS.mm(W), PS.mm(Hh)), dpi=200)
    gridw = CELL * len(cols)
    evw = EV * 2
    ax = fig.add_axes([LEFT / W, bot_mm / Hh, gridw / W, (RH * len(rows)) / Hh])
    ev = fig.add_axes([(LEFT + gridw + GAP) / W, bot_mm / Hh, evw / W, (RH * len(rows)) / Hh])
    erb = fig.add_axes([(LEFT - ERW - 0.7) / W, bot_mm / Hh, ERW / W, (RH * len(rows)) / Hh])
    bare(ax); bare(ev); bare(erb)
    ax.set_xlim(0, len(cols)); ax.set_ylim(0, len(rows))
    ev.set_xlim(0, 2); ev.set_ylim(0, len(rows))
    erb.set_xlim(0, 1); erb.set_ylim(0, len(rows))

    ERCOL = {"ER+": LUMC, "ER-": BASC, "ER-neutral": P.INK}
    for i, (name, v) in enumerate(rows):
        y = len(rows) - 1 - i
        for j, ct in enumerate(cols):
            on = ct in v["ct"]
            ax.add_patch(plt.Rectangle((j, y), 1, 1, facecolor=BAND_OF[ct] if on else "white",
                                       edgecolor=P.INK, linewidth=0.18, zorder=2))
        tv = {"T1": 1.0, "T2": 0.72, "T3": 0.44, "T4": 0.18}[v["tier"]]
        ev.add_patch(plt.Rectangle((0, y), 1, 1, facecolor=onesided(tv), edgecolor=P.INK,
                                   linewidth=0.18, zorder=2))
        ev.add_patch(plt.Rectangle((1, y), 1, 1, facecolor=onesided(0.30 + 0.35 * v["sup"]),
                                   edgecolor=P.INK, linewidth=0.18, zorder=2))
        ercol = ERCOL[sorted(v["er"])[0]] if len(v["er"]) == 1 else P.INK
        erb.add_patch(plt.Rectangle((0, y), 1, 1, facecolor=ercol, edgecolor=P.INK,
                                    linewidth=0.18, zorder=2))
        fig.text((LEFT - ERW - 2.1) / W, (bot_mm + (y + 0.5) * RH) / Hh, name, fontsize=AXIS,
                 color=P.INK, ha="right", va="center")
    # THE LABELS START ABOVE THE BAND, NOT INSIDE IT. The band occupies +0.5 to +2.2 mm above the
    # grid and the labels used to start at +0.9, so every column name bit into its own band.
    for j, ct in enumerate(cols):
        fig.text((LEFT + (j + 0.5) * CELL) / W, (bot_mm + RH * len(rows) + 2.9) / Hh,
                 SHORT.get(ct, ct), fontsize=AXIS, color=P.INK, rotation=90,
                 ha="center", va="bottom")
    for j, t in enumerate(["confidence tier", "support axes met"]):   # 27 Nov 2026 wording
        fig.text((LEFT + gridw + GAP + (j + 0.5) * EV) / W, (bot_mm + RH * len(rows) + 2.9) / Hh,
                 t, fontsize=AXIS, color=P.INK, rotation=90, ha="center", va="bottom")
    # THE COMPARTMENT BANDS SIT DIRECTLY UNDER THE COLUMN LABELS, not at the foot of the panel.
    # A band 41 rows away from the names it groups is a band the reader has to hold in their head;
    # against the labels it is read once and never again.
    x = 0
    for nm, col, cts in BLOCKS:
        k = sum(1 for c in cts if c in order)
        if not k:
            continue
        x0, x1 = (LEFT + x * CELL) / W, (LEFT + (x + k) * CELL) / W
        fig.add_artist(plt.Rectangle((x0, (bot_mm + RH * len(rows) + 0.5) / Hh), x1 - x0, 1.7 / Hh,
                                     facecolor=col, edgecolor="none",
                                     transform=fig.transFigure, figure=fig, zorder=3))
        x += k
    # THE ER KEY MOVES TO THE LEFT, under the gene names it describes. At the bottom of the figure
    # it sat beside the column bands and read as if it labelled the cell types, which is what it
    # so the other two read as bare categories; the phrase is the key's own stem now.
    kx = LEFT + gridw + GAP + evw + 3.0
    ky = bot_mm + RH * len(rows) - 2.0
    entries = [("gene reached from a", None)]
    entries += [("ER-positive element", LUMC), ("ER-neutral element", P.INK),
                ("ER-negative element", BASC), ("", None)]
    entries += [(nm, col) for nm, col, cts in BLOCKS if any(c in order for c in cts)]
    # 27 Nov 2026: the two right-hand columns get a key. The tier rule and the three axes are those
    # of analysis/layer3_peak2gene/scripts/a7_confidence_tiers.py; only T1 to T3 can appear here,
    # because a gene enters the shortlist only with at least one axis met.
    tiers_here = sorted({v["tier"] for v in g.values()})
    TRULE = {"T1": "T1  C plus E or N", "T2": "T2  C alone, or E and N", "T3": "T3  E or N alone"}
    entries += [("", None), ("confidence tier", None)]
    entries += [(TRULE[t], onesided({"T1": 1.0, "T2": 0.72, "T3": 0.44}[t])) for t in tiers_here]
    sups = sorted({v["sup"] for v in g.values()})
    entries += [("", None), ("support axes met, of 3", None)]
    entries += [(f"{s_}", onesided(0.30 + 0.35 * s_)) for s_ in sups]
    entries += [("", None), ("C  CRISPRi hit", None), ("E  GTEx breast eGene", None),
                ("N  nearest gene agrees", None)]
    for k_, (txt, col) in enumerate(entries):
        if not txt:
            continue
        yk = (ky - k_ * LINE_MM * 1.22) / Hh
        if col is None:
            fig.text(kx / W, yk, txt, fontsize=AXIS, color=P.INK, ha="left", va="center")
            continue
        fig.add_artist(plt.Rectangle((kx / W, yk - 0.9 / Hh), 1.9 / W, 1.9 / Hh, facecolor=col,
                                     edgecolor=P.INK, linewidth=0.18, transform=fig.transFigure,
                                     figure=fig, zorder=3))
        fig.text((kx + 2.8) / W, yk, txt, fontsize=AXIS, color=P.INK, ha="left", va="center")
    ok = PS.save(fig, f"{outdir('f')}/F7f_candidate_gene_shortlist")
    PS.audit(fig, {"axis": AXIS, "label": LAB}, "f")
    return ok



# =================================================================================================
# e  THE SHORTLIST AGAINST FACHAL'S OWN 191, WHICH IS THE ONLY EXTERNAL GENE CALL THAT EXISTS
#
# form is Gao et al. 2026's Fig. 7e, a fully / partially / discordant readout against the gene the
# original study nominated, which this figure had REJECTED on the ground that no such published
# call was on disk. It is now, so the rejection no longer holds.
#
# WHY THIS IS A REAL CHECK AND NOT A RESTATEMENT. Fachal's INQUISIT scores coding annotation,
# promoter overlap, published eQTL and chromatin interaction. SCARLET goes from the same credible
# causal variants to a gene through cell-type-resolved accessibility and a correlation-based
# peak-to-gene map. The two share no machinery, so agreement is not built in.
#
# FOUR BARS, NOT THREE, AND THE FOURTH IS THE HONEST ONE. Gao's panel has three. SCARLET needs a
# fourth, because at 17 of its 41 nominating loci Fachal nominates nothing at all, so there is
# nothing to agree or disagree with. Scoring those as discordant would be wrong against SCARLET
# and dropping them silently would be wrong in its favour, so they are drawn and the three scored
# categories sum to 24 rather than to 41.
#
# THE RIGHT HALF IS THE STATISTIC, because the left half alone cannot carry a claim. A locus
# concordance count has no null: both lists are drawn from genes near the same gene-dense regions
# and would overlap somewhat whatever either pipeline did. The null holds fixed which loci SCARLET
# reaches and how many genes it nominates at each, and redraws them from the other genes within
# 500 kb of that locus's variant span. 19 of the 41 supported genes are Fachal's against a null
# mean of 7.48, and no draw of 10,000 reached 19.
# =================================================================================================
def panel_e():
    print("  e  the shortlist against Fachal's own 191")
    per = list(csv.DictReader(open(need(f"{L5}/outputs/p124_fachal_target_gene_overlap_per_locus.csv"))))
    summ = {r["foreground"]: r for r in
            csv.DictReader(open(need(f"{L5}/outputs/p124_fachal_target_gene_overlap.csv")))}
    nullrows = [r for r in csv.DictReader(open(need(f"{L5}/outputs/p124_fachal_target_gene_overlap_null.csv")))
                if r["foreground"] == "independent support"]
    null = np.array([int(r["n_in_fachal"]) for r in nullrows])

    order = ["full", "partial", "discordant", "not assessable"]
    cnt = [sum(1 for r in per if r["concordance"] == c) for c in order]
    assert sum(cnt) == len(per) == 41, f"{sum(cnt)} loci, expected 41"
    scored = sum(cnt[:3])
    assert scored == 24, f"{scored} assessable loci, expected 24"

    sup = summ["independent support"]
    obs, nullmean = int(sup["observed_in_fachal"]), float(sup["null_mean"])
    assert (int(sup["n_genes"]), obs) == (41, 19), "the supported foreground moved; check the supported-gene table"
    assert (null >= obs).sum() == 0, "a null draw reached the observed; the p is no longer 1e-4"

    print(f"      loci: full {cnt[0]}, partial {cnt[1]}, discordant {cnt[2]}, "
          f"not assessable {cnt[3]}; {scored} of {len(per)} scorable, "
          f"{cnt[0] + cnt[1]} of {scored} agree ({100 * (cnt[0] + cnt[1]) / scored:.0f}%)")
    print(f"      genes: {obs} of {sup['n_genes']} in Fachal's 191, null mean {nullmean:.2f}, "
          f"fold {sup['fold']}, p {sup['perm_p']}")

    # and the two halves sat side by side; at 85 they stack, which is what lets each keep a full
    # 85 mm of width rather than 38 mm each.
    W_MM, Hh = 85.0, 72.0
    fig = plt.figure(figsize=(PS.mm(W_MM), PS.mm(Hh)), dpi=200)

    # ---- top: the four locus categories ------------------------------------------------------
    labs = ["fully concordant", "partially concordant", "discordant", "Fachal nominates none"]
    Lm = PS.widest(fig, labs, AXIS) * 25.4 + 2.0
    axT = fig.add_axes([(Lm + 1.5) / W_MM, 42.5 / Hh, (W_MM - Lm - 5.5) / W_MM, 25.0 / Hh])
    y = np.arange(4)
    col = [P.RED, "#E4899A", P.GRAY, P.GRAYLT]
    axT.barh(y, cnt, height=0.64, color=col, zorder=3)
    axT.set_yticks(y); axT.set_yticklabels(labs, fontsize=AXIS)
    axT.invert_yaxis(); axT.tick_params(axis="y", length=0)
    axT.set_xlim(0, max(cnt) * 1.30); axT.set_ylim(3.4, -0.6)
    for k, v in enumerate(cnt):
        axT.text(v + max(cnt) * 0.03, k, str(v), va="center", ha="left",
                 fontsize=AXIS, color=P.INK)
    frame(axT, xlab="risk loci")

    # ---- bottom: the gene-level null, which is what carries the claim -------------------------
    axB = fig.add_axes([(Lm + 1.5) / W_MM, 9.0 / Hh, (W_MM - Lm - 5.5) / W_MM, 21.0 / Hh])
    lo, hi = int(null.min()), max(int(null.max()), obs) + 1
    bins = np.arange(lo - 0.5, hi + 1.5, 1.0)
    axB.hist(null, bins=bins, color=P.GRAYLT, zorder=2)
    axB.axvline(obs, color=P.RED, lw=1.1, zorder=4)
    axB.set_xticks([t for t in range(lo, obs + 1, 5)] + [obs])
    axB.set_xlim(lo - 0.8, obs + 1.4)
    top = axB.get_ylim()[1]
    axB.text(obs - 0.8, top * 0.97, f"observed {obs}", fontsize=AXIS, color=P.RED,
             ha="right", va="top")
    axB.text(obs - 0.8, top * 0.97 - top * 0.145, f"null mean {nullmean:.1f}", fontsize=AXIS,
             color=P.GRAY, ha="right", va="top")
    frame(axB, xlab="supported genes also called by Fachal", ylab="draws")

    ok = PS.save(fig, f"{outdir('e')}/F7e_fachal_concordance")
    PS.audit(fig, {"axis": AXIS, "label": LAB}, "e")
    return ok


PANELS = {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d, "e": panel_f,
          "f": panel_e}

if __name__ == "__main__":
    want = [a for a in sys.argv[1:] if a in PANELS] or list(PANELS)
    bad = [a for a in sys.argv[1:] if a not in PANELS]
    if bad:
        sys.exit(f"unknown panel(s) {bad}; choose from {sorted(PANELS)}")
    for L in want:
        PANELS[L]()
