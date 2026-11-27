#!/usr/bin/env python3
"""Builds panels of Figure S10 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import ast
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

ROOT = "/path/to/scarlet"
L3 = f"{ROOT}/analysis/layer3_peak2gene/outputs"
PAN = f"{HERE}/panels"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

# Figure 6 panel b's encoding, reused so the two figures agree: the peak-to-gene link is RED and the
# nearest-gene baseline is INK. `Figure6/build_F6_links_and_contact.py` lines 192-204.
C_LINK, C_NEAR = P.RED, P.INK
# Figure 1's FOUR-WAY compartment split, copied from `build_figure1_v2.py` lines 15-24, so a cell
# type cannot be one compartment in Figure 1 and another here. Panel d draws one label from the
# malignant epithelial compartment and one from the stromal compartment and takes their colours
# from the locked COMPARTMENT map rather than inventing a pair.
MALIG = ["Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR", "Basal_like_EMT",
         "HER2_Epithelial", "HER2_Luminal"]
NORMEPI = ["Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"]
IMMUNE = ["CD4_T", "CD8_T", "Treg", "NK", "B_cell", "Plasma", "DC", "Mast", "Cycling_T",
          "Monocyte", "Macrophage"]
STROMAL = ["Stromal_CAF", "Endothelial"]


def compartment(ct):
    if ct in MALIG: return "Malignant epithelial"
    if ct in NORMEPI: return "Normal epithelial"
    if ct in IMMUNE: return "Immune"
    if ct in STROMAL: return "Stromal"
    raise KeyError(f"{ct} is in no compartment; the Figure 1 maps have drifted")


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


def axes_mm(fig, W, H, x, y, w, h):
    """An explicit axes placed in MILLIMETRES from the bottom-left. Never plt.subplots."""
    return fig.add_axes([PS.mm(x) / fig.get_size_inches()[0], PS.mm(y) / fig.get_size_inches()[1],
                         PS.mm(w) / fig.get_size_inches()[0], PS.mm(h) / fig.get_size_inches()[1]])


def keydot(ax, x, y, colour, text, marker="o", ms=3.4, mfc=None, weight="normal"):
    """One key entry in AXES fraction, mark then name. Keys sit inside the plotting area, tight
    and sitting on a curve, so nothing here is a matplotlib legend box."""
    ax.plot([x], [y], transform=ax.transAxes, marker=marker, markersize=ms, linestyle="none",
            markerfacecolor=colour if mfc is None else mfc, markeredgecolor=colour,
            markeredgewidth=0.6, clip_on=False, zorder=8)
    ax.text(x + 0.028, y, text, transform=ax.transAxes, fontsize=AXIS, color=P.INK,
            va="center", ha="left", zorder=8, fontweight=weight)


# =================================================================================================
# THE DATA. Every number is read from the file that produced it and printed. Nothing is retyped.
# =================================================================================================
def read_eqtl():
    """`Layer3_eqtl_concordance.txt`, written by `scripts/eqtl_concordance.py`."""
    d = {}
    for line in open(f"{L3}/Layer3_eqtl_concordance.txt"):
        f = line.rstrip("\n").split("\t")
        if f[0] == "links_with_eSNP":
            d["n_esnp"], d["n_links"] = int(f[1]), int(f[3])
        elif f[0] in ("all", "reassigned", "nearest"):
            d[f[0]] = dict(n=int(f[1].split("=")[1]),
                           linked=float(f[2].split("=")[1].rstrip("%")),
                           nearest=float(f[3].split("=")[1].rstrip("%")))
        elif f[0] == "head2head_reassigned":
            d["h2h"] = {k.split("=")[0]: int(k.split("=")[1]) for k in f[1:]}
    h = d["h2h"]
    assert sum(h.values()) == d["reassigned"]["n"], "the 2x2 does not sum to the reassigned links"
    assert d["reassigned"]["n"] + d["nearest"]["n"] == d["n_esnp"]
    return d


def read_crispr():
    """`Layer3_crispr_benchmark.txt`, written by `scripts/crispr_benchmark.py`."""
    t = open(f"{L3}/Layer3_crispr_benchmark.txt").read()
    ov = [int(x) for x in re.findall(r"elements overlapping our peaks:\s*(\d+)", t)]
    assert len(ov) == 2, "expected an ALL and a DISTAL block"
    return dict(pairs=int(re.search(r"CRISPR pairs \(dedup\):\s*(\d+)", t).group(1)),
                elements_all=ov[0], elements_distal=ov[1])


def read_endb():
    """`Layer3_endb_benchmark_top1.txt` and `Layer3_endb_top1_summary.csv`, from `p49b_endb_top1.py`.

    THE OTHER ENdb FILE ON DISK IS THE WITHDRAWN POSITIVE and is deliberately not opened.
    """
    t = open(f"{L3}/Layer3_endb_benchmark_top1.txt").read()
    n = lambda s: int(s.replace(",", ""))
    entries = n(re.search(r"ENdb human entries:\s*([\d,]+)", t).group(1))
    usable = n(re.search(r"usable after filtering and lift:\s*([\d,]+)", t).group(1))
    breast = n(re.search(r"breast-related among them:\s*([\d,]+)", t).group(1))
    tested = [(n(a), n(b)) for a, b in
              re.findall(r"elements tested ([\d,]+); carrying a peak with links ([\d,]+)", t)]
    s = pd.read_csv(f"{L3}/Layer3_endb_top1_summary.csv")
    assert tested[0] == (usable, int(s.n_elements.iloc[0]))
    assert tested[1] == (breast, int(s.n_elements.iloc[1]))
    return dict(entries=entries, usable=usable, breast=breast, tested=tested, summary=s)


def read_multiplicity():
    """Links per peak, and the ASSERTION that the file is sorted by correlation descending.

    This is the second defect. `crispr_benchmark.py` and `abc_pilot.py` keep the LAST link per peak,
    so if the file is correlation-descending they scored the weakest candidate on every multi-link
    peak. The order is checked here rather than believed.
    """
    d = pd.read_csv(f"{L3}/Layer3_peak2gene_links.csv")
    g = d.groupby("peak")
    size = g.size()
    multi = d[d.peak.isin(size[size > 1].index)]
    last = multi.groupby("peak").tail(1).set_index("peak").Correlation
    mx = multi.groupby("peak").Correlation.max().reindex(last.index)
    mn = multi.groupby("peak").Correlation.min().reindex(last.index)
    frac_last_is_min, frac_last_is_max = float((last == mn).mean()), float((last == mx).mean())
    assert frac_last_is_min > 0.999 and frac_last_is_max < 0.001, (
        "Layer3_peak2gene_links.csv is NOT correlation-descending within peak; the statement in "
        "this figure's docstring about crispr_benchmark.py and abc_pilot.py no longer holds")
    return dict(n_links=len(d), n_peaks=int(size.nunique() and d.peak.nunique()),
                counts=size.value_counts().sort_index(), mean=float(size.mean()),
                n_multi=int((size > 1).sum()), frac_multi=float((size > 1).mean()),
                links_on_multi=int(size[size > 1].sum()),
                frac_links_on_multi=float(size[size > 1].sum() / len(d)),
                last_is_min=frac_last_is_min)


def read_a8():
    """The A8 circularity bound. Two arms are on disk; the log records four. See CURRENT.md."""
    out = {}
    for arm in ("Luminal", "Stromal_CAF"):
        df = pd.read_csv(f"{L3}/a8_circularity/a8_paired_r_{arm}.csv")
        # Stromal_CAF carries 25 NaN within-cell-type correlations, Luminal none. They are DROPPED
        # from the drawn distribution and COUNTED rather than silently binned away, because a
        # pair the within-cell-type run could not score is not a pair whose correlation is zero.
        rc_raw = df.r_ct.astype(float)
        rc = rc_raw.dropna()
        out[arm] = dict(n=len(df), n_nan=int(rc_raw.isna().sum()),
                        r_all=df.r_all.astype(float), r_ct=rc,
                        med_all=float(df.r_all.median()), med_ct=float(rc.median()),
                        retained=float(rc.median() / df.r_all.median()),
                        n_ge_cut=int((rc >= 0.45).sum()), frac_ge_cut=float((rc >= 0.45).mean()),
                        n_neg=int((rc < 0).sum()), frac_neg=float((rc < 0).mean()),
                        compartment=compartment(arm))
    a, b = out["Luminal"], out["Stromal_CAF"]
    assert abs(a["med_all"] - b["med_all"]) < 1e-9, "the two arms do not share a baseline"
    return out


def read_abc():
    """The ABC pilot and the two Yost evaluations, all as AUPRC over the base rate.

    THREE EVALUATIONS, TWO GROUND TRUTHS, AND THE PANEL MUST SAY SO. The pilot is ENCODE CRISPRi
    `Regulated` on benchmark elements that overlap an atlas peak. The dense evaluation is GTEx v8
    Breast Mammary Tissue eQTL over every distal peak-gene pair in a 500 kb window, luminal arm.
    Putting raw AUPRC from both on one axis would be meaningless, so everything is divided by its
    own base rate and the axis says so.
    """
    t = open(f"{L3}/Layer3_abc_pilot.txt").read()
    pilot = {}
    for line in t.splitlines():
        if "\t" not in line: continue
        tag, payload = line.split("\t", 1)
        pilot[tag] = ast.literal_eval(re.sub(r"np\.float64\(([^)]*)\)", r"\1", payload))
    dense = pd.read_csv(f"{L3}/abc_yost/abc_yost_dense_auprc.csv")
    stage2 = pd.read_csv(f"{L3}/abc_yost/abc_yost_auprc.csv")
    base_dense = float(dense.n_positive.iloc[0]) / float(dense.n_candidates.iloc[0])
    get = lambda df, s: float(df.loc[df.predictor.str.contains(s, regex=False), "auprc"].iloc[0])
    # rows are predictors; each entry is {evaluation: fold over that evaluation's base rate}
    pa, pd_ = pilot["ALL"], pilot["DISTAL>10kb"]
    ba, bd = pa["pos"] / pa["pairs"], pd_["pos"] / pd_["pairs"]
    # ROW NAMES ARE SHORT BECAUSE THE LABEL GUTTER IS THE PANEL'S SCARCEST RESOURCE at 85 mm, and
    # the legend carries what the names drop: rows 2 and 3 differ only in the ACTIVITY term, the
    # benchmark's own H3K27ac against the atlas's accessibility, and row 4 differs from row 2 only
    # in the CONTACT term, the measured dense HiChIP matrix against the power law.
    rows = [
        ("distance, power law",
         {"cr_all": pa["dist"] / ba, "cr_dist": pd_["dist"] / bd,
          "eqtl": get(dense, "distance only (power law)") / base_dense}),
        ("ABC, H3K27ac",
         {"cr_all": pa["abc_matched"] / ba, "cr_dist": pd_["abc_matched"] / bd,
          "eqtl": get(dense, "power-law contact") / base_dense}),
        ("ABC, atlas ATAC",
         {"cr_all": pa["abc"] / ba, "cr_dist": pd_["abc"] / bd,
          "eqtl": get(stage2, "ATLAS accessibility") / base_dense}),
        ("ABC, measured contact",
         {"eqtl": get(dense, "DENSE contact, KR") / base_dense}),
        ("peak-to-gene link",
         {"cr_all": pa["link"] / ba, "cr_dist": pd_["link"] / bd,
          "eqtl": get(dense, "Layer 3 correlation") / base_dense}),
        ("accessibility alone",
         {"cr_all": pa["act"] / ba, "cr_dist": pd_["act"] / bd}),
    ]
    return dict(rows=rows, pilot=pilot, base=dict(cr_all=ba, cr_dist=bd, eqtl=base_dense),
                n=dict(cr_all=pa["pairs"], cr_dist=pd_["pairs"],
                       eqtl=int(dense.n_candidates.iloc[0])),
                raw=dict(pilot=pilot, dense=dense, stage2=stage2))


# =================================================================================================
# a  WHAT EACH INSTRUMENT COULD TEST. 170 x 44 mm.
# =================================================================================================
def panel_a():
    eq, cr, en = read_eqtl(), read_crispr(), read_endb()
    # TWO STAGES PER ROW, NOT THREE, AND NO KEY AT ALL. A three-stage funnel needed a key, and the
    # key sat over the first two rows and read as belonging to them. With two stages the encoding
    # is direction, so it is labelled ONCE above the top row and never again, which is rule 8.
    # The dropped middle stage is ENdb's 3,494 human entries falling to 3,245 usable after the
    # Active filter and the hg19 lift. That is a database-quality loss, not a coverage loss, so the
    rows = [
        ("GTEx breast eQTL, links", eq["n_links"], eq["n_esnp"]),
        ("ENCODE CRISPRi, all pairs", cr["pairs"], cr["elements_all"]),
        ("ENCODE CRISPRi, distal pairs", cr["pairs"], cr["elements_distal"]),
        ("ENdb, all tissues", en["usable"], en["tested"][0][1]),
        ("ENdb, breast-related", en["breast"], en["tested"][1][1]),
    ]
    W_MM, H_MM = 170.0, 44.0
    fig = plt.figure(figsize=(PS.mm(W_MM), PS.mm(H_MM)), dpi=200)
    lab_w = PS.widest(fig, [r[0] for r in rows], AXIS) * 25.4 + 2.0
    pct_w = PS.widest(fig, ["100.0% testable"], AXIS) * 25.4 + 2.0
    ax = axes_mm(fig, W_MM, H_MM, lab_w + 1.0, 9.5, W_MM - lab_w - pct_w - 3.0, H_MM - 13.0)
    frame(ax, xlab="benchmark entries, log scale")
    ax.set_xscale("log")
    ax.set_xlim(26, 2.2e5)
    ax.set_ylim(len(rows) - 0.5, -0.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    for i, (name, raw, testable) in enumerate(rows):
        ax.plot([testable, raw], [i, i], color=P.BORDER, lw=1.4, zorder=2,
                solid_capstyle="round")
        ax.scatter([raw], [i], s=17, color=P.GRAYLT, zorder=4, linewidths=0)
        ax.scatter([testable], [i], s=17, color=P.INK, zorder=4, linewidths=0)
        # BOTH COUNTS SIT TO THE RIGHT OF THEIR OWN DOT. Putting the testable count on the left ran
        # ENdb's 73 off the canvas, and putting the deposited count on the left of its dot collided
        # with it on the GTEx row, where the two stages are only 0.7 of a decade apart.
        ax.text(raw * 1.28, i, f"{raw:,}", fontsize=AXIS, color=P.GRAY,
                va="center", ha="left", zorder=5)
        ax.text(testable * 1.28, i, f"{testable:,}", fontsize=AXIS, color=P.INK,
                va="center", ha="left", zorder=5, fontweight="bold")
        ax.text(-0.012, i, name, transform=ax.get_yaxis_transform(), fontsize=AXIS,
                color=P.INK, va="center", ha="right")
        ax.annotate(f"{100 * testable / raw:.1f}% testable", xy=(1.012, i),
                    xycoords=ax.get_yaxis_transform(), fontsize=AXIS, color=P.INK,
                    va="center", ha="left")
    # the key sits over the two ENdb rows, whose whole right half is empty, so it is inside the
    # plotting area, clear of every mark, and next to the marks it names
    keydot(ax, 0.655, 0.245, P.INK, "testable against the map", ms=3.2, weight="bold")
    # 27 Nov 2026: "comparison universe", not "as deposited": the GTEx row starts from
    # SCARLET's own 67,301 links and the ENdb rows from the 3,245 usable of 3,494 records.
    keydot(ax, 0.655, 0.09, P.GRAYLT, "comparison universe", ms=3.2)
    print("  a  instrument coverage")
    for name, raw, testable in rows:
        print(f"       {name:30} {raw:>7,} -> {testable:>7,}   "
              f"{100 * testable / raw:.1f}% testable")
    print(f"       ENdb before the Active filter and the hg19 lift: {en['entries']:,} human "
          f"entries, of which {en['usable']:,} usable ({en['breast']:,} breast-related)")
    ok = PS.audit(fig, {"row labels": AXIS, "counts": AXIS, "key": AXIS, "axis label": LAB}, "a")
    return PS.save(fig, f"{outdir('a')}/S8a_instrument_coverage") and ok


# =================================================================================================
# b  THE PREDICTOR BUDGET. 85 x 66 mm, two stacked axes.
# =================================================================================================
def panel_b():
    mu, en = read_multiplicity(), read_endb()
    s = en["summary"]
    W_MM, H_MM = 85.0, 66.0
    fig = plt.figure(figsize=(PS.mm(W_MM), PS.mm(H_MM)), dpi=200)

    # --- top: links per peak, which is the budget the union rule spent -------------------------
    axT = axes_mm(fig, W_MM, H_MM, 13.0, 49.5, W_MM - 16.0, 13.0)
    frame(axT, ylab="peaks")
    c = mu["counts"]
    cats = list(range(1, 7)) + ["7+"]
    vals = [int(c.get(k, 0)) for k in range(1, 7)] + [int(c[c.index >= 7].sum())]
    assert sum(vals) == mu["n_peaks"]
    axT.bar(range(len(cats)), vals, width=0.7, color=P.GRAY, zorder=3)
    axT.set_yscale("log")
    axT.set_ylim(0.6, 1.1e5)
    axT.set_yticks([1, 100, 10000])
    axT.set_xlim(-0.7, len(cats) - 0.3)
    axT.set_xticks(range(len(cats)))
    axT.set_xticklabels([str(k) for k in cats], fontsize=AXIS)
    axT.set_xlabel("links on one peak", fontsize=LAB, labelpad=1)
    # THE MEAN LINE IS INK, NOT RED. Red is spoken for in the axes below, where it means the link
    # predictor, and a red line up here would read as a third link rule.
    axT.axvline(mu["mean"] - 1, color=P.INK, lw=0.7, zorder=4)
    axT.text(mu["mean"] - 0.88, 3.0e4, f"mean {mu['mean']:.2f}", fontsize=AXIS, color=P.INK,
             va="center", ha="left")

    # --- bottom: ENdb, hit rate against the guesses that bought it ------------------------------
    axB = axes_mm(fig, W_MM, H_MM, 13.0, 9.0, W_MM - 16.0, 32.0)
    frame(axB, xlab="guesses per element", ylab="ENdb target gene recovered (%)")
    marks = {"ALL usable ENdb elements": ("o", "all tissues"),
             "BREAST-related only": ("D", "breast-related")}
    for _, r in s.iterrows():
        mk, nm = marks[r.subset]
        # the link predictor under its two rules, joined so the correction reads as one move
        axB.plot([r.guesses_union, r.guesses_top1], [r.pct_union, r.pct_top1],
                 color=C_LINK, lw=0.7, zorder=3, alpha=0.75)
        axB.plot([r.guesses_union], [r.pct_union], marker=mk, markersize=4.0, linestyle="none",
                 markerfacecolor="white", markeredgecolor=C_LINK, markeredgewidth=0.9, zorder=5)
        axB.plot([r.guesses_top1], [r.pct_top1], marker=mk, markersize=4.0, linestyle="none",
                 color=C_LINK, zorder=5)
        axB.plot([r.guesses_nearest], [r.pct_nearest], marker=mk, markersize=4.0, linestyle="none",
                 color=C_NEAR, zorder=5)
        axB.text(r.guesses_union + 0.06, r.pct_union, f"{r.pct_union:.1f}", fontsize=AXIS,
                 color=P.GRAY, va="center", ha="left")
        axB.text(r.guesses_top1 - 0.06, r.pct_top1, f"{r.pct_top1:.1f}", fontsize=AXIS,
                 color=C_LINK, va="center", ha="right")
        axB.text(r.guesses_nearest - 0.06, r.pct_nearest, f"{r.pct_nearest:.1f}", fontsize=AXIS,
                 color=C_NEAR, va="center", ha="right")
    axB.set_xlim(1.15, 3.35)
    axB.set_ylim(33, 76)
    keydot(axB, 0.045, 0.94, C_LINK, "link, top per peak", ms=3.6)
    keydot(axB, 0.045, 0.855, C_LINK, "link, union of all", ms=3.6, mfc="white")
    keydot(axB, 0.045, 0.77, C_NEAR, "nearest gene", ms=3.6)
    keydot(axB, 0.60, 0.115, P.GRAY, "all tissues, n 719", ms=3.4)
    keydot(axB, 0.60, 0.035, P.GRAY, "breast, n 73", marker="D", ms=3.2)
    print("  b  predictor budget")
    print(f"       peaks {mu['n_peaks']:,}  links {mu['n_links']:,}  mean {mu['mean']:.4f}  "
          f">1 link {mu['n_multi']:,} ({100*mu['frac_multi']:.2f}%), holding "
          f"{mu['links_on_multi']:,} links ({100*mu['frac_links_on_multi']:.2f}%)")
    print(f"       last row per multi-link peak is the MINIMUM correlation in "
          f"{100*mu['last_is_min']:.1f}% of peaks")
    for _, r in s.iterrows():
        print(f"       {r.subset:26} n {int(r.n_elements):>4}  guesses union {r.guesses_union:.3f} "
              f"top1 {r.guesses_top1:.3f} nearest {r.guesses_nearest:.3f}  |  "
              f"pct union {r.pct_union:.2f} top1 {r.pct_top1:.2f} nearest {r.pct_nearest:.2f}  |  "
              f"McNemar p union {r.p_union:.4g} top1 {r.p_top1:.4g}")
    ok = PS.audit(fig, {"axis ticks": AXIS, "values": AXIS, "keys": AXIS, "axis labels": LAB}, "b")
    return PS.save(fig, f"{outdir('b')}/S8b_predictor_budget") and ok


# =================================================================================================
# c  THE DISCORDANT PAIRS. 85 x 66 mm.
# =================================================================================================
def panel_c():
    """THE McNEMAR TABLE DRAWN, AS AREA. A 2 x 2 of counts is usually printed and never read; drawn
    with each cell's AREA proportional to its count the asymmetry between the two off-diagonal cells
    IS the result and needs no bracket. Area, not colour, carries magnitude, which leaves colour free
    to mark WHICH predictor each discordant cell belongs to, in Figure 6c's two colours."""
    eq = read_eqtl()
    h = eq["h2h"]
    cells = {  # (x = linked gene correct, y = nearest gene correct): (count, colour)
        (1, 1): (h["both"], P.GRAYLT),
        (0, 1): (h["nearest_wins"], C_NEAR),
        (1, 0): (h["linked_wins"], C_LINK),
        (0, 0): (h["neither"], P.GRAYLT),
    }
    nd = h["linked_wins"] + h["nearest_wins"]
    bt = binomtest(h["linked_wins"], nd, 0.5)
    W_MM, H_MM = 85.0, 66.0
    fig = plt.figure(figsize=(PS.mm(W_MM), PS.mm(H_MM)), dpi=200)
    # aspect="equal" is compulsory here, because AREA is the encoding, so the axes box is sized
    # near-square in millimetres and the limits are trimmed to match. Anything else leaves the
    # drawing floating in a wide empty box.
    ax = axes_mm(fig, W_MM, H_MM, 24.0, 13.5, 52.0, 48.0)
    mx = max(v for v, _ in cells.values())
    for (x, y), (v, col) in cells.items():
        side = 0.86 * np.sqrt(v / mx)
        ax.add_patch(plt.Rectangle((x - side / 2, y - side / 2), side, side, facecolor=col,
                                   edgecolor=P.INK, lw=0.18, zorder=3))
        ax.text(x, y - side / 2 - 0.055, f"{v:,}", fontsize=AXIS, ha="center", va="top",
                color=P.INK, zorder=4,
                fontweight="bold" if col in (C_LINK, C_NEAR) else "normal")
    ax.set_xlim(-0.58, 1.58)
    ax.set_ylim(-0.66, 1.52)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["no", "yes"])
    ax.set_yticks([0, 1]); ax.set_yticklabels(["no", "yes"])
    frame(ax, xlab="linked gene is the eGene", ylab="nearest gene is the eGene")
    ax.set_aspect("equal")
    # the two discordant cells named where they sit, so no key is needed at all
    ax.text(1.0, 0.0 + 0.86 * np.sqrt(h["linked_wins"] / mx) / 2 + 0.06, "link only",
            fontsize=AXIS, color=C_LINK, ha="center", va="bottom", fontweight="bold")
    ax.text(0.0, 1.0 + 0.86 * np.sqrt(h["nearest_wins"] / mx) / 2 + 0.06, "nearest only",
            fontsize=AXIS, color=C_NEAR, ha="center", va="bottom", fontweight="bold")
    fig.text(3.0 / W_MM, 3.6 / H_MM,
             f"{h['nearest_wins']:,} : {h['linked_wins']:,} of {nd:,} disagreements, "
             f"{100 * h['linked_wins'] / nd:.1f}% to the link, p {bt.pvalue:.0e}",
             fontsize=AXIS, color=P.INK, ha="left", va="center")
    print("  c  GTEx discordant pairs on the reassigned links")
    print(f"       links with an eSNP {eq['n_esnp']:,} of {eq['n_links']:,}; "
          f"reassigned {eq['reassigned']['n']:,}, nearest-concordant {eq['nearest']['n']:,}")
    print(f"       both {h['both']:,}  nearest only {h['nearest_wins']:,}  "
          f"link only {h['linked_wins']:,}  neither {h['neither']:,}")
    print(f"       discordant {nd:,}; link wins {100*h['linked_wins']/nd:.2f}%; "
          f"exact binomial p {bt.pvalue:.3e}")
    print(f"       marginals, all {eq['all']['n']:,}: linked {eq['all']['linked']}% "
          f"nearest {eq['all']['nearest']}%  |  reassigned: {eq['reassigned']['linked']}% / "
          f"{eq['reassigned']['nearest']}%  |  concordant: {eq['nearest']['linked']}%")
    ok = PS.audit(fig, {"tick labels": AXIS, "counts": AXIS, "cell names": AXIS,
                        "axis labels": LAB}, "c")
    return PS.save(fig, f"{outdir('c')}/S8c_discordant_pairs") and ok


# =================================================================================================
# d  THE CIRCULARITY BOUND. 85 x 60 mm.
# =================================================================================================
def panel_d():
    a8 = read_a8()
    W_MM, H_MM = 85.0, 50.0
    fig = plt.figure(figsize=(PS.mm(W_MM), PS.mm(H_MM)), dpi=200)
    ax = axes_mm(fig, W_MM, H_MM, 13.0, 11.0, W_MM - 16.0, H_MM - 15.0)
    frame(ax, xlab="peak-to-gene correlation", ylab="density")
    edges = np.linspace(-0.8, 1.0, 145)
    ctr = 0.5 * (edges[:-1] + edges[1:])
    series = [("across all cells", a8["Luminal"]["r_all"], P.GRAY),
              ("within Luminal", a8["Luminal"]["r_ct"],
               P.COMPARTMENT[a8["Luminal"]["compartment"]]),
              ("within Stromal CAF", a8["Stromal_CAF"]["r_ct"],
               P.COMPARTMENT[a8["Stromal_CAF"]["compartment"]])]
    for name, v, col in series:
        dens, _ = np.histogram(np.asarray(v, float), bins=edges, density=True)
        ax.fill_between(ctr, 0, dens, color=col, alpha=0.20, lw=0, zorder=2)
        ax.plot(ctr, dens, color=col, lw=0.9, zorder=3)
    ax.axvline(0.45, color=P.INK, lw=0.5, ls=(0, (2.4, 1.6)), zorder=4)
    ax.axvline(0.0, color=P.BORDER, lw=0.5, zorder=1)
    ax.set_xlim(-0.8, 1.0)
    ymax = ax.get_ylim()[1]
    ax.set_ylim(0, ymax * 1.16)
    ax.text(0.455, ymax * 1.10, "release cutoff", fontsize=AXIS, color=P.INK, ha="left",
            va="center", rotation=0)
    # THE MEDIAN GOES IN THE KEY ENTRY, NOT BESIDE THE CURVE. Written under the axis the three
    # numbers collided with the tick labels and with each other, 0.150 against 0.199 being 5 mm
    # apart; written on the curves they would sit on the ink. The key already names each series in
    # its own colour and sits in empty space, so the number belongs there and the curve keeps only
    # an unlabelled tick at its median.
    for i, (name, v, col) in enumerate(series):
        m = float(np.median(np.asarray(v, float)))
        keydot(ax, 0.035, 0.94 - 0.100 * i, col, f"{name}   {m:.3f}", ms=3.4)
        ax.plot([m, m], [0, ymax * 0.07], color=col, lw=1.1, zorder=5)
    print("  d  circularity bound, same 67,301 pairs recomputed inside one cell type")
    print(f"       across all cells        median {a8['Luminal']['med_all']:.4f}  "
          f"n {a8['Luminal']['n']:,}")
    for arm in ("Luminal", "Stromal_CAF"):
        r = a8[arm]
        print(f"       within {arm:14} median {r['med_ct']:.4f}  retained "
              f"{100*r['retained']:.1f}%  still >= 0.45 {r['n_ge_cut']:,} "
              f"({100*r['frac_ge_cut']:.1f}%)  negative {r['n_neg']:,} "
              f"({100*r['frac_neg']:.1f}%)  unscored {r['n_nan']}  [{r['compartment']}]")
    ok = PS.audit(fig, {"tick labels": AXIS, "medians": AXIS, "key": AXIS,
                        "axis labels": LAB}, "d")
    return PS.save(fig, f"{outdir('d')}/S8d_circularity_bound") and ok


# =================================================================================================
# e  ABC AT THREE EVALUATIONS. 85 x 50 mm.
# =================================================================================================
def panel_e():
    abc = read_abc()
    W_MM, H_MM = 85.0, 50.0
    fig = plt.figure(figsize=(PS.mm(W_MM), PS.mm(H_MM)), dpi=200)
    rows = abc["rows"]
    names = [r[0] for r in rows]
    lab_w = PS.widest(fig, names, AXIS) * 25.4 + 1.5
    ax = axes_mm(fig, W_MM, H_MM, lab_w + 1.0, 11.5, W_MM - lab_w - 4.0, H_MM - 15.5)
    frame(ax, xlab="AUPRC / base rate")
    ax.set_xscale("log")
    ax.set_xlim(0.62, 16.0)
    ax.set_xticks([1, 2, 5, 10])
    ax.set_xticklabels(["1", "2", "5", "10"])
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.axvline(1.0, color=P.BORDER, lw=0.7, zorder=1)
    style = {"cr_all": dict(marker="o", mfc=P.INK), "cr_dist": dict(marker="o", mfc="white"),
             "eqtl": dict(marker="D", mfc=P.INK)}
    # THE DISTANCE BASELINE AS A REFERENCE LINE, which is the field's convention for showing a
    # predictor failing to clear it (ENCODE-rE2G Fig 5f draws one solid line; scE2G Fig 4 draws a
    # grey one). Three evaluations means three lines rather than one, each dropped from its own
    # marker on the top row so a reader traces it down rather than decoding a key.
    for k, v in rows[0][1].items():
        ax.plot([v, v], [0, 2.6], color=P.GRAYLT, lw=0.5,
                ls=(0, (2.2, 1.8)), zorder=1)
    for i, (name, vals) in enumerate(rows):
        xs = list(vals.values())
        if len(xs) > 1:
            ax.plot([min(xs), max(xs)], [i, i], color=P.BORDER, lw=1.2, zorder=2,
                    solid_capstyle="round")
        for k, v in vals.items():
            ax.plot([v], [i], marker=style[k]["marker"], markersize=3.8, linestyle="none",
                    markerfacecolor=style[k]["mfc"], markeredgecolor=P.INK, markeredgewidth=0.7,
                    zorder=4)
        col = C_LINK if name == "peak-to-gene link" else P.INK
        ax.text(-0.015, i, name, transform=ax.get_yaxis_transform(), fontsize=AXIS, color=col,
                va="center", ha="right",
                fontweight="bold" if name == "peak-to-gene link" else "normal")
    # THE KEY GOES BOTTOM-RIGHT, where rows 4 and 5 leave the whole right half of the axes empty
    # because the links and accessibility sit at chance. The three distance reference lines stop
    # above it rather than running through it.
    # THE PITCH WAS A FULL DATA ROW, 0.90 row units, so the three entries read as three separate
    # annotations scattered down the panel rather than as one key. They are one block now, at a
    # 0.42 pitch, shifted right into the empty corner.
    kx, ky = 0.470, [(5.5 - r) / 6.0 for r in (3.88, 4.46, 5.04)]
    keydot(ax, kx, ky[0], P.INK, f"CRISPRi, all  {abc['n']['cr_all']:,}", ms=3.4)
    keydot(ax, kx, ky[1], P.INK, f"CRISPRi, distal  {abc['n']['cr_dist']:,}", ms=3.4, mfc="white")
    keydot(ax, kx, ky[2], P.INK, f"eQTL, distal  {abc['n']['eqtl']/1e6:.2f}M", marker="D", ms=3.4)
    print("  e  ABC at three evaluations, AUPRC over base rate")
    print(f"       base rates: CRISPRi all {abc['base']['cr_all']:.4f}, "
          f"CRISPRi distal {abc['base']['cr_dist']:.4f}, eQTL distal {abc['base']['eqtl']:.5f}")
    for name, vals in rows:
        print(f"       {name:32} " +
              "  ".join(f"{k} {v:.2f}x" for k, v in vals.items()))
    ok = PS.audit(fig, {"tick labels": AXIS, "row labels": AXIS, "key": AXIS,
                        "axis label": LAB}, "e")
    return PS.save(fig, f"{outdir('e')}/S8e_abc_across_evaluations") and ok


def panel_f():
    """Panel f. The positive-to-negative link ratio against peak breadth (P59). 170 x 50 mm.

    RESTORED 3 October 2026 and WIDENED to 170 mm on 3 October. The Methods audit removed the
    link-sign asymmetry as scope creep because it appeared in no figure panel, which was right as
    was to build the panel. It was first drafted inside Figure 6, which already runs to panel i
    and had no room, so it lives here: Figure S8 supports section 8, "what the peak-to-gene map
    does and does not measure".

    THE RESULT. Among peaks accessible in one to three of the 23 cell types there are NO negative
    links at all. The ratio falls monotonically with breadth to 16.4 positive per negative at
    breadth 23. The obvious alternative, that negative links are an artefact of poorly measured
    peaks, is refuted on the right and refuted BACKWARDS: negatives sit at peaks 2.7 times MORE
    accessible than positives.

    LAYOUT, AND WHY NOTHING OVERLAPS. At 85 mm the counts collided with the line and the two
    zero-strata labels collided with each other. At 170 mm the fix is structural rather than
    cosmetic: the per-stratum negative counts move to their OWN LABELLED ROW beneath the axis, so
    they cannot touch the data at any value, and the accessibility control becomes a real
    right-hand axis instead of an inset sitting on top of the plot.
    """
    d = pd.read_csv(f"{L3}/p59_link_sign_asymmetry.csv")
    st = d[d.stratum.str.startswith("breadth")].copy()
    acc = d[d.stratum.str.contains("median mean_acc")]

    # GEOMETRY IN MILLIMETRES, CONVERTED AT THE LAST STEP. The count rows and the x label sit at
    # axes fractions, so with a hard-coded fraction they shrink when the panel does and the two
    # count rows close on each other. Height taken off this panel has to come out of the plot,
    # never out of the gap the labels live in, so the stack below the axis is specified in mm and
    # divided by the axes height here. These numbers reproduce the 60 mm layout exactly at
    # H_MM = 60.
    W_MM, H_MM = 170.0, 50.0
    AX_B_MM, AX_H_MM = 24.3, H_MM - 28.2
    fig = plt.figure(figsize=(PS.mm(W_MM), PS.mm(H_MM)))
    ax = fig.add_axes([0.085, AX_B_MM / H_MM, 0.532, AX_H_MM / H_MM])
    bx = fig.add_axes([0.760, AX_B_MM / H_MM, 0.175, AX_H_MM / H_MM])
    def below(mm):
        """An axes fraction for a point `mm` below the axis, held constant as the panel resizes."""
        return -mm / AX_H_MM

    x = np.arange(len(st))
    ratio = st.ratio.astype(float).values
    nneg = st.n_neg.astype(int).values
    npos = st.n_pos.astype(int).values
    fin = np.isfinite(ratio)

    ax.plot(x[fin], ratio[fin], "-o", color=P.INK, lw=1.3, ms=4.5, zorder=3)
    ax.set_yscale("log")
    top = float(np.nanmax(ratio[fin]))
    # HEADROOM IS SET BY THE LABEL, NOT BY THE DATA. The "no negative links at all" bracket sits
    # in DATA coordinates, so shortening the panel to 50 mm pushed its caption through the top
    # edge while every font stayed legal. The zero line drops and the ceiling lifts so the caption
    # clears by about 1 mm at 7 pt; on a log axis spanning 16 to 135 the extra headroom is cheap.
    ax.set_ylim(float(np.nanmin(ratio[fin])) * 0.52, top * 4.6)

    # the two zero strata: open markers on a dedicated line well above the data, with ONE label
    zy = top * 1.6
    zero = np.flatnonzero(~fin)
    for i_ in zero:
        ax.scatter([x[i_]], [zy], s=26, facecolor="white", edgecolor=P.INK, lw=1.0, zorder=4)
    if len(zero):
        lo, hi = x[zero].min(), x[zero].max()
        ax.plot([lo, hi], [zy * 1.30, zy * 1.30], color=P.INK, lw=0.7)
        for e in (lo, hi):
            ax.plot([e, e], [zy * 1.30, zy * 1.14], color=P.INK, lw=0.7)
        ax.text((lo + hi) / 2, zy * 1.45, "no negative links at all", ha="center", va="bottom",
                fontsize=AXIS, color=P.INK)

    ax.set_xlim(-0.55, len(st) - 0.45)
    ax.set_xticks(x)
    ax.set_xticklabels([t.replace("breadth ", "") for t in st.stratum], fontsize=AXIS)
    # THE Y LABEL WRAPS TO TWO LINES. On one line it is 32 characters of rotated 8 pt text, about
    # 37 mm, which was already longer than the 32 mm axis at 60 mm and overhung both ends; at 50 mm
    # it ran off the top of the figure. Neither line now exceeds the axis height. The axes left
    # edge moves right to 0.085 to pay for the second line of rotated text.
    frame(ax, None, "positive links\nper negative link")
    # the x label is placed by hand BELOW both count rows. frame()'s default sits at the axis and
    # collided with the "positive" row at 170 mm; the counts are the thing that must not move.
    ax.annotate("peak breadth, cell types the peak is accessible in",
                xy=(0.5, below(16.5)), xycoords="axes fraction", ha="center", va="top",
                fontsize=LAB, color=P.INK)

    # the counts get their own row beneath the axis, so they can never touch the line
    for i_ in range(len(st)):
        ax.annotate(f"{npos[i_]:,}", xy=(x[i_], below(3.98)), xycoords=("data", "axes fraction"),
                    ha="center", va="top", fontsize=AXIS, color=P.INK)
        ax.annotate(f"{nneg[i_]:,}", xy=(x[i_], below(9.06)), xycoords=("data", "axes fraction"),
                    ha="center", va="top", fontsize=AXIS, color=P.GRAY)
    ax.annotate("positive", xy=(-0.015, below(3.98)), xycoords="axes fraction", ha="right", va="top",
                fontsize=AXIS, color=P.INK)
    ax.annotate("negative", xy=(-0.015, below(9.06)), xycoords="axes fraction", ha="right", va="top",
                fontsize=AXIS, color=P.GRAY)

    # the control, as its own axis rather than an inset over the data
    pa = float(acc[acc.stratum.str.contains("positive")].median_acc.iloc[0])
    na = float(acc[acc.stratum.str.contains("negative")].median_acc.iloc[0])
    bx.bar([0, 1], [pa, na], color=[P.INK, P.RED], width=0.62)
    bx.set_xticks([0, 1])
    bx.set_xticklabels(["positive", "negative"], fontsize=AXIS)
    bx.set_ylim(0, max(pa, na) * 1.42)
    bx.set_yticks([])
    for sp in ("top", "right", "left"):
        bx.spines[sp].set_visible(False)
    bx.plot([0, 0, 1, 1], [max(pa, na) * 1.12, max(pa, na) * 1.20, max(pa, na) * 1.20,
                           max(pa, na) * 1.12], color=P.INK, lw=0.7)
    bx.text(0.5, max(pa, na) * 1.24, f"{na / pa:.1f}x", ha="center", va="bottom",
            fontsize=AXIS, color=P.INK)
    bx.set_xlabel("median peak accessibility", fontsize=AXIS, color=P.GRAY, labelpad=3)
    bx.text(0.5, below(9.5), "negatives sit at MORE accessible peaks,\nnot less",
            transform=bx.transAxes, ha="center", va="top", fontsize=AXIS, color=P.GRAY,
            linespacing=1.25)

    print(f"    breadth strata {len(st)}; zero-negative strata {len(zero)}; "
          f"ratio {np.nanmin(ratio[fin]):.1f} to {np.nanmax(ratio[fin]):.1f}; "
          f"accessibility negative/positive {na/pa:.2f}x")
    ok = PS.audit(fig, {"tick labels": AXIS, "counts": AXIS, "axis labels": LAB}, "f")
    return PS.save(fig, f"{outdir('f')}/S8f_link_sign_breadth") and ok


PANELS = {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d,
          "e": panel_e, "f": panel_f}

if __name__ == "__main__":
    want = [a for a in sys.argv[1:] if a in PANELS] or list(PANELS)
    print(f"Figure S8, section 8 support  ->  {PAN}")
    good = True
    for L in want:
        good = PANELS[L]() and good
    print("\nall panels clean" if good else "\nSOMETHING IS BELOW 7 pt OR CLIPPED; see above")
