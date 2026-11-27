#!/usr/bin/env python3
"""Builds panels of Figure 7 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyBigWig

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

ROOT = "/path/to/scarlet"
L3 = f"{ROOT}/analysis/layer3_peak2gene/outputs"
V = f"{ROOT}/analysis/layer5_gwas/data/fachal_strong.bed"
BWD = f"{ROOT}/writing/figures/gtracks_data"
OUT = os.environ.get("F7C_OUT", f"{HERE}/panels/c")
matplotlib.rcParams.update(PS.RC)
# two thirds of the page, so a 7 pt label drawn on a 170 mm canvas prints at 4.7 pt. The panel's
# own size and proportion do not change, only the point sizes on it, so the type lands on the 7 pt
# floor after her scale. Change PLACED_MM if the layout moves.
DRAWN_MM = float(os.environ.get("F7C_DRAWN_MM", 170.0))   # 27 Nov 2026: overridable
PLACED_MM = float(os.environ.get("F7C_PLACED_MM", 85.0))
K = DRAWN_MM / PLACED_MM
AXIS, LAB = PS.AXIS_PT * K, PS.LABEL_PT * K

CHROM, A, B = "chr16", 80_450_000, 80_900_000        # 450 kb, holds all 5 genes and every link
TARGET = "CDYL2"
SUBS = ["Luminal", "Luminal_TamR", "HER2", "Basal"]  # top to bottom
NBIN = 1400

# BAND GEOMETRY IN MILLIMETRES, NOT FRACTIONS, BECAUSE THE TYPE SCALES. The first version fixed
# each band as a figure fraction, which is fine at one type size and wrong at another: at 1.5x the
# shared-scale note grew into the peak-tick track and the bottom margin could not hold a 1.5x tick
# label, axis label and coordinate line. The text-bearing bands are now sized in mm THAT SCALE WITH
# K and the arc track takes whatever is left, so the panel re-lays itself out if PLACED_MM changes.
H_MM = float(os.environ.get("F7C_H_MM", 152.0))
BOT_MM = 10.0 * K          # x tick labels, axis label and the coordinate line
GENE_MM = 15.0 * K         # three rows of gene models, plus the top row's own name
VAR_MM = 3.2               # the credible-causal-variant tick row
COV_MM, COVGAP_MM = 9.5, 1.8   # one coverage trace; not text, so it does not scale
PEAK_MM = 3.2              # the linked-peak tick track
GAP_MM = 3.0

_cov_block = 4 * COV_MM + 3 * COVGAP_MM
GENE = (BOT_MM / H_MM, GENE_MM / H_MM)
_cov_bot = BOT_MM + GENE_MM + GAP_MM
COV_TOP = (_cov_bot + _cov_block - COV_MM) / H_MM
COV_H, COV_GAP = COV_MM / H_MM, COVGAP_MM / H_MM
_peak_bot = _cov_bot + _cov_block + GAP_MM
PEAK = (_peak_bot / H_MM, PEAK_MM / H_MM)
_var_bot = _peak_bot + PEAK_MM + 1.8
VAR = (_var_bot / H_MM, VAR_MM / H_MM)
_arc_bot = _var_bot + VAR_MM + GAP_MM
ARC = (_arc_bot / H_MM, (H_MM - _arc_bot - 1.0) / H_MM)
GENE_ROWS = 3


def _check_bands():
    bands = [("arcs", ARC), ("variants", VAR), ("peaks", PEAK)]
    bands += [(s, (COV_TOP - i * (COV_H + COV_GAP), COV_H)) for i, s in enumerate(SUBS)]
    bands += [("genes", GENE)]
    bands.sort(key=lambda b: b[1][0])
    for (n0, b0), (n1, b1) in zip(bands, bands[1:]):
        if b0[0] + b0[1] > b1[0]:
            raise SystemExit(f"band '{n0}' tops out at {b0[0] + b0[1]:.3f} and '{n1}' starts at "
                             f"{b1[0]:.3f}; they would overlap")
    if bands[-1][1][0] + bands[-1][1][1] > 1.0:
        raise SystemExit("the top band runs off the figure")


def coverage(sub):
    bw = pyBigWig.open(f"{BWD}/{sub}.bw")
    v = np.array(bw.stats(CHROM, A, B, nBins=NBIN, type="mean"), dtype=float)
    bw.close()
    v[np.isnan(v)] = 0.0
    return v


def variants():
    """Credible causal variants in the window, from the fine-mapped strong set."""
    v = []
    for line in open(V):
        p = line.split()
        if len(p) >= 2 and p[0] == CHROM and A <= int(p[1]) <= B:
            v.append(int(p[1]))
    return sorted(v)


def links():
    """Every peak-to-gene link whose peak sits in the window, with its target's TSS."""
    df = pd.read_csv(f"{L3}/TableA7_enhancer_gene_confidence_tiers.csv", low_memory=False)
    xt = df.peak.str.extract(r"(chr[^:]+):(\d+)-(\d+)")
    df["chrom"] = xt[0]
    df["mid"] = (xt[1].astype(int) + xt[2].astype(int)) // 2
    df = df[(df.chrom == CHROM) & (df["mid"] >= A) & (df["mid"] <= B)].copy()
    df = df.rename(columns={"linked_gene": "gene", "correlation": "Correlation"})
    return df.reset_index(drop=True)


def arc(ax, x0, x1, apex, **kw):
    """A half-ellipse from x0 to x1 peaking at `apex`. Height rises with span, so arcs nest."""
    t = np.linspace(0.0, np.pi, 160)
    cx, rx = (x0 + x1) / 2.0, abs(x1 - x0) / 2.0
    ax.plot(cx - rx * np.cos(t), apex * np.sin(t), **kw)


def build():
    _check_bands()
    os.makedirs(OUT, exist_ok=True)
    g = pd.read_csv(f"{HERE}/gtrack_genes_cdyl2.csv")
    lk = links()
    ccv = variants()
    tss = {r.symbol: (r.start if r.strand == "+" else r.end) for r in g.itertuples()}
    lk = lk[lk.gene.isin(tss)].copy()
    if lk.empty:
        raise SystemExit("no link in this window targets a gene with a TSS in it")
    lk["tss"] = lk.gene.map(tss)

    fig = plt.figure(figsize=(PS.mm(DRAWN_MM), PS.mm(H_MM)))
    lefts = [s.replace("_", " ") for s in SUBS]
    L = max(PS.widest(fig, lefts, AXIS, weight="bold"),
            PS.widest(fig, ["linked peaks", "risk variants"], AXIS)) / PS.mm(DRAWN_MM) + 0.020
    R = 0.962
    W = R - L
    xs = np.linspace(A, B, NBIN) / 1e6
    xlim = (A / 1e6, B / 1e6)

    def band(y0, h):
        ax = fig.add_axes([L, y0, W, h])
        ax.set_xlim(*xlim)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        return ax

    # -- arcs: every link in the window, the ones reaching the target picked out ------------------
    axa = band(ARC[0], ARC[1])
    span_max = float((lk["mid"] - lk.tss).abs().max())
    axa.set_ylim(0, 1.62)
    axa.axhline(0, color=P.INK, lw=0.4, zorder=3)
    for r in lk.itertuples():
        on = r.gene == TARGET
        apex = (abs(r.mid - r.tss) / span_max) ** 0.62
        arc(axa, r.mid / 1e6, r.tss / 1e6, apex,
            color=P.RED if on else P.GRAYLT, lw=0.95 if on else 0.35,
            alpha=1.0 if on else 0.55, zorder=6 if on else 2, solid_capstyle="round")
    nT = int((lk.gene == TARGET).sum())
    axa.text(0.004, 0.985, f"{nT} of {len(lk)} links in this window reach {TARGET}",
             transform=axa.transAxes, fontsize=AXIS, va="top", ha="left", color=P.RED,
             fontweight="bold")

    # -- credible causal variants -----------------------------------------------------------------
    axv = band(VAR[0], VAR[1])
    axv.set_ylim(0, 1)
    for v in ccv:
        axv.plot([v / 1e6] * 2, [0.06, 0.94], color=P.NAVY, lw=0.45, solid_capstyle="butt",
                 zorder=3)
    axv.text(-0.008, 0.5, "risk variants", transform=axv.transAxes, fontsize=AXIS, ha="right",
             va="center", color=P.NAVY)

    # -- the linked peaks, with the variant-carrying ones in red ----------------------------------
    axp = band(PEAK[0], PEAK[1])
    axp.set_ylim(0, 1)
    carries = set()
    for r in lk.itertuples():
        lo, hi = (int(x) for x in re.match(r"chr[^:]+:(\d+)-(\d+)", r.peak).groups())
        if any(lo <= v < hi for v in ccv):
            carries.add(r.peak)
    for r in lk.drop_duplicates("peak").itertuples():
        red = r.peak in carries
        axp.plot([r.mid / 1e6] * 2, [0.06, 0.94], color=P.RED if red else P.INK,
                 lw=1.0 if red else 0.45, zorder=5 if red else 3, solid_capstyle="butt")
    axp.text(-0.008, 0.5, "linked peaks", transform=axp.transAxes, fontsize=AXIS, ha="right",
             va="center", color=P.INK)
    # 27 Nov 2026: `carries` counts PEAKS, so the old "3 in a linked peak" read as three variants.
    # The links from those peaks are counted separately from the window's links.
    nC = int(lk.peak.isin(carries).sum())
    nCT = int((lk.peak.isin(carries) & (lk.gene == TARGET)).sum())
    print(f"      {len(carries)} variant-carrying peaks send {nC} links, {nCT} of them to {TARGET}")
    axa.text(0.004, 0.88, f"{len(ccv)} credible causal variants; {len(carries)} linked peaks carry one, "
             f"which send {nC} links",
             transform=axa.transAxes, fontsize=AXIS, va="top", ha="left", color=P.NAVY)

    # -- coverage, one row per subtype on a SHARED scale ------------------------------------------
    cov = {s_: coverage(s_) for s_ in SUBS}
    ymax = max(v.max() for v in cov.values()) * 1.06
    for i_, s_ in enumerate(SUBS):
        ax = band(COV_TOP - i_ * (COV_H + COV_GAP), COV_H)
        ax.set_ylim(0, ymax)
        ax.fill_between(xs, 0, cov[s_], color=P.SUBTYPE[s_], lw=0, zorder=3)
        ax.text(-0.008, 0.5, s_.replace("_", " "), transform=ax.transAxes, fontsize=AXIS,
                ha="right", va="center", color=P.SUBTYPE[s_], fontweight="bold")
        if i_ == 0:
            ax.text(0.004, 0.97, f"0 to {ymax:.2f}, one scale", transform=ax.transAxes,
                    fontsize=AXIS, ha="left", va="top", color=P.GRAY)

    # -- gene models ------------------------------------------------------------------------------
    axg = band(GENE[0], GENE[1])
    axg.set_ylim(0, 1)
    g = g.sort_values("start").reset_index(drop=True)
    occupied = [A - 1] * GENE_ROWS
    pad = (B - A) * 0.055 * K
    ys = [0.74, 0.43, 0.12][:GENE_ROWS]
    for r in g.itertuples():
        # THE FALLBACK USED TO BE "the last row", which puts every crowded gene on row 2 whatever
        # is already there: at 16q23.2 that dropped CDYL2 straight onto LINC01227. When no row is
        # clear, take the row that frees up soonest, which is the least bad collision available.
        row = next((k for k in range(GENE_ROWS) if r.start > occupied[k] + pad),
                   min(range(GENE_ROWS), key=lambda k: occupied[k]))
        occupied[row] = max(r.end, r.start + pad)
        yy = ys[row]
        lead = r.symbol == TARGET
        col = P.RED if lead else P.GRAYLT
        s_, e_ = max(r.start, A) / 1e6, min(r.end, B) / 1e6
        axg.plot([s_, e_], [yy, yy], color=col, lw=2.0 if lead else 1.2, solid_capstyle="butt",
                 zorder=3)
        tip = e_ if r.strand == "+" else s_
        d = (B - A) / 1e6 * 0.013 * (1 if r.strand == "+" else -1)
        axg.annotate("", xy=(tip + d, yy), xytext=(tip, yy),
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=0.7, shrinkA=0, shrinkB=0))
        # A NAME WIDER THAN ITS OWN GENE BODY, CENTRED, REACHES FAR PAST THE GENE AND ONTO ITS
        # NEIGHBOURS. Three short genes sit inside 40 kb of this 450 kb window, so centring put
        # all three names on top of each other whatever row they were on. Compare the rendered
        # name against the body in millimetres on the axes, and anchor a name that does not fit
        # at the gene's own start instead.
        name_mm = PS.text_in(fig, r.symbol, AXIS, style="italic")[0] * 25.4
        body_mm = (e_ - s_) / (xlim[1] - xlim[0]) * (W * DRAWN_MM)
        ha_, x_ = ("center", (s_ + e_) / 2) if name_mm <= body_mm else ("left", s_)
        axg.text(x_, yy + 0.10, r.symbol, ha=ha_, va="bottom", fontsize=AXIS,
                 color=col, fontstyle="italic", fontweight="bold" if lead else "normal")

    # -- shared x axis ---------------------------------------------------------------------------
    axx = fig.add_axes([L, GENE[0], W, 0.001])
    axx.set_xlim(*xlim)
    axx.set_yticks([])
    for sp in ("top", "right", "left"):
        axx.spines[sp].set_visible(False)
    axx.spines["bottom"].set_linewidth(0.4)
    axx.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2)
    axx.set_xticks(np.arange(np.ceil(A / 1e5) / 10, B / 1e6, 0.1)[:-1])
    axx.set_xlabel(f"{CHROM} position (Mb)", fontsize=LAB, labelpad=2)
    # NO COORDINATE STRING. It ran left-to-right under the tick labels and the axis title and
    # collided with both. The ticks already give the range and the legend carries the window.

    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F7d 16q23.2 browser view")
    PS.save(fig, f"{OUT}/F7c_cdyl2_locus")
    print(f"      drawn at {DRAWN_MM:.0f} mm for placement at {PLACED_MM:.0f} mm, type {K:.2f}x, "
          f"prints at {AXIS/K:.1f} and {LAB/K:.1f} pt")
    print(f"      {len(ccv)} credible causal variants, {len(carries)} variant-carrying linked "
          f"peaks, {nT} of {len(lk)} links reach {TARGET}")


if __name__ == "__main__":
    build()
