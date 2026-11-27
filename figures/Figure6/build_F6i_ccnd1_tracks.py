#!/usr/bin/env python3
"""Builds panels of Figure 6 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os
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
BWD = f"{ROOT}/writing/figures/gtracks_data"
OUT = os.environ.get("F6I_OUT", f"{HERE}/panels/i")
matplotlib.rcParams.update(PS.RC)
# two thirds of the page, so a 7 pt label drawn on a 170 mm canvas prints at 4.7 pt. The panel's
# own size and proportion do not change, only the point sizes on it, so the type lands on the 7 pt
# floor after her scale. Change PLACED_MM if the layout moves.
# 27 Nov 2026: overridable for the reconstruction (full width: F6I_DRAWN_MM=F6I_PLACED_MM=162)
DRAWN_MM = float(os.environ.get("F6I_DRAWN_MM", 170.0))
PLACED_MM = float(os.environ.get("F6I_PLACED_MM", 113.0))
K = DRAWN_MM / PLACED_MM
AXIS, LAB = PS.AXIS_PT * K, PS.LABEL_PT * K

CHROM, A, B = "chr11", 69_280_000, 69_910_000        # 630 kb, holds all 124 links and 7 genes
ELEM = (69_515_134, 69_515_634)                      # the C_p28 exemplar element
SUBS = ["Luminal", "Luminal_TamR", "HER2", "Basal"]  # top to bottom
UP, DOWN = "CCND1", "LTO1"                           # arcs above the baseline, and below it
NBIN = 1400

# BAND GEOMETRY IN MILLIMETRES, NOT FRACTIONS, BECAUSE THE TYPE SCALES. The first version fixed
# each band as a figure fraction, which is fine at one type size and wrong at another: at 1.5x the
# shared-scale note grew into the peak-tick track and the bottom margin could not hold a 1.5x tick
# label, axis label and coordinate line. The text-bearing bands are now sized in mm THAT SCALE WITH
# K and the arc track takes whatever is left, so the panel re-lays itself out if PLACED_MM changes.
H_MM = float(os.environ.get("F6I_H_MM", 92.0))
BOT_MM = 10.0 * K          # x tick labels, axis label and the coordinate line
GENE_MM = float(os.environ.get("F6I_GENE_MM", 12.0)) * K   # three rows of gene models, plus the top row's own name
COV_MM, COVGAP_MM = 6.4, 1.1   # one coverage trace; not text, so it does not scale
PEAK_MM = 2.4              # the linked-peak tick track
GAP_MM = 2.0

_cov_block = 4 * COV_MM + 3 * COVGAP_MM
GENE = (BOT_MM / H_MM, GENE_MM / H_MM)
_cov_bot = BOT_MM + GENE_MM + GAP_MM
COV_TOP = (_cov_bot + _cov_block - COV_MM) / H_MM
COV_H, COV_GAP = COV_MM / H_MM, COVGAP_MM / H_MM
_peak_bot = _cov_bot + _cov_block + GAP_MM
PEAK = (_peak_bot / H_MM, PEAK_MM / H_MM)
_arc_bot = _peak_bot + PEAK_MM + GAP_MM
ARC = (_arc_bot / H_MM, (H_MM - _arc_bot - 1.0) / H_MM)
GENE_ROWS = 3


def _check_bands():
    bands = [("arcs", ARC), ("peaks", PEAK)]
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


def links():
    df = pd.read_csv(f"{L3}/Layer3_peak2gene_links.csv")
    df = df[df.gene.isin((UP, DOWN))].copy()
    xt = df.peak.str.extract(r"(chr[^:]+):(\d+)-(\d+)")
    df["chrom"] = xt[0]
    df["mid"] = (xt[1].astype(int) + xt[2].astype(int)) // 2
    df = df[(df.chrom == CHROM) & (df["mid"] >= A) & (df["mid"] <= B)]
    return df.reset_index(drop=True)


def arc(ax, x0, x1, apex, **kw):
    """A half-ellipse from x0 to x1 peaking at `apex`. Height rises with span, so arcs nest."""
    t = np.linspace(0.0, np.pi, 160)
    cx, rx = (x0 + x1) / 2.0, abs(x1 - x0) / 2.0
    ax.plot(cx - rx * np.cos(t), apex * np.sin(t), **kw)


def build():
    _check_bands()
    os.makedirs(OUT, exist_ok=True)
    g = pd.read_csv(f"{HERE}/gtrack_genes_ccnd1.csv")
    lk = links()
    tss = {r.symbol: (r.start if r.strand == "+" else r.end) for r in g.itertuples()}

    fig = plt.figure(figsize=(PS.mm(DRAWN_MM), PS.mm(H_MM)))
    # THE SUBTYPE ROW LABELS ARE BOLD AND THE FIRST VERSION SIZED THE GUTTER AT NORMAL WEIGHT,
    # so "Luminal TamR" overran it and PS.audit reported a left-edge clip. Measure each string at
    # the weight it is actually drawn in.
    lefts = [s.replace("_", " ") for s in SUBS]
    L = max(PS.widest(fig, lefts, AXIS, weight="bold"),
            PS.widest(fig, ["linked peaks"], AXIS)) / PS.mm(DRAWN_MM) + 0.020
    R = 0.988
    W = R - L
    xs = np.linspace(A, B, NBIN) / 1e6
    xlim = (A / 1e6, B / 1e6)
    elem_mb = sum(ELEM) / 2e6

    def band(y0, h):
        ax = fig.add_axes([L, y0, W, h])
        ax.set_xlim(*xlim)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        return ax

    # -- arc track -------------------------------------------------------------------------------
    # apex height rises with span and the two genes share one normalisation, so an arc's height is
    # comparable above and below the line rather than each side being scaled to its own longest arc.
    axa = band(ARC[0], ARC[1])
    span_max = float((lk["mid"] - lk.gene.map(tss)).abs().max())
    cmin, cmax = float(lk.Correlation.min()), float(lk.Correlation.max())
    axa.set_ylim(-1.14, 1.14)
    axa.axhline(0, color=P.INK, lw=0.4, zorder=3)
    for r in lk.itertuples():
        up = r.gene == UP
        sc = (r.Correlation - cmin) / (cmax - cmin)
        is_elem = ELEM[0] <= r.mid <= ELEM[1]
        apex = (1.0 if up else -1.0) * (abs(r.mid - tss[r.gene]) / span_max) ** 0.62
        arc(axa, r.mid / 1e6, tss[r.gene] / 1e6, apex,
            color=P.RED if is_elem else (P.NAVY if up else P.GRAYLT),
            lw=0.95 if is_elem else 0.18 + 0.42 * sc,
            alpha=1.0 if is_elem else (0.26 + 0.40 * sc if up else 0.45 + 0.45 * sc),
            zorder=6 if is_elem else (4 if up else 2),
            solid_capstyle="round")
    nU, nD = int((lk.gene == UP).sum()), int((lk.gene == DOWN).sum())
    axa.text(0.004, 0.985, f"{nU} peaks linked to {UP}", transform=axa.transAxes, fontsize=AXIS,
             va="top", ha="left", color=P.NAVY, fontweight="bold")
    axa.text(0.004, 0.015, f"{nD} peaks linked to {DOWN}", transform=axa.transAxes, fontsize=AXIS,
             va="bottom", ha="left", color=P.GRAYLT, fontweight="bold")
    axa.text(0.996, 0.985, f"{CHROM}:{ELEM[0]:,}-{ELEM[1]:,}", transform=axa.transAxes,
             fontsize=AXIS, va="top", ha="right", color=P.RED)

    # -- linked-peak tick track ------------------------------------------------------------------
    axp = band(PEAK[0], PEAK[1])
    axp.set_ylim(0, 1)
    for m in sorted(set(lk["mid"])):
        is_elem = ELEM[0] <= m <= ELEM[1]
        axp.plot([m / 1e6, m / 1e6], [0.08, 0.92], color=P.RED if is_elem else P.INK,
                 lw=1.0 if is_elem else 0.45, zorder=5 if is_elem else 3,
                 solid_capstyle="butt")
    axp.text(-0.008, 0.5, "linked peaks", transform=axp.transAxes, fontsize=AXIS, ha="right",
             va="center", color=P.INK)

    # -- coverage, one row per subtype on a SHARED scale ------------------------------------------
    cov = {s: coverage(s) for s in SUBS}
    ymax = max(v.max() for v in cov.values()) * 1.06
    hcov, gap = COV_H, COV_GAP
    for i, s in enumerate(SUBS):
        y0 = COV_TOP - i * (hcov + gap)
        ax = band(y0, hcov)
        ax.set_ylim(0, ymax)
        ax.fill_between(xs, 0, cov[s], color=P.SUBTYPE[s], lw=0, zorder=3)
        ax.text(-0.008, 0.5, s.replace("_", " "), transform=ax.transAxes, fontsize=AXIS,
                ha="right", va="center", color=P.SUBTYPE[s], fontweight="bold")
        if i == 0:
            ax.text(0.996, 0.97, f"0 to {ymax:.2f}, one scale", transform=ax.transAxes,
                    fontsize=AXIS, ha="right", va="top", color=P.GRAY)
        ax.axvline(elem_mb, color=P.RED, lw=0.4, alpha=0.55, zorder=4)
    axa.axvline(elem_mb, color=P.RED, lw=0.4, alpha=0.55, zorder=1)

    # -- gene models -----------------------------------------------------------------------------
    # Two rows, assigned by walking left to right and dropping a gene to the lower row whenever its
    # span or its name would touch the one already placed on the upper row.
    axg = band(GENE[0], GENE[1])
    axg.set_ylim(0, 1)
    g = g.sort_values("start").reset_index(drop=True)
    occupied = [A - 1] * GENE_ROWS
    pad = (B - A) * 0.055 * K          # a name is wider at 1.5x, so it needs more clear run
    ys = [0.68, 0.41, 0.14][:GENE_ROWS]
    for r in g.itertuples():
        # THE FALLBACK USED TO BE "the last row", which puts every crowded gene on the bottom row
        # whatever is already there. When no row is clear, take the row that frees up soonest.
        row = next((i for i in range(GENE_ROWS) if r.start > occupied[i] + pad),
                   min(range(GENE_ROWS), key=lambda i: occupied[i]))
        occupied[row] = max(r.end, r.start + pad)
        yy = ys[row]
        lead = r.symbol in (UP, DOWN, "LOC102724265")
        col = P.NAVY if r.symbol == UP else (P.GRAY if lead else P.GRAYLT)
        s_, e_ = max(r.start, A) / 1e6, min(r.end, B) / 1e6
        axg.plot([s_, e_], [yy, yy], color=col, lw=2.0 if lead else 1.2, solid_capstyle="butt",
                 zorder=3)
        tip = e_ if r.strand == "+" else s_
        d = (B - A) / 1e6 * 0.013 * (1 if r.strand == "+" else -1)
        axg.annotate("", xy=(tip + d, yy), xytext=(tip, yy),
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=0.7, shrinkA=0, shrinkB=0))
        axg.text((s_ + e_) / 2, yy + 0.10, r.symbol, ha="center", va="bottom", fontsize=AXIS,
                 color=col, fontstyle="italic",
                 fontweight="bold" if r.symbol == UP else "normal")
    axg.axvline(elem_mb, color=P.RED, lw=0.4, alpha=0.55, zorder=1)

    # -- shared x axis ---------------------------------------------------------------------------
    axx = fig.add_axes([L, GENE[0], W, 0.001])
    axx.set_xlim(*xlim)
    axx.set_yticks([])
    for sp in ("top", "right", "left"):
        axx.spines[sp].set_visible(False)
    axx.spines["bottom"].set_linewidth(0.4)
    axx.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2)
    axx.set_xlabel(f"{CHROM} position (Mb)", fontsize=LAB, labelpad=2)
    fig.text(L, 0.030, f"{CHROM}:{A:,}-{B:,}", fontsize=AXIS, color=P.GRAY, ha="left", va="bottom")


    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F6i CCND1 browser view")
    print(f"      drawn at {DRAWN_MM:.0f} mm for placement at {PLACED_MM:.0f} mm, so type is "
          f"{K:.2f}x and prints at {AXIS/K:.1f} and {LAB/K:.1f} pt")
    PS.save(fig, f"{OUT}/F6i_ccnd1_tracks")

    ex = lk[(lk["mid"] >= ELEM[0]) & (lk["mid"] <= ELEM[1])].sort_values("Correlation",
                                                                        ascending=False)
    print(f"      {nU} links to {UP}, {nD} to {DOWN} in {CHROM}:{A:,}-{B:,}")
    print("      the exemplar element's own links, strongest first: "
          + ", ".join(f"{r.gene} r {r.Correlation:.3f}" for r in ex.itertuples()))


if __name__ == "__main__":
    build()
