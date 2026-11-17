#!/usr/bin/env python3
"""Builds panels of Figure 6 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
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
L3 = f"{ROOT}/analysis/layer3_peak2gene/outputs"
OUT = f"{HERE}/panels/e"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

MAXDIST = 250_000          # getPeak2GeneLinks maxDist, Methods_submission.md:703
BIN = 12_500               # 20 bins over the window
BOUNDARY = 100_000         # P24b: below this, contact carries no information


def load():
    d = pd.read_csv(f"{L3}/TableA7_enhancer_gene_confidence_tiers.csv", low_memory=False)
    tss = pd.read_csv(f"{ROOT}/build/annotation_rna/outputs/gene_tss.csv")
    key = dict(zip(zip(tss.symbol, tss.chr), tss.tss))
    x = d.peak.str.extract(r"(chr[^:]+):(\d+)-(\d+)")
    d["chrom"] = x[0]
    d["mid"] = (x[1].astype(int) + x[2].astype(int)) // 2
    d["linked_tss"] = [key.get((g, c), np.nan) for g, c in zip(d.linked_gene, d.chrom)]
    if d.linked_tss.isna().any():
        raise SystemExit(f"{int(d.linked_tss.isna().sum())} links have no TSS for their linked "
                         f"gene; the panel would silently drop them")
    d["dist"] = (d["mid"] - d.linked_tss).abs()
    if d.dist.max() > MAXDIST:
        raise SystemExit(f"a link reaches {d.dist.max():,} bp, beyond the {MAXDIST:,} bp maxDist "
                         f"this panel draws as a hard ceiling; check the caller's parameters")
    d["reassigned"] = d.reassigned_from_nearest.astype(str).str.upper().eq("TRUE")
    return d


def build(w_mm=50.0, h_mm=58.0):
    os.makedirs(OUT, exist_ok=True)
    d = load()
    edges = np.arange(0, MAXDIST + BIN, BIN)
    hi_re, _ = np.histogram(d.dist[d.reassigned], bins=edges)
    hi_co, _ = np.histogram(d.dist[~d.reassigned], bins=edges)
    pct = 100.0 / len(d)
    centres = (edges[:-1] + edges[1:]) / 2 / 1000.0

    fig = plt.figure(figsize=(PS.mm(w_mm), PS.mm(h_mm)))
    L = PS.widest(fig, ["250"], AXIS) / PS.mm(w_mm) + 0.155
    ax = fig.add_axes([L, 0.150, 0.975 - L, 0.800])

    bh = BIN / 1000.0 * 0.86
    ax.barh(centres, hi_co * pct, height=bh, color=P.GRAYLT, zorder=3)
    ax.barh(centres, hi_re * pct, height=bh, left=hi_co * pct, color=P.RED, zorder=3)

    # the parameter ceiling, drawn as a wall rather than left to look like the data ending
    ax.axhline(MAXDIST / 1000, color=P.INK, lw=0.8, zorder=5)
    ax.text(0.97, MAXDIST / 1000 - 4, f"{MAXDIST // 1000} kb, caller's limit",
            transform=ax.get_yaxis_transform(), fontsize=AXIS, color=P.INK, ha="right", va="top")
    ax.axhline(BOUNDARY / 1000, color=P.INK, lw=0.5, ls=(0, (2.5, 2)), zorder=4)
    ax.text(0.97, BOUNDARY / 1000 + 4, f"100 kb, {100 * (d.dist > BOUNDARY).mean():.0f}% above",
            transform=ax.get_yaxis_transform(), fontsize=AXIS, color=P.INK, ha="right",
            va="bottom")

    ax.set_ylim(0, MAXDIST / 1000 * 1.035)
    ax.set_xlim(0, max(hi_co + hi_re) * pct * 1.06)
    ax.set_yticks([0, 50, 100, 150, 200, 250])
    frame(ax, "% of links", "peak to linked gene (kb)")

    med_re = d.dist[d.reassigned].median() / 1000
    med_co = d.dist[~d.reassigned].median() / 1000
    ax.text(0.97, 0.895, f"reassigned\nmedian {med_re:.0f} kb", transform=ax.transAxes,
            fontsize=AXIS, color=P.RED, ha="right", va="top", fontweight="bold", linespacing=1.15)
    ax.text(0.97, 0.745, f"nearest gene\nmedian {med_co:.0f} kb", transform=ax.transAxes,
            fontsize=AXIS, color=P.GRAY, ha="right", va="top", fontweight="bold", linespacing=1.15)

    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F6e link range")
    PS.save(fig, f"{OUT}/F6e_link_range")
    print(f"      median {d.dist.median()/1000:.0f} kb, quartiles {d.dist.quantile(.25)/1000:.0f} "
          f"and {d.dist.quantile(.75)/1000:.0f} kb; {100*(d.dist>BOUNDARY).mean():.1f}% beyond "
          f"100 kb; {d.reassigned.sum():,} of {len(d):,} reassigned")


def frame(ax, xlab=None, ylab=None):
    if xlab: ax.set_xlabel(xlab, fontsize=LAB, labelpad=2)
    if ylab: ax.set_ylabel(ylab, fontsize=LAB, labelpad=2)
    ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.4)


if __name__ == "__main__":
    a = [float(v) for v in sys.argv[1:]]
    build(*(a or []))
