#!/usr/bin/env python3
"""Figure 1b: the study workflow in three lanes, each step with a badge naming the figure that reports it. Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os
import sys

import numpy as np

V2 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "v2", "panels")
os.environ.setdefault("RECON_OUT", V2)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_new_panels import P, AX, canvas, axmm, save, FancyBboxPatch   # noqa: E402
from matplotlib.patches import Circle, Polygon, Rectangle               # noqa: E402

W, H = 162, 47.0
M = 1.2                       # clear margin on every edge
TILE_W = 23.0                 # lane tile with icon and name
LANE_H, LANE_GAP = 13.6, 1.7
GAP = 3.0                     # room for the chevron between cards
CARD_LO, CARD_HI = 3.5, 12.6  # card bottom and top within a lane
BADGE_H = 3.1

# lane colours are structural only: none is a biological colour of the palette
LANES = [
    ("atlas", "#1A2744", "#EDF0F6", "cells", [
        ("seven cohorts,\n23 states", "Fig. 1"),
        ("atlas-scale\nchecks", "Fig. 2"),
        ("held-out\ntumours", "Fig. 3"),
        ("epithelial order,\nneighbourhoods", "Fig. 4"),
    ]),
    ("sequence", "#0F6E68", "#E6F2F1", "helix", [
        ("DNA sequence\nof each state", None),
        ("ChromBPNet\nper state", "Fig. 6a"),
        ("base-level\ncontributions", None),
        ("TF-MoDISco\nmotifs", None),
        ("39-motif\nlexicon", "Fig. 6b"),
        ("motif sites,\nChIP checks", "Fig. 7"),
    ]),
    ("risk and\ngenes", "#7B2D6B", "#F5EAF2", "gene", [
        ("tumour vs normal\nwithin states", "Fig. 5a–c"),
        ("risk-variant\nenrichment", "Fig. 5d"),
        ("peak-to-gene\nlinks", "Fig. 8"),
        ("contact in\ntumours", "Fig. 9"),
        ("heritability,\ncandidate genes", "Fig. 10"),
    ]),
]


def icon(ax, kind, cx, cy, s, col="white"):
    """A small line icon drawn in a box of side s centred on (cx, cy)."""
    if kind == "cells":           # a cluster of nuclei
        r = s * 0.16
        pts = [(0, 0)] + [(np.cos(a) * s * 0.34, np.sin(a) * s * 0.34) for a in np.linspace(0, 2 * np.pi, 7)[:-1]]
        for x, y in pts:
            ax.add_patch(Circle((cx + x, cy + y), r, fc="none", ec=col, lw=0.7))
            ax.add_patch(Circle((cx + x, cy + y), r * 0.35, fc=col, lw=0))
    elif kind == "helix":         # two strands and their rungs
        t = np.linspace(-0.5, 0.5, 80)
        x = cx + t * s
        a = cy + np.sin(t * 2 * np.pi * 1.5) * s * 0.30
        b = cy - np.sin(t * 2 * np.pi * 1.5) * s * 0.30
        ax.plot(x, a, color=col, lw=0.9, solid_capstyle="round")
        ax.plot(x, b, color=col, lw=0.9, solid_capstyle="round")
        for tt in np.linspace(-0.42, 0.42, 7):
            ya = cy + np.sin(tt * 2 * np.pi * 1.5) * s * 0.30
            yb = cy - np.sin(tt * 2 * np.pi * 1.5) * s * 0.30
            if abs(ya - yb) > s * 0.12:
                ax.plot([cx + tt * s] * 2, [ya, yb], color=col, lw=0.45)
    elif kind == "gene":          # a gene with its start arrow, and a variant above an element
        y = cy - s * 0.18
        ax.plot([cx - s * 0.48, cx + s * 0.48], [y, y], color=col, lw=0.8)
        for x0, w in ((-0.05, 0.16), (0.22, 0.20)):
            ax.add_patch(Rectangle((cx + x0 * s, y - s * 0.10), w * s, s * 0.20, fc=col, lw=0))
        ax.plot([cx - s * 0.05, cx - s * 0.05, cx + s * 0.12], [y + s * 0.10, y + s * 0.30, y + s * 0.30],
                color=col, lw=0.7)
        ax.add_patch(Polygon([(cx + s * 0.12, y + s * 0.37), (cx + s * 0.22, y + s * 0.30),
                              (cx + s * 0.12, y + s * 0.23)], closed=True, fc=col, lw=0))
        ex = cx - s * 0.33
        ax.add_patch(Rectangle((ex - s * 0.08, y - s * 0.07), s * 0.16, s * 0.14, fc="none", ec=col, lw=0.6))
        ax.add_patch(Polygon([(ex, y + s * 0.42), (ex + s * 0.08, y + s * 0.34), (ex, y + s * 0.26),
                              (ex - s * 0.08, y + s * 0.34)], closed=True, fc=col, lw=0))


def main():
    fig = canvas(W, H)
    ax = axmm(fig, 0, 0, W, H)
    ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
    checks = []
    for li, (lane, col, tint, kind, cards) in enumerate(LANES):
        y0 = H - M - (li + 1) * LANE_H - li * LANE_GAP
        ax.add_patch(FancyBboxPatch((M, y0), W - 2 * M, LANE_H, boxstyle="round,pad=0,rounding_size=1.4",
                                    fc=tint, ec="none", lw=0))
        ax.add_patch(FancyBboxPatch((M, y0), TILE_W, LANE_H, boxstyle="round,pad=0,rounding_size=1.4",
                                    fc=col, ec="none", lw=0))
        icon(ax, kind, M + 5.0, y0 + LANE_H / 2, 6.2)
        t = ax.text(M + 9.6, y0 + LANE_H / 2, lane, fontsize=AX, fontweight="bold", color="white",
                    va="center", ha="left", linespacing=1.05)
        checks.append((t, M, y0, TILE_W, LANE_H, lane))
        x_start = M + TILE_W + 2.6
        n = len(cards)
        cw = (W - M - 1.6 - x_start - GAP * (n - 1)) / n
        for ci, (txt, ref) in enumerate(cards):
            x0 = x_start + ci * (cw + GAP)
            ax.add_patch(FancyBboxPatch((x0, y0 + CARD_LO), cw, CARD_HI - CARD_LO,
                                        boxstyle="round,pad=0,rounding_size=1.0", fc="white", ec=col, lw=0.5))
            mid = y0 + (CARD_LO + CARD_HI) / 2 + (0.55 if ref else 0)
            t = ax.text(x0 + cw / 2, mid, txt, fontsize=AX, ha="center", va="center", color=P.INK,
                        linespacing=1.05)
            checks.append((t, x0, y0 + CARD_LO + (1.4 if ref else 0), cw,
                           CARD_HI - CARD_LO - (1.4 if ref else 0), txt))
            if ref:
                bw = len(ref) * 1.22 + 2.6
                bx, by = x0 + cw / 2 - bw / 2, y0 + CARD_LO - BADGE_H / 2
                ax.add_patch(FancyBboxPatch((bx, by), bw, BADGE_H,
                                            boxstyle=f"round,pad=0,rounding_size={BADGE_H / 2}",
                                            fc=col, ec="white", lw=0.5))
                b = ax.text(x0 + cw / 2, by + BADGE_H / 2, ref, fontsize=AX, ha="center", va="center",
                            color="white", fontweight="bold")
                checks.append((b, bx, by - 0.3, bw, BADGE_H + 0.6, ref))
            if ci:
                cx, cy = x0 - GAP / 2, y0 + (CARD_LO + CARD_HI) / 2
                ax.add_patch(Polygon([(cx - 0.55, cy + 0.95), (cx + 0.75, cy), (cx - 0.55, cy - 0.95)],
                                     closed=True, fc=col, lw=0))
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    mm_per_px = W / fig.bbox.width
    for t, x0, y0, w, h, txt in checks:
        bb = t.get_window_extent(rend)
        l, r, b_, tp = (bb.x0 * mm_per_px, bb.x1 * mm_per_px, bb.y0 * mm_per_px, bb.y1 * mm_per_px)
        if l < x0 + 0.4 or r > x0 + w - 0.4 or b_ < y0 + 0.2 or tp > y0 + h - 0.2:
            sys.exit(f"text does not fit: {txt!r} x {l:.1f}-{r:.1f} in {x0:.1f}-{x0 + w:.1f}, "
                     f"y {b_:.1f}-{tp:.1f} in {y0:.1f}-{y0 + h:.1f}")
    return save(fig, "NF1e", "study_workflow", "NF1e study workflow, second design")


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
