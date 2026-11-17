#!/usr/bin/env python3
"""Print-size geometry for Genome Biology figures. Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os

import matplotlib as mpl
import matplotlib.pyplot as plt

MM = 25.4
FULL_MM, HALF_MM, ARTWORK_MAX_MM = 170.0, 85.0, 195.0
FULL, HALF, ARTWORK_MAX = FULL_MM / MM, HALF_MM / MM, ARTWORK_MAX_MM / MM

AXIS_PT, LABEL_PT, MIN_LINE_PT = 7.0, 8.0, 0.4   # our floor; the journal's only line rule is > 0.25 pt


def mm(x):
    """Millimetres to inches, for figsize."""
    return x / MM


def cols(n, total_mm=FULL_MM, gap_mm=3.0):
    """Width in inches of one panel in a row of n across a total_mm-wide figure."""
    return (total_mm - gap_mm * (n - 1)) / n / MM


def text_in(fig, s, fontsize, weight="normal", style="normal", rotation=0):
    """Measured width and height of a string, in inches, on this figure's renderer."""
    t = fig.text(0, 0, s, fontsize=fontsize, fontweight=weight, style=style, rotation=rotation)
    fig.canvas.draw()
    bb = t.get_window_extent(renderer=fig.canvas.get_renderer())
    t.remove()
    return bb.width / fig.dpi, bb.height / fig.dpi


def widest(fig, strings, fontsize, **kw):
    return max(text_in(fig, s, fontsize, **kw)[0] for s in strings) if strings else 0.0


def audit(fig, sizes, label=""):
    """Print every font size against the floor. The canvas IS the page, so pt is pt."""
    w, h = fig.get_size_inches()
    print(f"  {label}: {w*MM:.0f} x {h*MM:.0f} mm at print size, no rescale")
    bad = [f"{k} {v:.1f} pt" for k, v in sorted(sizes.items(), key=lambda x: x[1]) if v < AXIS_PT]
    for k, v in sorted(sizes.items(), key=lambda x: x[1]):
        print(f"      {k:26} {v:4.1f} pt{'   <-- BELOW OUR 7 pt FLOOR' if v < AXIS_PT else ''}")
    # never failed to fit, so a stacked-height number is noise she has told the project to stop
    # printing. WIDTH and POINT SIZE still matter, because the panels are drawn at print size and
    # the point sizes in the script are the point sizes on the page. ARTWORK_MAX_MM is kept as a
    # constant because other code imports it; nothing warns on it.
    return not bad


def bleed(fig, tol=2):
    """Which canvas edges have ink within `tol` pixels of them, i.e. what is being cropped.

    Drawing at a fixed print width means anything that overruns is silently clipped rather than
    expanding the canvas, and a clipped axis number or key is invisible on screen and obvious in
    print. Two panels shipped with a cut tick label before this existed. Rendering once and reading
    the border pixels catches every cause at once: tick labels centred on the last tick, value
    labels past the data limit, legends, rotated text.
    """
    import numpy as np
    fig.canvas.draw()
    a = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
    ink = a.sum(2) < 720
    hit = []
    if ink[:tol + 1, :].any(): hit.append("top")
    if ink[-(tol + 1):, :].any(): hit.append("bottom")
    if ink[:, :tol + 1].any(): hit.append("left")
    if ink[:, -(tol + 1):].any(): hit.append("right")
    return hit


def save(fig, stem, exts=("png", "pdf", "svg"), dpi=600, allow_bleed=()):
    """No bbox_inches='tight' anywhere: it changes the width and undoes the whole point."""
    b = [e for e in bleed(fig) if e not in allow_bleed]
    if b:
        print(f"      CLIPPED AT THE {', '.join(b).upper()} EDGE of {os.path.basename(stem)}; "
              f"something is being cropped")
    for ext in exts:
        fig.savefig(f"{stem}.{ext}", dpi=dpi,
                    facecolor="white" if ext == "png" else "none")
    plt.close(fig)
    return not b


RC = {"font.family": "sans-serif",
      "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
      "pdf.fonttype": 42,          # embed as TrueType, not Type 3: "all fonts must be embedded"
      "ps.fonttype": 42,
      "svg.fonttype": "none"}
