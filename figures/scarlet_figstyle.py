"""SCARLET figure style — the journal-figure rules, enforced in one place. Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import scarlet_palette as P

# Genome Biology single column is 85 mm, double 174 mm. Work in inches.
COL1, COL2 = 85 / 25.4, 174 / 25.4

BASE = {
    "font.family": "DejaVu Sans",
    "font.size": 7,
    "axes.labelsize": 7,
    "axes.titlesize": 7.5,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    "legend.frameon": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "xtick.major.size": 2.6,
    "ytick.major.size": 2.6,
    "axes.labelcolor": P.NAVY,
    "text.color": P.NAVY,
    "xtick.color": P.NAVY,
    "ytick.color": P.NAVY,
    "axes.edgecolor": "#4A4A4A",
    "lines.linewidth": 1.1,
    "savefig.dpi": 400,
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,          # editable text in the PDF, which BMC production asks for
    "ps.fonttype": 42,
}


def use():
    plt.rcParams.update(BASE)


# PANEL LETTER CASE IS NOT A PREFERENCE. writing/figures/FIGURE_LEGENDS.md sets it: Figure 1 is
# lettered A to F, Figures S1 and S2 are lettered a to d. MAIN FIGURES ARE UPPERCASE,
# SUPPLEMENTARY FIGURES ARE LOWERCASE. Use main_letters / supp_letters rather than typing either.
def main_letters(n):
    return [chr(ord("A") + i) for i in range(n)]


def supp_letters(n):
    return [chr(ord("a") + i) for i in range(n)]


def letter(ax, ch, dx_in=0.46, dy_in=0.06):
    """Lowercase bold panel letter, outside the axes at top left. Gao's convention.

    Placed in FIGURE inches rather than axes fractions. An axes-fraction offset has to be guessed
    per panel, and the guess depends on how wide that panel's tick labels happen to be, so a panel
    with long category labels pushes its own letter off the canvas. That is exactly what happened
    to panel a of Figure 6 on the first rebuild. Inches from the axes edge are the same for every
    panel, and the result is clamped inside the figure so a letter can never be lost."""
    fig = ax.figure
    fw, fh = fig.get_size_inches()
    bb = ax.get_position()
    x = max(0.004, bb.x0 - dx_in / fw)
    y = min(0.995, bb.y1 + dy_in / fh)
    fig.text(x, y, ch, fontsize=9, fontweight="bold", color=P.NAVY, va="bottom", ha="left")


def tint(hexcol, frac=0.45):
    """A lighter shade of a LOCKED palette colour, blended toward white.

    Exists so no figure ever invents a hex. The 16 September rebuild picked its own blues and
    greens instead of importing scarlet_palette, which is why the set stopped looking like the
    rest of SCARLET. Every colour in a figure must come from scarlet_palette, optionally passed
    through here when a second shade of the same hue is needed (gained against lost, say)."""
    h = hexcol.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    m = lambda c: int(round(c + (255 - c) * frac))
    return f"#{m(r):02X}{m(g):02X}{m(b):02X}"


# COLOUR MEANING IS RESERVED. FIGURE_DESIGN_SPEC.md PART 1 rule 1 locks one master palette and
# assigns each family a job: Subtype hues mean subtype, Dataset and Platform hues mean those, and
# a signed quantity uses the diverging blue-white-red scale, "learned once". So a subtype hue must
# never be reused to encode something that is not a subtype. Panel D of Figure 2 did exactly that
# on 17 September, colouring significance classes with the HER2 amber and the TamR purple, which
# reads as though those points are HER2 and TamR tests. These are the colours for a categorical
# variable that is NOT one of the locked families.
DIV_LOSS = "#2C5F8A"     # the diverging scale's low end: down, lost, closed
DIV_GAIN = "#8A1B2E"     # its high end: up, gained, opened
NEUTRAL = P.NAVY         # structural emphasis, per PLOT_GUIDELINES "not for encoding continuous data"
MUTED = P.GRAYLT         # background cloud


def check_locked(colours):
    """Refuse a colour that is not in scarlet_palette or a tint of one. Called by figure scripts."""
    locked = set()
    for name in ("SUBTYPE", "DATASET", "PLATFORM", "TISSUE", "COMPARTMENT", "IMMUNE", "CELLTYPE"):
        locked |= {v.upper() for v in getattr(P, name).values()}
    locked |= {getattr(P, n).upper() for n in ("NAVY", "RED", "REDLT", "INK", "GRAY", "GRAYLT")}
    locked |= {DIV_LOSS.upper(), DIV_GAIN.upper()}
    allowed = locked | {tint(c).upper() for c in locked} | {tint(c, 0.6).upper() for c in locked}
    bad = [c for c in colours if c.upper() not in allowed]
    if bad:
        raise SystemExit(f"colours not from scarlet_palette: {bad}")


def header(ax, text, pad=5):
    """A short neutral label naming what is plotted. Never an argument, never bold."""
    ax.set_title(text, loc="left", fontsize=7.5, fontweight="normal", color=P.NAVY, pad=pad)


def zero_line(ax, x=True, value=0.0):
    (ax.axvline if x else ax.axhline)(value, color="#4A4A4A", lw=0.7, zorder=0)


def threshold(ax, value, x=False, label=None):
    """A dashed significance threshold, the way Gao marks |Z| > 3 in Figure 5a."""
    fn = ax.axvline if x else ax.axhline
    for v in ({value, -value} if value else {0.0}):
        fn(v, color=P.GRAY, lw=0.7, ls=(0, (3, 2)), zorder=0)
    if label:
        ax.text(0.995, 0.02, label, transform=ax.transAxes, fontsize=6, color=P.GRAY,
                ha="right", va="bottom")


def stars(p):
    """Gao Figure 5e uses ns / * / ** / *** rather than a printed p."""
    return "ns" if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 1e-3 else "***"


def save(fig, outdir, stem, note=""):
    os.makedirs(outdir, exist_ok=True)
    png = f"{outdir}/{stem}.png"
    fig.savefig(png)
    fig.savefig(png.replace(".png", ".pdf"))
    plt.close(fig)
    w, h = fig.get_size_inches()
    print(f"saved {stem}  {w * 25.4:.0f} x {h * 25.4:.0f} mm"
          f"  ({'double' if w > COL1 * 1.2 else 'single'} column)")
    if note:
        print(f"  {note}")
    return png
