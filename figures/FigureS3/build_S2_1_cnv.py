#!/usr/bin/env python3
"""Builds panels of Figure S3 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv
import os
import sys

import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import scarlet_palette as P          # noqa: E402
import scarlet_figstyle as FSTY      # noqa: E402
import printsize as PS               # noqa: E402

mpl.rcParams.update(PS.RC)
CNV = f"{ROOT}/analysis/cnv_malignancy/outputs"
OUT = os.environ.get("S21_OUT", os.path.dirname(os.path.abspath(__file__)) + "/panels")  # 27 Nov 2026

VER = "v5"        # bin-level tables for a to d, pulled from MeluXina 10 October
VER_E = "v5"      # per-cell scores for e

W = PS.FULL       # 170 mm, every panel is full width

# Every size in this file is a size on the page. 7 pt is the floor, 8 pt for an axis label.
FS = {"chromosome number": 7.0, "gene name": 7.0, "tick label": 7.0, "axis label": 8.0,
      "key": 7.0, "colourbar label": 7.0, "value in cell": 7.0, "sub-panel name": 7.5}

# Rule 4: signed copy number is diverging, blue = loss, red = gain, WHITE pinned at the midpoint.
# The endpoints are figstyle's, not retyped, so this scale and every other signed scale in SCARLET
# are the same two colours.
CNVCMAP = LinearSegmentedColormap.from_list("cnv", [FSTY.DIV_LOSS, "#FFFFFF", FSTY.DIV_GAIN])
# Sequential, for a quantity that is zero-bounded rather than signed. Built from the same gain
# endpoint so it cannot drift away from the diverging scale beside it.
GAINCMAP = LinearSegmentedColormap.from_list("gain", ["#FFFFFF", FSTY.tint(FSTY.DIV_GAIN, 0.45),
                                                      FSTY.DIV_GAIN])

COMPCOL = {"malignant_epi": P.RED, "normal_epi": P.SUBTYPE["Normal"], "immune": P.NAVY}
COMPLAB = {"malignant_epi": "Malignant epi", "normal_epi": "Normal epi", "immune": "Immune"}
FSTY.check_locked([P.RED, P.SUBTYPE["Normal"], P.NAVY, P.GRAY, FSTY.DIV_LOSS, FSTY.DIV_GAIN])

# hg38 positions. Same panel as the producing R script, so the figure and the oncogene tables name
# the same loci. ESR1 is listed because panel a annotates it on the profile; it has no 1 Mb bin in
# the common set, so panels b to d drop it on their own, which is why they show fewer genes.
ONC = {"MYC": ("chr8", 127735434), "ERBB2": ("chr17", 39688094), "CCND1": ("chr11", 69641156),
       "ZNF703": ("chr8", 37519305), "FGFR1": ("chr8", 38428061), "ESR1": ("chr6", 151656000),
       "GATA3": ("chr10", 8045000), "CCNE1": ("chr19", 29811000), "MDM2": ("chr12", 68808000),
       "EGFR": ("chr7", 55019017)}
CHRS = [f"chr{i}" for i in range(1, 23)]

# Measured malignant-epithelial gain rate per oncogene, used ONLY to decide which label survives
# when a panel is too narrow to carry them all. Read from the table rather than typed, so it
# cannot drift from panel d.
GAIN_RATE = {r["gene"]: float(r["pct_gain"])
             for r in csv.DictReader(open(f"{CNV}/cnv_oncogene_by_compartment_{VER}.csv"))
             if r["compartment"] == "malignant_epi"}


# ----------------------------------------------------------------------------- shared loaders
def load_matrix(path):
    """A bins x columns table with seq/start/coordkey leading. Returns seq, start, colnames, M."""
    rows = list(csv.reader(open(path)))
    hdr, body = rows[0], rows[1:]
    iseq, ist = hdr.index("seq"), hdr.index("start")
    seq = np.array([r[iseq] for r in body])
    start = np.array([float(r[ist]) for r in body])
    cols = [c for c in hdr if c not in ("key", "coordkey", "seq", "start")]
    ci = [hdr.index(c) for c in cols]
    M = np.array([[float(r[j]) for j in ci] for r in body])
    return seq, start, cols, M


def chr_layout(seq, start):
    """Row order that runs chr1 to chr22, the boundary index after each, and a centre per chr."""
    idx, bounds, ticks = [], [], []
    for c in CHRS:
        w = np.where(seq == c)[0]
        if not len(w):
            continue
        w = w[np.argsort(start[w])]
        idx.extend(w.tolist())
        bounds.append(len(idx))
        ticks.append((len(idx) - len(w) / 2, c.replace("chr", "")))
    return np.array(idx), bounds, ticks


def onc_columns(seq, start, idx):
    """Column index of the 1 Mb bin covering each oncogene, in the reordered matrix."""
    so, to = seq[idx], start[idx]
    pos = {}
    for g, (c, p) in ONC.items():
        w = np.where((so == c) & (to <= p) & (p < to + 1e6))[0]
        if len(w):
            pos[g] = w[0]
    return pos


def merge_near(points, min_sep, quiet=False):
    """Group (x, name) pairs closer together than `min_sep` into one comma-joined label.

    ZNF703 and FGFR1 are 0.9 Mb apart. On a 143 mm genome axis that is four hundredths of a
    millimetre, so two names and two guide lines claim a resolution the panel does not have, and
    the two names simply print on top of each other. One label at one line is legible and is how
    the 8p11-12 amplicon is usually reported. The grouping is COMPUTED, so a change to the gene
    list cannot quietly reintroduce the collision.
    """
    groups = []
    for x, g in sorted(points):
        if groups and x - groups[-1][-1][0] <= min_sep:
            groups[-1].append((x, g))
        else:
            groups.append([(x, g)])
    # STACKED, not comma-joined. These labels are drawn rotated upright, so the band above the
    # axes has to be as tall as the longest label is LONG. "ZNF703, FGFR1" on one line is 19 mm of
    # furniture at 7 pt; the same two names on two lines is 9 mm, because the band then only has to
    # clear "ZNF703". It costs about 2 mm of width where nothing else is competing for it, and it
    # took 8 mm off panel a's height.
    out = [(float(np.mean([x for x, _ in q])), "\n".join(g for _, g in q)) for q in groups]
    if len(out) < len(points) and not quiet:
        print("  merged co-located labels: "
              + "; ".join(n.replace("\n", " + ") for _, n in out if "\n" in n))
    return out


def gene_labels_for(pos, n_cols):
    return [n for _, n in merge_near([(v, k) for k, v in pos.items()], n_cols * 0.01, quiet=True)]


def genes_that_fit(pos, n_cols, aw_in):
    """Co-located genes merged, then any label that STILL would not fit is dropped, not squeezed.

    Two different problems, and conflating them is what made the first 85 mm build unreadable.
    MERGING is for genes at the same locus: ZNF703 and FGFR1 are 0.9 Mb apart and belong on one
    label. DROPPING is for genes at different loci that the panel is simply too narrow to label
    separately: at 85 mm the axis is 68 mm and nine rotated names need 2.4 mm each with clear air
    between, which ESR1, EGFR and the 8p amplicon do not have. Merging those would be WRONG,
    because ESR1 and EGFR are on different chromosomes and one label spanning both would assert a
    locus that does not exist. So co-located names merge, and the rest are kept greedily from the
    left, each one only if it clears the last kept label. At 170 mm nothing is dropped.
    """
    probe = plt.figure(figsize=(4, 1), dpi=300)
    marks = merge_near([(v, k) for k, v in pos.items()], n_cols * 0.01, quiet=True)
    need = {n: PS.text_in(probe, n.split("\n")[0], FS["gene name"], style="italic")[1] * 1.25
            for _, n in marks}
    plt.close(probe)
    # WHICH ONE SURVIVES A COLLISION IS DECIDED BY SIGNAL, NOT BY POSITION. A left-to-right greedy
    # pass dropped MYC, the strongest locus on the panel at 30.6% of malignant-epithelial nuclei
    # gained, because the 8p amplicon label happens to sit just to its left. Candidates are
    # therefore ranked by their measured gain rate from cnv_oncogene_by_compartment, strongest
    # first, and each is placed only if it clears everything already placed. MYC can no longer
    # lose to a weaker neighbour.
    rate = {n: max(GAIN_RATE.get(g, 0.0) for g in n.split("\n")) for _, n in marks}
    placed = []
    for x, name in sorted(marks, key=lambda m: -rate[m[1]]):
        if all(abs(x - px) / n_cols * aw_in >= max(need[name], need[pn])
               for px, pn in placed):
            placed.append((x, name))
    kept = sorted(placed)
    dropped = [n.replace("\n", "+") for _, n in marks if (n not in [k[1] for k in kept])]
    if dropped:
        print(f"  oncogene labels dropped, no room at this width: {', '.join(dropped)}")
    return kept


def gene_strip(ax, pos, n_cols, y_in, aw_in):
    """Oncogene names ABOVE the axes, in their own band, with a guide line down onto the data.

    The screen-size versions placed these inside the axes at a hand-picked y and staggered every
    other one to stop them colliding. At 170 mm there is not enough room inside the axes for that,
    and a stagger makes a reader check twice which line belongs to which name. A dedicated band
    above the data means every name sits on one baseline and nothing overlaps the heatmap.
    """
    for x, name in genes_that_fit(pos, n_cols, aw_in):
        ax.annotate(name, xy=(x, 1.0), xycoords=("data", "axes fraction"),
                    xytext=(0, y_in * 72), textcoords="offset points",
                    rotation=90, ha="center", va="bottom", clip_on=False, linespacing=0.95,
                    fontsize=FS["gene name"], fontstyle="italic", color=P.NAVY)
        ax.axvline(x, color=P.NAVY, lw=0.3, ls=(0, (1, 1.6)), alpha=0.55, zorder=4)


def chr_axis(ax, ticks, bounds, aw_in, fontsize, h_chr, band_h_in=None):
    """Alternating chromosome bands under the axes, with numbers on ONE row where they fit.

    She is right that it looked wrong, and widening is not the escape: chr21 holds 0.9% of the
    genome, so a 3.1 mm label needs 290 mm of axis, and a panel drawn wider than the column it
    prints in just shrinks its own type back below the 7 pt floor. The constraint is real and no
    width inside a journal page clears it.

    So the chromosomes are delimited by a strip of alternating grey bands, which is the karyotype
    convention, and the numbers label the ones with room. Every chromosome is still visibly
    separated and countable; only the smallest two or three lose their printed number. That reads
    as a deliberate axis rather than as something that broke.
    """
    probe = plt.figure(figsize=(4, 1), dpi=300)
    w_lab = [PS.text_in(probe, t[1], fontsize)[0] for t in ticks]
    plt.close(probe)
    n_cols, spans, prev = bounds[-1], [], 0
    for b in bounds:
        spans.append((b - prev) / n_cols * aw_in)
        prev = b

    ax.set_xticks([])
    # get_xaxis_transform reads y as a FRACTION OF THE AXES HEIGHT, so an inch value passed
    # straight in makes the band scale with the panel: the same 1.3 mm came out 1.7 mm on the
    # 34 mm panel and 2.7 mm on the 52 mm one, where it swallowed the numbers underneath it.
    # Convert through this axes' own height.
    ah_in = ax.get_position().height * ax.figure.get_size_inches()[1]
    bh_in = band_h_in if band_h_in is not None else PS.mm(1.3)
    bh, y0 = bh_in / ah_in, -PS.mm(0.7) / ah_in
    prev = 0
    for k, (b, (x, lab)) in enumerate(zip(bounds, ticks)):
        ax.add_patch(mpl.patches.Rectangle(
            (prev, y0 - bh), b - prev, bh, transform=ax.get_xaxis_transform(),
            facecolor=(P.GRAYLT if k % 2 else FSTY.tint(P.GRAYLT, 0.55)),
            edgecolor="none", clip_on=False, zorder=5))
        prev = b
    # 27 Nov 2026: STILL ONE ROW, BUT NO LONGER ONLY THE CHROMOSOMES WIDE ENOUGH FOR THEIR OWN
    # NUMBER. A number may overhang its band into an unlabelled neighbour, so after chr12 the small
    # chromosomes are numbered alternately instead of not at all; a label is drawn only if it clears
    # the previous label by 0.5 mm. Bands still delimit every chromosome.
    upi = n_cols / aw_in                                   # columns per inch along the axis
    last_right, keep = -1e9, []
    for (x, lab), w in zip(ticks, w_lab):
        left_, right_ = x - w / 2 * upi, x + w / 2 * upi
        if left_ >= last_right + PS.mm(0.5) * upi and left_ >= -0.2 * w * upi and right_ <= n_cols + 0.2 * w * upi:
            keep.append(lab); last_right = right_
    shown = 0
    for (x, lab), sp, w in zip(ticks, spans, w_lab):
        if lab not in keep:
            continue
        shown += 1
        ax.annotate(lab, xy=(x, 0), xycoords=("data", "axes fraction"),
                    xytext=(0, -(PS.mm(0.7) + bh_in + PS.mm(0.8)) * 72),
                    textcoords="offset points",
                    ha="center", va="top", clip_on=False, fontsize=fontsize, color=P.GRAY)
    unl = [t[1] for t in ticks if t[1] not in keep]
    print(f"  chromosome axis: {len(ticks)} bands, {shown} numbered on one row"
          + (f", too narrow to number: {', '.join(unl)}" if unl else ""))
    return bh_in + PS.mm(1.3)


def heatmap_frame(left_names, n_label, gene_labs, ah_mm, width=None, xlab_lines=1):
    """Measured margins for the two genome heatmaps, so neither crops nor overlaps itself.

    Everything outside the data area is rotated text whose size depends on what it says, so each
    is measured on a real renderer rather than guessed. Guessing is what put the nuclei count on
    top of the compartment names on the first build of panel b.
    """
    wfig = W if width is None else width
    probe = plt.figure(figsize=(wfig, PS.mm(60)), dpi=300)
    w_n = PS.text_in(probe, n_label, FS["axis label"], rotation=90)[0] if n_label else 0.0
    w_cmp = max([PS.text_in(probe, t, FS["tick label"], rotation=90)[0] for t in left_names]
                or [0.0])
    h_gene = max(PS.text_in(probe, ln, FS["gene name"], style="italic", rotation=90)[1]
                 for t in gene_labs for ln in t.split("\n"))
    h_chr = PS.text_in(probe, "22", FS["chromosome number"])[1]
    h_xlab = PS.text_in(probe, "chromosome", FS["axis label"])[1] * xlab_lines
    w_cb = PS.widest(probe, ["diploid"], FS["colourbar label"])
    plt.close(probe)
    strip = PS.mm(2.2) if left_names else 0.0
    gap_n = PS.mm(1.4) if n_label else 0.0
    gap_s = (PS.mm(1.0) + strip + PS.mm(1.2)) if left_names else PS.mm(1.2)
    left = PS.mm(1.0) + w_n + gap_n + w_cmp + gap_s
    right = PS.mm(2.0) + PS.mm(1.8) + PS.mm(1.0) + w_cb + PS.mm(1.4)
    top = h_gene + PS.mm(2.0)
    bottom = PS.mm(1.2) + h_xlab + PS.mm(1.4) + h_chr + PS.mm(1.3) + PS.mm(2.6)
    ah = PS.mm(ah_mm)
    return dict(left=left, right=right, top=top, bottom=bottom, ah=ah, strip=strip, W=wfig,
                h_chr=h_chr,
                H=top + ah + bottom, aw=wfig - left - right, w_n=w_n, w_cmp=w_cmp)


def chr_dividers(ax, bounds):
    for b in bounds[:-1]:
        ax.axvline(b, color="white", lw=0.4, zorder=3)


def cbar(fig, im, rect, ticks, labels, label):
    cax = fig.add_axes(rect)
    cb = fig.colorbar(im, cax=cax, ticks=ticks)
    cb.ax.set_yticklabels(labels, fontsize=FS["colourbar label"], color=P.NAVY)
    cb.ax.tick_params(length=1.8, width=0.6, color=P.NAVY, pad=1.5)
    cb.outline.set_linewidth(0.5)
    cb.outline.set_edgecolor("#4A4A4A")
    cb.set_label(label, fontsize=FS["colourbar label"], color=P.NAVY, labelpad=2)
    return cb


# ----------------------------------------------------------------------------- a, genome profile
def panel_a():
    prof = list(csv.DictReader(open(f"{CNV}/atlas_pseudobulk_profile_{VER}.csv")))

    def series(group):
        d = [(float(r["gpos"]), float(r["mean_state"]), r["seq"], float(r["start"]),
              float(r["off"])) for r in prof if r["group"] == group]
        d.sort()
        return d

    mal, nor = series("malignant_epi"), series("normal_epi")
    gx = np.array([p[0] for p in mal])
    my = np.array([p[1] for p in mal])
    ny = np.array([p[1] for p in nor])

    # The smoothing window is DERIVED from the modal bin step, not fixed. A fixed 7-bin window meant
    # 700 kb on the 100 kb v3 grid and would mean 7 Mb on this 1 Mb one, which flattens every focal
    # amplicon the panel exists to show.
    c1 = sorted(p[3] for p in mal if p[2] == "chr1")
    steps = [b - a for a, b in zip(c1, c1[1:]) if b > a]
    BIN = int(min(steps)) if steps else 1_000_000
    win = max(1, int(round(1_000_000 / BIN)))
    smooth = (lambda y: y) if win <= 1 else (lambda y: np.convolve(y, np.ones(win) / win, "same"))
    ms, ns = smooth(my), smooth(ny)
    print(f"  bin step {BIN:,} bp, smoothing window {win} bins = {win * BIN:,} bp")

    chr_off, chr_max = {}, {}
    for r in prof:
        s = r["seq"]
        chr_off[s] = float(r["off"])
        chr_max[s] = max(chr_max.get(s, 0), float(r["start"]))
    order = [c for c in CHRS if c in chr_off]

    # LIMITS COME FROM THE DATA, with a little headroom, not from hand-picked numbers. The screen
    # version used a fixed 0.80 to 1.26 while malignant epithelium runs 0.733 to 1.342, so the 1q
    # and 8q peaks and the deepest losses were both flat against the frame and read as plateaus.
    lo = min(ms.min(), ns.min())
    hi = max(ms.max(), ns.max())
    pad_y = (hi - lo) * 0.04
    ylo, yhi = lo - pad_y, hi + pad_y

    # THE NAME BAND IS MEASURED, NOT GUESSED. "ZNF703, FGFR1" rotated upright is 19 mm tall at
    # 7 pt, nearly twice the 10 mm a guessed band gave it, and the overflow is silent: drawing at
    # a fixed canvas width means anything that overruns is cropped rather than expanding the page.
    # printsize.bleed caught it. Measuring the longest label on this figure's own renderer means a
    # longer gene name in future cannot reintroduce the crop.
    # ONE merge, the shared helper, not a second copy of the same logic. Panel a used to carry its
    # own inline grouping and its own join, so when the merged labels were changed to stack on two
    # lines the helper changed and panel a did not. Two implementations of one rule is how that
    # happens.
    pts = [((pos + chr_off[c]) / 1e6, g) for g, (c, pos) in ONC.items() if c in chr_off]
    marks = merge_near(pts, (gx.max() - gx.min()) * 0.01)
    labels = [n for _, n in marks]

    probe = plt.figure(figsize=(W, PS.mm(60)), dpi=300)
    # ROTATED TEXT: text_in returns (width, height) of the drawn box, so for a 90-degree label the
    # dimension that matters is [1], the height. Taking [0], which is what `widest` returns, gives
    # the glyph height instead of the string length and under-reserves the band by about half.
    h_name = max(PS.text_in(probe, ln, FS["gene name"], style="italic", rotation=90)[1]
                 for t in labels for ln in t.split("\n"))
    h_key = PS.text_in(probe, "malignant epithelial, gain", FS["key"])[1]
    w_ytick = PS.widest(probe, ["0.8", "1.3"], FS["tick label"])
    w_ylab = PS.text_in(probe, "mean copy-number state", FS["axis label"], rotation=90)[0] * 2
    h_chr = PS.text_in(probe, "22", FS["chromosome number"])[1]
    h_xlab = PS.text_in(probe, "chromosome", FS["axis label"])[1]
    plt.close(probe)

    left = PS.mm(1.0) + w_ylab + PS.mm(1.0) + w_ytick + PS.mm(1.4)   # 2-line y label, then ticks
    right = PS.mm(1.6)
    keyh = h_key + PS.mm(1.8)
    top = keyh + h_name + PS.mm(2.2)
    bottom = PS.mm(1.2) + h_xlab + PS.mm(1.4) + h_chr + PS.mm(1.3) + PS.mm(2.6)
    # width. A genome profile is read across, not up: the shape of 1q, 8q and 17q is just as
    # legible in 26 mm, and the four y ticks still resolve.
    ah = PS.mm(26.0)
    H = top + ah + bottom
    aw = W - left - right
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])

    for i, c in enumerate(order):
        x0, x1 = chr_off[c] / 1e6, (chr_off[c] + chr_max[c]) / 1e6
        if i % 2 == 0:
            ax.axvspan(x0, x1, color=FSTY.tint(P.GRAYLT, 0.80), lw=0, zorder=0)
    ax.axhline(1.0, color="#4A4A4A", lw=0.6, ls=(0, (1.5, 1.5)), zorder=1)
    ax.fill_between(gx, 1.0, ms, where=ms >= 1.0, color=FSTY.DIV_GAIN, alpha=0.85, lw=0,
                    zorder=2, interpolate=True)
    ax.fill_between(gx, 1.0, ms, where=ms < 1.0, color=FSTY.DIV_LOSS, alpha=0.85, lw=0,
                    zorder=2, interpolate=True)
    ax.plot(gx, ms, color=FSTY.DIV_GAIN, lw=0.4, zorder=3)
    ax.plot(gx, ns, color=P.GRAY, lw=0.7, zorder=3)

    ax.set_ylim(ylo, yhi)
    ax.set_xlim(gx.min(), gx.max())
    ax.set_yticks([t for t in (0.8, 0.9, 1.0, 1.1, 1.2, 1.3) if ylo < t < yhi])
    ax.tick_params(labelsize=FS["tick label"], length=2.2, width=0.6, pad=1.6,
                   labelcolor=P.NAVY)
    ax.set_xticks([])
    ax.set_ylabel("mean copy-number state\n(1 = diploid)", fontsize=FS["axis label"],
                  color=P.NAVY, labelpad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_linewidth(0.7)
    ax.spines["bottom"].set_linewidth(0.7)

    # Chromosome numbers, through the SAME helper the two heatmaps use, so all three panels stagger
    # or not for the same reason. chr21 and chr22 occupy 1.6 and 2.3 mm of a 143 mm genome axis
    # against a 3.1 mm label, so even at full width one row ran "20 21 22" together.
    a_ticks, a_bounds, acc = [], [], 0
    for c in order:
        n = int(round(chr_max[c] / 1e6))
        a_ticks.append(((chr_off[c] + chr_max[c] / 2) / 1e6, c.replace("chr", "")))
        acc += n
        a_bounds.append(acc)
    chr_axis(ax, a_ticks, a_bounds, aw, FS["chromosome number"], h_chr)
    fig.text((left + aw / 2) / W, PS.mm(1.1) / H, "chromosome", ha="center", va="bottom",
             fontsize=FS["axis label"], color=P.NAVY)

    # ONCOGENE NAMES, MERGED WHERE THEY CANNOT BE TOLD APART AT THIS WIDTH. ZNF703 and FGFR1 are
    # 0.9 Mb apart, which on a 143 mm genome axis is four hundredths of a millimetre, so two
    # separate names and two separate guide lines claim a resolution the panel does not have.
    # They are one label at one line, which is also how the 8p11-12 amplicon is usually reported.
    # The merge is computed, not hard-coded, so a change to the gene list cannot reintroduce the
    # collision silently.
    for xg, name in marks:
        ax.axvline(xg, color=P.NAVY, lw=0.35, ls=(0, (1, 1.6)), alpha=0.55, zorder=4)
        ax.annotate(name, xy=(xg, 1.0), xycoords=("data", "axes fraction"),
                    xytext=(0, PS.mm(1.0) * 72), textcoords="offset points",
                    rotation=90, ha="center", va="bottom", clip_on=False, linespacing=0.95,
                    fontsize=FS["gene name"], fontstyle="italic", color=P.NAVY)

    # The key sits on its own line above everything, in figure coordinates. Inside the axes it
    # covered the 12q and 13q losses, which are data.
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=FSTY.DIV_GAIN, alpha=0.85, label="malignant epithelial, gain"),
                        Patch(color=FSTY.DIV_LOSS, alpha=0.85, label="malignant epithelial, loss"),
                        plt.Line2D([], [], color=P.GRAY, lw=0.9, label="normal epithelial")],
               fontsize=FS["key"], frameon=False, ncol=3,
               loc="upper left", bbox_to_anchor=(left / W, 1.0 - PS.mm(0.7) / H),
               handlelength=1.3, handletextpad=0.5, columnspacing=1.6,
               borderaxespad=0.0, labelcolor=P.NAVY)

    PS.audit(fig, FS, "Figure S2.1a")
    PS.save(fig, f"{OUT}/a/S2.1a_cnv_genome_profile")


# ----------------------------------------------------------------------------- b, single-cell
def panel_b():
    """HALF WIDTH, 85 mm. 

    Two things have to give at half width and both are computed rather than hand-tuned. The
    chromosome numbers are thinned to the chromosomes wide enough to hold their own label, because
    at 85 mm chr21 and chr22 get about 1.2 mm of axis against a 2.3 mm number. And the nuclei and
    sample counts move from a second rotated label on the left, where there is no longer room for
    one beside the compartment names, into the x axis label.
    """
    seq, start, cells, M = load_matrix(f"{CNV}/cnv_singlecell_matrix_{VER}.csv")
    meta = {r["cell"]: r for r in csv.DictReader(open(f"{CNV}/cnv_singlecell_meta_{VER}.csv"))}
    comp = np.array([meta[c]["compartment"] for c in cells])
    idx, bounds, ticks = chr_layout(seq, start)
    Mo = M[idx, :]
    order_comp = ["malignant_epi", "normal_epi", "immune"]
    corder = np.concatenate([np.where(comp == g)[0] for g in order_comp])
    Hm = Mo[:, corder].T                       # nuclei x bins
    cc = comp[corder]
    n_samp = len({meta[c]["sample"] for c in cells})
    print(f"  {Hm.shape[0]:,} nuclei x {Hm.shape[1]:,} bins, {n_samp} samples")

    pos = onc_columns(seq, start, idx)
    f = heatmap_frame([COMPLAB[g] for g in order_comp], None,
                      gene_labels_for(pos, Hm.shape[1]), 52.0, width=PS.HALF,
                      xlab_lines=2)
    Wb, H = f["W"], f["H"]
    fig = plt.figure(figsize=(Wb, H), dpi=300)
    xs = f["left"] - PS.mm(1.2) - f["strip"]
    axs = fig.add_axes([xs / Wb, f["bottom"] / H, f["strip"] / Wb, f["ah"] / H])
    ax = fig.add_axes([f["left"] / Wb, f["bottom"] / H, f["aw"] / Wb, f["ah"] / H])

    for g in order_comp:
        w = np.where(cc == g)[0]
        axs.axhspan(w.min(), w.max() + 1, color=COMPCOL[g], lw=0)
        axs.annotate(COMPLAB[g], xy=(0, (w.min() + w.max()) / 2),
                     xycoords=("axes fraction", "data"),
                     xytext=(-PS.mm(1.0) * 72, 0), textcoords="offset points",
                     rotation=90, ha="center", va="center", clip_on=False,
                     fontsize=FS["tick label"], color=P.NAVY)
    axs.set_ylim(len(cc), 0)
    axs.set_xlim(0, 1)
    axs.axis("off")

    im = ax.imshow(Hm, aspect="auto", cmap=CNVCMAP, norm=TwoSlopeNorm(0, -1, 1),
                   interpolation="nearest")
    chr_dividers(ax, bounds)
    ax.set_yticks([])
    chr_axis(ax, ticks, bounds, f["aw"], FS["chromosome number"], f["h_chr"])
    for sp in ax.spines.values():
        sp.set_linewidth(0.5)
        sp.set_edgecolor("#4A4A4A")
    gene_strip(ax, pos, Hm.shape[1], PS.mm(1.0), f["aw"])
    # PLACED IN FIGURE COORDINATES, BELOW the hand-drawn chromosome numbers. set_xlabel anchors to
    # the tick labels, and these panels have none: the numbers are annotations, so matplotlib put
    # the label straight through them.
    fig.text((f["left"] + f["aw"] / 2) / Wb, PS.mm(1.1) / H,
             f"chromosome, {Hm.shape[1]:,} 1-Mb bins\n"
             f"{Hm.shape[0]:,} nuclei from {n_samp} samples",
             ha="center", va="bottom", linespacing=1.25,
             fontsize=FS["axis label"], color=P.NAVY)
    cbar(fig, im, [(f["left"] + f["aw"] + PS.mm(2.0)) / Wb, (f["bottom"] + f["ah"] * 0.28) / H,
                   PS.mm(1.8) / Wb, (f["ah"] * 0.44) / H],
         [-1, 0, 1], ["loss", "diploid", "gain"], "")

    PS.audit(fig, FS, "Figure S2.1b")
    PS.save(fig, f"{OUT}/b/S2.1b_singlecell_cnv_heatmap")


# ----------------------------------------------------------------------------- c, per sample
def panel_c():
    seq, start, samps, Pm = load_matrix(f"{CNV}/cnv_persample_pseudobulk_{VER}.csv")
    idx, bounds, ticks = chr_layout(seq, start)
    Po = Pm[idx, :]
    burden = np.nanmean(np.clip(Po, 0, None), axis=0)
    Hm = Po[:, np.argsort(-burden)].T          # samples x bins, most gained first
    print(f"  {Hm.shape[0]} samples x {Hm.shape[1]:,} bins")

    pos = onc_columns(seq, start, idx)
    nlab = f"{Hm.shape[0]} samples with\nmalignant epithelial nuclei"   # not all are tumour tissue; two lines to fit
    f = heatmap_frame([], nlab, gene_labels_for(pos, Hm.shape[1]), 40.0, width=PS.HALF)
    H = f["H"]
    Wc = f["W"]
    fig = plt.figure(figsize=(Wc, H), dpi=300)
    ax = fig.add_axes([f["left"] / Wc, f["bottom"] / H, f["aw"] / Wc, f["ah"] / H])

    im = ax.imshow(Hm, aspect="auto", cmap=CNVCMAP, norm=TwoSlopeNorm(0, -0.6, 0.6),
                   interpolation="nearest")
    chr_dividers(ax, bounds)
    ax.set_yticks([])
    chr_axis(ax, ticks, bounds, f["aw"], FS["chromosome number"], f["h_chr"])
    for sp in ax.spines.values():
        sp.set_linewidth(0.5)
        sp.set_edgecolor("#4A4A4A")
    gene_strip(ax, pos, Hm.shape[1], PS.mm(1.0), f["aw"])
    fig.text((f["left"] + f["aw"] / 2) / Wc, PS.mm(1.1) / H,
             f"chromosome, {Hm.shape[1]:,} 1-Mb bins", ha="center", va="bottom",
             fontsize=FS["axis label"], color=P.NAVY)
    ax.set_ylabel(nlab, fontsize=FS["axis label"], color=P.NAVY, labelpad=2)
    cbar(fig, im, [(f["left"] + f["aw"] + PS.mm(2.0)) / Wc, (f["bottom"] + f["ah"] * 0.22) / H,
                   PS.mm(1.8) / Wc, (f["ah"] * 0.56) / H],
         [-0.6, 0, 0.6], ["loss", "diploid", "gain"], "")

    PS.audit(fig, FS, "Figure S2.1c")
    PS.save(fig, f"{OUT}/c/S2.1c_cnv_persample_heatmap")


# ----------------------------------------------------------------------------- d, oncogenes
def panel_d():
    bc = list(csv.DictReader(open(f"{CNV}/cnv_oncogene_by_compartment_{VER}.csv")))
    comps = ["malignant_epi", "normal_epi", "immune"]
    G = {(r["gene"], r["compartment"]): float(r["pct_gain"]) for r in bc}
    seq, start, samps, Pm = load_matrix(f"{CNV}/cnv_persample_pseudobulk_{VER}.csv")

    def bin_row(chrom, pos):
        w = np.where((seq == chrom) & (start <= pos) & (pos < start + 1e6))[0]
        return w[0] if len(w) else None

    # Amplification targets only, and only those with a 1 Mb bin in the common set, so the two
    # sub-panels carry the same gene rows and neither shows a blank line. Ordered by the
    # malignant-epithelial gain rate, which is the quantity the left sub-panel is about.
    genes = [g for g in ONC if any(r["gene"] == g for r in bc) and bin_row(*ONC[g]) is not None]
    genes.sort(key=lambda g: -G.get((g, "malignant_epi"), 0))
    print(f"  {len(genes)} oncogenes with a 1-Mb bin in the common set: {', '.join(genes)}")

    M = np.array([[G.get((g, c), 0) for c in comps] for g in genes])
    rows = [bin_row(*ONC[g]) for g in genes]
    Ms = np.array([[Pm[r, j] if r is not None else np.nan for j in range(len(samps))]
                   for r in rows])
    Ms = Ms[:, np.argsort(-np.nanmean(np.clip(Ms, 0, None), axis=0))]

    # MEASURED, because the first build cropped at the bottom and the right: the compartment
    # names are rotated 38 degrees so their height depends on their length, and the two
    # colourbars each need room for their widest tick word.
    xlab2 = f"{Ms.shape[1]} samples, ordered by amplification burden"
    probe = plt.figure(figsize=(W, PS.mm(60)), dpi=300)
    w_gene = PS.widest(probe, genes, FS["tick label"], style="italic")
    h_cmp = max(PS.text_in(probe, COMPLAB[c], FS["tick label"], rotation=38)[1] for c in comps)
    w_cmp = max(PS.text_in(probe, COMPLAB[c], FS["tick label"], rotation=38)[0] for c in comps)
    h_xlab = PS.text_in(probe, xlab2, FS["axis label"])[1]
    w_cb1 = PS.widest(probe, [f"{M.max():.0f}", "0"], FS["colourbar label"])
    w_cblab = PS.text_in(probe, "nuclei with a gain (%)", FS["colourbar label"], rotation=90)[0]
    w_cb2 = PS.widest(probe, ["diploid"], FS["colourbar label"])
    h_head = PS.text_in(probe, "Hg", FS["sub-panel name"])[1]
    plt.close(probe)

    top = h_head + PS.mm(1.8)
    bottom = PS.mm(1.2) + max(h_cmp, h_xlab + PS.mm(1.4)) + PS.mm(1.8)
    ah = PS.mm(34.0)
    H = top + ah + bottom
    cb1 = PS.mm(1.8) + PS.mm(1.8) + w_cb1 + PS.mm(0.8) + w_cblab
    cb2 = PS.mm(1.8) + PS.mm(1.8) + w_cb2
    a1w = PS.mm(22.0)                                    # three compartment columns, no more
    x1 = PS.mm(1.0) + w_gene + PS.mm(1.2)
    # The left sub-panel's last compartment name is rotated and overhangs to the left of its own
    # column, so the gap to the second block has to clear half that overhang as well as the bar.
    gap = cb1 + PS.mm(3.0) + w_cmp / 2
    x2 = x1 + a1w + gap + w_gene + PS.mm(1.2)
    a2w = W - x2 - cb2 - PS.mm(1.4)
    fig = plt.figure(figsize=(W, H), dpi=300)
    a1 = fig.add_axes([x1 / W, bottom / H, a1w / W, ah / H])
    a2 = fig.add_axes([x2 / W, bottom / H, a2w / W, ah / H])

    im = a1.imshow(M, aspect="auto", cmap=GAINCMAP, vmin=0, vmax=max(1.0, M.max()))
    a1.set_xticks(range(len(comps)))
    a1.set_xticklabels([COMPLAB[c] for c in comps], fontsize=FS["tick label"], color=P.NAVY,
                       rotation=38, ha="right", rotation_mode="anchor")
    a1.set_yticks(range(len(genes)))
    a1.set_yticklabels(genes, fontsize=FS["tick label"], fontstyle="italic", color=P.NAVY)
    a1.tick_params(length=1.8, width=0.5, pad=1.4)
    for i in range(len(genes)):
        for j in range(len(comps)):
            a1.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center",
                    fontsize=FS["value in cell"],
                    color="white" if M[i, j] > M.max() * 0.55 else P.NAVY)
    for sp in a1.spines.values():
        sp.set_linewidth(0.5)
        sp.set_edgecolor("#4A4A4A")
    FSTY.header(a1, "gain rate by compartment")

    im2 = a2.imshow(Ms, aspect="auto", cmap=CNVCMAP, norm=TwoSlopeNorm(0, -0.6, 0.6),
                    interpolation="nearest")
    a2.set_xticks([])
    a2.set_yticks(range(len(genes)))
    a2.set_yticklabels(genes, fontsize=FS["tick label"], fontstyle="italic", color=P.NAVY)
    a2.tick_params(length=1.8, width=0.5, pad=1.4)
    a2.set_xlabel(xlab2, fontsize=FS["axis label"], color=P.NAVY, labelpad=2)
    for sp in a2.spines.values():
        sp.set_linewidth(0.5)
        sp.set_edgecolor("#4A4A4A")
    FSTY.header(a2, "mean copy-number state per sample, malignant epithelium")

    cbar(fig, im, [(x1 + a1w + PS.mm(1.8)) / W, (bottom + ah * 0.20) / H,
                   PS.mm(1.8) / W, (ah * 0.60) / H], [0, max(1.0, M.max())],
         ["0", f"{M.max():.0f}"], "nuclei with a gain (%)")
    cbar(fig, im2, [(x2 + a2w + PS.mm(1.8)) / W, (bottom + ah * 0.20) / H,
                    PS.mm(1.8) / W, (ah * 0.60) / H],
         [-0.6, 0, 0.6], ["loss", "diploid", "gain"], "")

    PS.audit(fig, FS, "Figure S2.1d")
    PS.save(fig, f"{OUT}/d/S2.1d_cnv_oncogene_matrix")


# ----------------------------------------------------------------------------- e, robustness
_ROB = {}


def robustness_data():
    """Read the 46 MB per-cell table and run the mixture once, for all three gate panels."""
    if _ROB:
        return _ROB
    from sklearn.mixture import GaussianMixture

    r = list(csv.DictReader(open(f"{CNV}/per_cell_cnv_score_{VER_E}.csv")))
    score = np.array([float(x["cnv_score"]) for x in r])
    grp = np.array([x["group"] for x in r])
    samp = np.array([x["sample"] for x in r])
    imm = score[grp == "immune"]

    # THE GATE IS DERIVED HERE, NOT STATED. It is the 99th percentile of the atlas immune nuclei in
    # this table, so these panels cannot drift from the gate the analysis used, and anyone can
    # recompute it from the released table. It replaced a frozen 5.020 on 14 September: that value
    # was the immune 99th percentile of the 52-sample scoring reference and had drifted to the
    # 99.09th by the time coverage was complete. The immune false-positive rate at it is therefore
    # 1% BY CONSTRUCTION and is not independent evidence of calibration. The other two panels are.
    Tg = float(np.percentile(imm, 99))
    n_samp = len(np.unique(samp))
    print(f"  gate {Tg:.4f} = 99th percentile of {len(imm):,} immune nuclei, "
          f"{len(score):,} nuclei, {n_samp} samples")

    glob_call = score > Tg
    per_call = np.zeros(len(score), bool)
    thr = []
    for s in np.unique(samp):
        m = samp == s
        im_s = score[m & (grp == "immune")]
        T = np.percentile(im_s, 99) if im_s.size >= 50 else Tg
        if im_s.size >= 50:
            thr.append(T)
        per_call[m] = score[m] > T
    epi = np.isin(grp, ["malignant_epi", "normal_epi"])
    fg, fp = [], []
    for s in np.unique(samp):
        m = (samp == s) & epi
        if m.sum() < 30:
            continue
        fg.append(glob_call[m].mean())
        fp.append(per_call[m].mean())
    fg, fp = np.array(fg), np.array(fp)
    rho = float(np.corrcoef(fg, fp)[0, 1])

    gm = GaussianMixture(2, random_state=0).fit(score[epi].reshape(-1, 1))
    mu = np.sort(gm.means_.ravel())
    xs = np.linspace(mu[0], mu[1], 4000).reshape(-1, 1)
    hi = int(np.argsort(gm.means_.ravel())[1])
    cross = float(xs.ravel()[np.argmin(np.abs(gm.predict_proba(xs)[:, hi] - 0.5))])
    print(f"  per-sample reference on {len(thr)} samples, agreement r = {rho:.3f}, "
          f"GMM crossover {cross:.3f} against the gate {Tg:.3f}")
    _ROB.update(score=score, grp=grp, Tg=Tg, cross=cross, fg=fg, fp=fp, rho=rho,
                thr=np.array(thr), n_samp=n_samp)
    return _ROB


def _gate_axes(xlab_lines, ylab_lines, ah_mm, key_rows=0, w_mm=None):
    """Shared 85 mm geometry for the three gate panels, so e, f and g sit on one baseline.

    27 Nov 2026: S21_GATE_W_MM sets all three, w_mm one; unset, the width is 85 mm as before."""
    Wg = PS.mm(w_mm) if w_mm else PS.mm(float(os.environ.get("S21_GATE_W_MM", PS.HALF_MM)))
    probe = plt.figure(figsize=(Wg, PS.mm(60)), dpi=300)
    h_line = PS.text_in(probe, "Hg", FS["axis label"])[1]
    h_tick = PS.text_in(probe, "0.0", FS["tick label"])[1]
    h_head = PS.text_in(probe, "Hg", FS["sub-panel name"])[1]
    h_key = PS.text_in(probe, "Hg", FS["key"])[1]
    w_ytick = PS.widest(probe, ["0.0", "10", "0.8"], FS["tick label"])
    plt.close(probe)
    left = PS.mm(1.0) + ylab_lines * h_line + PS.mm(0.8) + w_ytick + PS.mm(1.2)
    right = PS.mm(1.8)
    # FSTY.header pads 5 points above the axes before it draws, so the band has to clear the text
    # AND that pad. Sizing it to the text alone cropped panel f's heading.
    top = h_head + PS.mm(2.6) + key_rows * (h_key + PS.mm(0.6)) + (PS.mm(1.2) if key_rows else 0)
    bottom = PS.mm(1.2) + xlab_lines * h_line + PS.mm(1.2) + h_tick + PS.mm(1.8)
    ah = PS.mm(ah_mm)
    return dict(W=Wg, H=top + ah + bottom, left=left, right=right, top=top, bottom=bottom,
                ah=ah, aw=Wg - left - right, h_key=h_key, h_head=h_head)


def _tidy(ax):
    ax.tick_params(labelsize=FS["tick label"], length=2.0, width=0.6, pad=1.6,
                   labelcolor=P.NAVY)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.7)


# ------------------------------------------------------------------ e, the score distribution
def panel_e():
    """85 mm, its own panel. Was the left third of a 170 mm three-up strip.

    that they can have the space that they deserve." She is right, and the crowding showed in the
    worst way: the five-entry key had nowhere to go but on top of the histograms and across the
    GMM crossover line, so the panel's own annotation was hiding the panel's own data. With the
    sub-plot on its own at 85 mm the key moves into a band ABOVE the axes and touches nothing.
    """
    d = robustness_data()
    score, grp, Tg, cross = d["score"], d["grp"], d["Tg"], d["cross"]

    g = _gate_axes(1, 1, 38.0, key_rows=3)
    W_, H = g["W"], g["H"]
    fig = plt.figure(figsize=(W_, H), dpi=300)
    ax = fig.add_axes([g["left"] / W_, g["bottom"] / H, g["aw"] / W_, g["ah"] / H])

    for grp_name, c, lab in (("immune", P.NAVY, "immune"),
                             ("normal_epi", P.SUBTYPE["Normal"], "normal epithelial"),
                             ("malignant_epi", P.RED, "malignant epithelial")):
        ax.hist(score[grp == grp_name], bins=120, density=True, histtype="step", lw=0.8,
                color=c, label=lab)
    blend = mpl.transforms.blended_transform_factory(ax.transData, ax.transAxes)
    ax.plot([Tg, Tg], [0, 1], transform=blend, color=P.NAVY, ls=(0, (3, 2)), lw=0.8,
            label=f"immune 99th pct, {Tg:.2f}")
    ax.plot([cross, cross], [0, 1], transform=blend, color=P.GRAY, ls=(0, (1, 1.6)), lw=0.8,
            label=f"GMM crossover, {cross:.2f}")
    ax.set_xlim(*np.percentile(score, [0.2, 99.9]))
    ax.set_xlabel("per-nucleus copy-number score", fontsize=FS["axis label"], color=P.NAVY,
                  labelpad=2)
    ax.set_ylabel("density", fontsize=FS["axis label"], color=P.NAVY, labelpad=2)
    _tidy(ax)
    # The key sits ABOVE the axes in figure coordinates, three rows of two, clear of every curve.
    # The key goes ABOVE the heading, not level with it. Anchored just over the axes it put
    # "malignant epithelial" straight through "score by compartment".
    FSTY.header(ax, "score by compartment")
    fig.legend(fontsize=FS["key"], frameon=False, ncol=2, loc="lower left",
               bbox_to_anchor=(g["left"] / W_,
                               (g["bottom"] + g["ah"] + g["h_head"] + PS.mm(2.4)) / H),
               handlelength=1.2, handletextpad=0.4, columnspacing=1.0, labelspacing=0.3,
               borderaxespad=0.0, labelcolor=P.NAVY)
    PS.audit(fig, FS, "Figure S2.1e")
    PS.save(fig, f"{OUT}/e/S2.1e_cnv_score_distribution")


# ------------------------------------------------------- f, per-sample against global reference
def panel_f():
    d = robustness_data()
    fg, fp, rho = d["fg"], d["fp"], d["rho"]
    g = _gate_axes(2, 2, 44.0)
    W_, H = g["W"], g["H"]
    fig = plt.figure(figsize=(W_, H), dpi=300)
    ax = fig.add_axes([g["left"] / W_, g["bottom"] / H, g["aw"] / W_, g["ah"] / H])
    ax.plot([0, 1], [0, 1], color=P.GRAY, ls=(0, (3, 2)), lw=0.7, zorder=1)
    ax.scatter(fg, fp, s=7, color=P.RED, alpha=0.75, lw=0, zorder=2)
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xticks([0, 0.5, 1])
    ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel("fraction above the gate,\nglobal reference", fontsize=FS["axis label"],
                  color=P.NAVY, labelpad=2)
    ax.set_ylabel("fraction above the gate,\nper-sample reference", fontsize=FS["axis label"],
                  color=P.NAVY, labelpad=2)
    ax.text(0.97, 0.05, f"r = {rho:.2f}\n{len(fg)} samples", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=FS["key"], color=P.NAVY)
    _tidy(ax)
    FSTY.header(ax, "per-sample against global")
    PS.audit(fig, FS, "Figure S2.1f")
    PS.save(fig, f"{OUT}/f/S2.1f_persample_vs_global")


# --------------------------------------------------------- g, the per-sample threshold spread
def panel_g():
    d = robustness_data()
    thr, Tg = d["thr"], d["Tg"]
    g = _gate_axes(1, 1, float(os.environ.get("S21G_AH_MM", 38.0)), key_rows=1,
                   w_mm=float(os.environ["S21G_W_MM"]) if "S21G_W_MM" in os.environ else None)
    W_, H = g["W"], g["H"]
    fig = plt.figure(figsize=(W_, H), dpi=300)
    ax = fig.add_axes([g["left"] / W_, g["bottom"] / H, g["aw"] / W_, g["ah"] / H])
    # NOT a subtype hue. Rule 3 reserves the subtype palette for subtypes; these bars count samples.
    ax.hist(thr, bins=25, color=FSTY.tint(P.NAVY, 0.45), lw=0)
    blend = mpl.transforms.blended_transform_factory(ax.transData, ax.transAxes)
    ax.plot([Tg, Tg], [0, 1], transform=blend, color=P.NAVY, ls=(0, (3, 2)), lw=0.8,
            label=f"global, {Tg:.2f}")
    ax.set_xlabel("per-sample immune 99th percentile", fontsize=FS["axis label"], color=P.NAVY,
                  labelpad=2)
    ax.set_ylabel(f"samples (of {len(thr)})", fontsize=FS["axis label"], color=P.NAVY, labelpad=2)
    _tidy(ax)
    fig.legend(fontsize=FS["key"], frameon=False, loc="lower right",
               bbox_to_anchor=((g["left"] + g["aw"]) / W_,
                               (g["bottom"] + g["ah"] + g["h_head"] + PS.mm(2.4)) / H),
               handlelength=1.2, handletextpad=0.4, borderaxespad=0.0, labelcolor=P.NAVY)
    FSTY.header(ax, "per-sample threshold")
    PS.audit(fig, FS, "Figure S2.1g")
    PS.save(fig, f"{OUT}/g/S2.1g_persample_threshold")


PANELS = {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d,
          "e": panel_e, "f": panel_f, "g": panel_g}

if __name__ == "__main__":
    want = [a for a in sys.argv[1:] if a in PANELS] or list(PANELS)
    for k in want:
        print(f"\npanel {k}")
        os.makedirs(f"{OUT}/{k}", exist_ok=True)
        PANELS[k]()
