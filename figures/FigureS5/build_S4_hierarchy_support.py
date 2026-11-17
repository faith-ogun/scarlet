"""Builds panels of Figure S5 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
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
SRC = f"{ROOT}/analysis/layer1_accessibility/outputs/s3_hierarchy/s3_per_nucleus_scores.csv"
CHROMVAR = f"{ROOT}/analysis/layer2_motifs/outputs/chromvar_v627812/chromVAR_markerTFs_celltype_v3.csv"
PAN = f"{HERE}/panels"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

# Biological order, basal end first. Identical to Figure 3's ORDER, and deliberately not re-derived
# from the data: panel a tests whether the data recovers THIS, so it cannot be sorted into it.
ORDER = ["Basal_Myoepithelial", "Normal_Myoepithelial", "Luminal_Proliferating",
         "Luminal_AR_high", "Normal_Epithelium_Mixed", "Luminal"]
# P81: 167 and 48 nuclei. Red wherever their n is printed, here and in Figure 3b and 3d.
UNDERPOWERED = {"Luminal_Proliferating", "Luminal_AR_high"}
# 50,000, NOT 2,000. At B = 2,000 the weak adjacency carries a Monte Carlo standard error of
# about 1.1 points, which is how the 25 September run came to record 59.7% for a quantity whose
# converged value is near 57. A number that will be quoted in the text should not move when the
# seed does. Independent check: the asymptotic normal approximation on the two label means gives
# z = 0.163 and P = 56.5%, which the converged bootstrap matches.
NBOOT, SEED = 50000, 0

# The bZIP/AP-1 block, in the order panel b lists it, which is descending effect size. Named here
# rather than pattern-matched on the symbol, because BACH1/2, NFE2 and JDP2 do not share a prefix
# with FOS or JUN and SMARCC1 shares nothing with any of them. The membership test the panel
# actually applies is the one in the docstring: same family, one label, top of the file.
AP1 = ["JUNB", "FOSL2", "FOSL1", "SMARCC1", "FOS", "JUN", "JUND",
       "BACH1", "BACH2", "FOSB", "JDP2", "NFE2"]
SHORT = {"Basal_Myoepithelial": "Basal myoepithelial", "Normal_Myoepithelial": "Normal myoepithelial",
         "Luminal_Proliferating": "Luminal proliferating", "Luminal_AR_high": "Luminal AR-high",
         "Normal_Epithelium_Mixed": "Normal epithelium mixed", "Luminal": "Luminal"}


def outdir(letter):
    d = f"{PAN}/{letter}"
    os.makedirs(d, exist_ok=True)
    return d


_S = None
def load():
    """Per-nucleus scores, with the axis definition verified rather than assumed, as Figure 3 does."""
    global _S
    if _S is None:
        s = pd.read_csv(SRC)
        gap = np.abs((s["mature_luminal"] - s["basal_myoepithelial"]) - s["differentiation_axis"]).max()
        assert gap < 1e-9, f"the axis is not mature_luminal - basal_myoepithelial; max gap {gap:.2e}"
        assert set(s["label"]) == set(ORDER), f"unexpected labels: {sorted(set(s['label']))}"
        print(f"      {len(s):,} nuclei, {s['dataset'].nunique()} cohorts; "
              f"axis = mature_luminal - basal verified to {gap:.1e}")
        _S = s
    return _S


def frame(ax, xlab=None, ylab=None):
    if xlab: ax.set_xlabel(xlab, fontsize=LAB, labelpad=2)
    if ylab: ax.set_ylabel(ylab, fontsize=LAB, labelpad=2)
    ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.4)


# =================================================================================================
# a  THE ORDERING BOOTSTRAP. 85 x 84 mm. P81.
# =================================================================================================
def bootstrap_order(nboot=NBOOT, seed=SEED, chunk=500):
    """Resample WITHIN label, nboot times, and return the mean matrix, nboot x 6 in ORDER.

    Within-label is the only resampling that answers the question asked. Resampling the pooled
    100,306 nuclei would let a label's n wander between replicates, and the whole point of P81 is
    that two of the six n are fixed and tiny; a scheme that lets 48 become 60 would soften exactly
    the thing being measured.

    Drawn label by label in chunks rather than replicate by replicate, purely for speed: the naive
    double loop calls the generator 12,000 times on arrays up to 46,390 long and takes minutes,
    this takes under a second. The draw order is still fixed by the seed, so the output is
    reproducible; it is simply not the same stream the 25 September session used, which is why the
    docstring reconciles the two runs rather than claiming they agree to the decimal.
    """
    s = load()
    vals = [s.loc[s.label == L, "differentiation_axis"].to_numpy() for L in ORDER]
    rng = np.random.default_rng(seed)
    M = np.empty((nboot, len(ORDER)))
    for j, v in enumerate(vals):
        n = len(v)
        for k in range(0, nboot, chunk):
            m = min(chunk, nboot - k)
            M[k:k + m, j] = v[rng.integers(0, n, size=(m, n))].mean(1)
    return M


def panel_a():
    """The six states as a ladder, each adjacency's bootstrap support hung in the gap it belongs to.

    THE REFERENCE LINE IS AT 95% AND FOUR OF FIVE LINKS DO NOT NEED IT, which is the shape of the
    result: this is not a figure about a marginal ordering, it is a figure about one link that is a
    coin flip and one that is short of the line, both of them touching the two rare states.

    The full-order percentage is a KEY AND NOT A TITLE. It is the headline number, it is the one
    the spine used to get wrong, and it still does not go across the top of the panel, because a
    number drawn as a heading reads as a conclusion and this number is a measurement.
    """
    s = load()
    M = bootstrap_order()
    n = s["label"].value_counts()
    d = np.diff(M, axis=1)
    sup = 100 * (d > 0).mean(axis=0)                 # the five adjacencies, in ORDER
    full = 100 * np.all(d > 0, axis=1).mean()
    # Monte Carlo standard error of each percentage, so the reader of the printout can see that the
    # 100.0% values are 100.0 and the 57.9% is 57.9 give or take a point.
    mcse = 100 * np.sqrt((sup / 100) * (1 - sup / 100) / NBOOT)

    # The left margin is the widest state name, "Normal epithelium mixed" at 27.4 mm measured on
    # this renderer, plus a 3 mm bleed guard. The right margin is "100.0%" at 8.4 mm plus the
    # 2.2-unit offset it is drawn at, which is why the plotting area is only 40 mm of the 85.
    # FULL WIDTH, 170 mm. At 85 mm the ladder, the n column and the key were competing for the
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(86)))
    ax = fig.add_axes([0.205, 0.140, 0.610, 0.820])

    # Eleven slots top to bottom: six state rows and five link rows, basal at the top so the ladder
    # is read in the same direction as Figure 3d's arrow. State rows get more room because they
    # carry two lines of text, and the block below the last state row is reserved for the key.
    ROW, LINK, KEY = 0.92, 0.60, 2.30
    y_state, y_link, y = [], [], 0.0
    for i in range(len(ORDER)):
        y -= ROW / 2
        y_state.append(y)
        y -= ROW / 2
        if i < len(ORDER) - 1:
            y -= LINK / 2
            y_link.append(y)
            y -= LINK / 2
    top, bot = 0.0, y

    ax.axvline(95, color=P.GRAYLT, lw=0.5, ls=(0, (2.4, 1.8)), zorder=2)
    for i, L in enumerate(ORDER):
        rare = L in UNDERPOWERED
        # THE NAMES ARE NAVY AND THE CELL-TYPE COLOUR IS A CHIP, which is the third attempt and the
        # first that works. Setting each name in its own `P.CELLTYPE` entry is what Figure 3b does,
        # but tab20 gives three of these six states a light tint that will not hold at 7 pt.
        # Darkening the tints fixed legibility and broke meaning: Luminal_Proliferating went to a
        # red a reader cannot tell from the red that means "below 95%", and Luminal_AR_high went to
        # a green a reader cannot tell from Basal_Myoepithelial. So red is reserved for the result,
        # the names are one colour, and the Figure 3 key survives as a chip at the head of each row.
        ax.text(-5.0, y_state[i] + 0.15, SHORT[L], fontsize=AXIS, ha="right", va="center",
                color=P.NAVY, clip_on=False)
        ax.text(-5.0, y_state[i] - 0.19, f"{int(n[L]):,} nuclei", fontsize=AXIS, ha="right",
                va="center", color=P.RED if rare else P.GRAY,
                fontweight="bold" if rare else "normal", clip_on=False)
        ax.plot([0, 100], [y_state[i]] * 2, color="#EEF0F3", lw=0.5, zorder=1)
        ax.plot([0, 5.0], [y_state[i]] * 2, color=P.CELLTYPE[L], lw=2.4, zorder=2,
                solid_capstyle="butt")

    # NO RUNG IN THE GUTTER, and the absence is deliberate. Two versions were drawn, a vertical
    # tick and then a bracket enclosing the two state rows this link compares, and both failed for
    # the same reason: the widest state name is 27.4 mm of an 85 mm panel, which leaves under 2 mm
    # of gutter, and any mark placed there sits close enough to the spine to read as a second axis.
    # The grey rule on every state row does the job instead, because a link drawn midway between
    # two rules cannot be read as belonging to either.
    for k in range(len(ORDER) - 1):
        # RED IS "SHORT OF THE 95% LINE", NOT "TOUCHES A RARE STATE". The first draft coloured on
        # rarity and produced a red 100.0% row, Normal_Myoepithelial < Luminal_Proliferating, which
        # says the opposite of what the panel is for. Rarity is already carried by the red n in the
        # gutter, and the two rules pick out the same two links anyway: every adjacency that misses
        # 95% is one of the two touching the 167 and the 48.
        weak = sup[k] < 95
        c = P.RED if weak else P.NAVY
        yk = y_link[k]
        ax.plot([0, sup[k]], [yk, yk], color=c, lw=1.0 if weak else 0.8, alpha=0.85,
                zorder=3, solid_capstyle="butt")
        ax.plot([sup[k]], [yk], marker="o", ms=4.2 if weak else 3.4, color=c, zorder=4,
                mec="white", mew=0.5)
        ax.text(sup[k] + 2.6, yk, f"{sup[k]:.1f}%", fontsize=AXIS, ha="left", va="center",
                color=c, fontweight="bold" if weak else "normal", clip_on=False)

    # The x limit runs past 100 so that the marker on a 100.0% link is drawn whole rather than
    # sliced in half by the data boundary; the spine is then bounded back to 0..100 so the axis
    # does not advertise a percentage above 100.
    ax.set_xlim(0, 104)
    ax.set_ylim(bot - KEY, top + 0.50)
    ax.set_yticks([])
    ax.set_xticks([0, 25, 50, 75, 95])
    ax.set_xticklabels(["0", "25", "50", "75", "95"])
    frame(ax, f"bootstrap support (% of {NBOOT:,} resamples)")
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_bounds(0, 100)
    ax.tick_params(axis="y", length=0)

    # THE HEADLINE, and NOTHING ELSE. The second line here used to read "resampled within label,
    # so every n is held at its observed value", which is a Methods sentence sitting on a figure.
    ax.text(0, bot - 0.55, f"all five links at once: {full:.1f}%", fontsize=AXIS, ha="left",
            va="top", color=P.NAVY, fontweight="bold")

    PS.audit(fig, {"states": AXIS, "n": AXIS, "support": AXIS, "key": AXIS, "axis": AXIS,
                   "axis label": LAB}, "S4a ordering bootstrap")
    PS.save(fig, f"{outdir('a')}/S4a_ordering_bootstrap")
    print(f"      seed {SEED}, {NBOOT:,} resamples within label")
    print(f"      full six-label order {full:.1f}%   (recorded 46.7%)")
    for k, v in enumerate(sup):
        print(f"      {ORDER[k]:24s} < {ORDER[k+1]:24s} {v:5.1f}%  +/- {mcse[k]:.1f} MC")


# =================================================================================================
# b  THE MOTIF SELECTION AUDIT. 85 x 84 mm.
# =================================================================================================
def panel_b():
    """Every motif's effect size against how many of the six labels it marks, with the discard shown.

    ONE POINT PER MOTIF, NOT PER MOTIF-BY-LABEL TEST, and the value is the LARGEST MeanDiff across
    the labels where it is a marker. That is the same `aggfunc="max"` Figure 3d pivots with, so the
    two panels are reading the same summary of the same file; drawing all 1,699 tests instead would
    put a motif at several heights in the column that counts it once.

    THE SHAPE IS THE ARGUMENT AND IT SURVIVES WITHOUT A WORD ON THE CANVAS. The x = 1 column is the
    discard, and it alone reaches above 7. Every motif that survives the rule sits below FOXA1 at
    6.83. So the top third of the panel is populated only by motifs Figure 3d does not draw, which
    is a stronger way of saying "the rule discards the loudest signal" than saying it.

    THE x = 6 COLUMN IS DRAWN EMPTY ON PURPOSE. No motif in this file is a marker in all six labels,
    and that is not a shortage of signal, it is what a per-group marker test does: a motif is listed
    for a group only if it beat every other group. An axis that stopped at 5 would hide the fact
    that the maximum attainable support is 5 and let a reader read the 20 motifs at x = 5 as
    near-misses rather than as the ceiling.
    """
    s = load()
    nuc = s["label"].value_counts()
    c = pd.read_csv(CHROMVAR)
    c = c[c.group.isin(ORDER)].copy()
    c["tf"] = c["name"].str.rsplit("_", n=1).str[0]
    assert c["name"].nunique() == c["tf"].nunique(), "stripping the _<idx> suffix collided two motifs"
    M = c.pivot_table(index="tf", columns="group", values="MeanDiff", aggfunc="max").reindex(columns=ORDER)
    nlab = M.notna().sum(axis=1)
    peak = M.max(axis=1)
    lab_of = M.notna().idxmax(axis=1)                 # only meaningful where nlab == 1
    counts = nlab.value_counts().reindex(range(1, 7), fill_value=0)
    assert counts.sum() == len(M), "the support strata do not add back to the motif count"
    elig_max = float(peak[nlab >= 2].max())
    patterns = len({tuple(M.loc[t].notna()) for t in M.index[nlab >= 2]})

    # FULL WIDTH, 170 mm, for the same reason as panel a and more so: at 85 mm the twelve-name
    # AP-1 key, the shaded discard column and the point cloud were all inside 70 mm of width.
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(72)))
    ax = fig.add_axes([0.080, 0.185, 0.895, 0.700])
    rng = np.random.default_rng(SEED)
    XLO, XHI, YLO, YHI = 0.40, 6.60, -0.45, 14.80

    # The discard column, shaded rather than outlined: a box round it would read as a callout and
    # the stratum is one of six, not an annotation on the others.
    ax.axvspan(0.46, 1.54, color="#F4F5F7", lw=0, zorder=0)
    ax.axhline(elig_max, color=P.GRAYLT, lw=0.5, ls=(0, (2.4, 1.8)), zorder=2)

    is_ap1 = peak.index.isin(AP1)
    for k in range(1, 7):
        grey = ((nlab == k).to_numpy()) & ~is_ap1
        if grey.any():
            ax.scatter(k + rng.uniform(-0.26, 0.26, grey.sum()), peak[grey], s=3.2, c=P.GRAYLT,
                       lw=0, alpha=0.60, zorder=3)
    ax.scatter(1.0 + rng.uniform(-0.19, 0.19, is_ap1.sum()), peak[is_ap1], s=9.0, c=P.RED,
               lw=0.25, edgecolors="white", zorder=5)

    ax.set_xlim(XLO, XHI)
    ax.set_ylim(YLO, YHI)
    ax.set_xticks(range(1, 7))
    ax.set_yticks([0, 2, 4, 6, 8, 10, 12, 14])
    frame(ax, "labels in which the motif is a marker (of six)",
          "motif enrichment, largest\nacross those labels")
    ax.xaxis.labelpad = 11

    # How many motifs sit in each column, under the tick numbers, so the panel carries the
    # distribution as well as the effect sizes; x in data, y in axes fraction, so the row sits at a
    # fixed distance below the spine whatever the y limits do. The discard count is red because it
    # is the number the rule removes.
    tx = matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes)
    for k in range(1, 7):
        ax.text(k, -0.072, f"{counts[k]}", fontsize=AXIS, ha="center", va="top", transform=tx,
                color=P.RED if k == 1 else P.GRAY, fontweight="bold" if k == 1 else "normal",
                clip_on=False)
    # one word under the shaded stratum instead of the two-line "excluded from Fig. 3d" caveat
    # that used to sit inside the plotting area
    ax.text(1, -0.155, "discarded", fontsize=AXIS, ha="center", va="top", transform=tx,
            color=P.RED, clip_on=False)
    # The row tag goes OUTSIDE the axes, under the y tick labels. Inside, left-aligned at the first
    # column, it printed straight through the red 201, because the x = 1 column sits 7 mm from the
    # spine. Out here it is clear of the rotated y label, which occupies only the middle of the
    # panel's height and never reaches below the axes.
    ax.text(-0.015, -0.072, "motifs", fontsize=AXIS, ha="right", va="top",
            transform=ax.transAxes, color=P.GRAY, clip_on=False)

    # Above the dashed line, not below it: below, this ran level with the tallest point in the
    # four-label column, at 5.75.
    ax.text(XHI - 0.05, elig_max + 0.28, f"strongest eligible, FOXA1 {elig_max:.2f}",
            fontsize=AXIS, ha="right", va="bottom", color=P.GRAY)

    # THE NAMED BLOCK, as a two-column key in the empty upper right. Leader lines to twelve points
    # spanning 5.62 to 11.74 were tried first and are unreadable at 85 mm: seven of the twelve sit
    # within 0.7 of each other, so the leaders cross. The key is ordered by effect size, which is
    # also the order the points stack, so the mapping is legible without a single line drawn. It
    # is placed in axes fractions rather than data units because the region it must stay inside is
    # the empty upper right of the PANEL, which is a geometric fact, not a data one.
    ap1 = peak[is_ap1].sort_values(ascending=False)
    ax.text(0.255, 0.995, "AP-1 / bZIP block, marker of Normal myoepithelial only",
            fontsize=AXIS, ha="left", va="top", color=P.RED, transform=ax.transAxes,
            linespacing=1.45)
    for i, (tf, v) in enumerate(ap1.items()):
        cx = 0.255 + 0.235 * (i // 4)
        cy = 0.885 - 0.058 * (i % 4)
        ax.text(cx, cy, tf, fontsize=AXIS, ha="left", va="center", color=P.NAVY, style="italic",
                transform=ax.transAxes)
        ax.text(cx + 0.195, cy, f"{v:.2f}", fontsize=AXIS, ha="right", va="center", color=P.GRAY,
                transform=ax.transAxes)

    PS.audit(fig, {"motifs": AXIS, "counts": AXIS, "key": AXIS, "axis": AXIS, "axis labels": LAB},
             "S4b motif selection audit")
    PS.save(fig, f"{outdir('b')}/S4b_motif_selection_audit")
    print(f"      {len(M)} motifs; {counts[1]} marker in exactly one label, {int(counts.loc[2:].sum())} "
          f"eligible in {patterns} distinct support patterns")
    print("      support strata 1..6: " + ", ".join(f"{k}:{counts[k]}" for k in range(1, 7)))
    print(f"      largest eligible {elig_max:.2f} (FOXA1); largest excluded {peak[nlab == 1].max():.2f} "
          f"({peak[nlab == 1].idxmax()}); the top {int((peak > elig_max).sum())} of the file are all excluded")
    one = pd.DataFrame({"label": lab_of[nlab == 1], "peak": peak[nlab == 1]})
    print("      single-label motifs by label: " +
          ", ".join(f"{k} {v}" for k, v in one["label"].value_counts().items()))
    print(f"      Normal_Myoepithelial is {100 * (s[s.label == 'Normal_Myoepithelial'].dataset == 'Fang_2024').mean():.1f}% "
          f"Fang '24 ({int((s[s.label == 'Normal_Myoepithelial'].dataset == 'Fang_2024').sum()):,} of {int(nuc['Normal_Myoepithelial']):,})")


if __name__ == "__main__":
    want = sys.argv[1:] or ["a", "b"]
    for L in want:
        {"a": panel_a, "b": panel_b}[L]()
