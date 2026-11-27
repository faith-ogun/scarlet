#!/usr/bin/env python3
"""Builds panels of Figure 5 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

ROOT = "/path/to/scarlet"
G = f"{ROOT}/analysis/layer2b_grammar/outputs"
PAN = f"{HERE}/panels"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT
# one-sided quantity, so the upper half of the house diverging ramp, as Figure 3d and S5a do
SEQ = LinearSegmentedColormap.from_list("rdbu_r_upper",
                                        plt.get_cmap("RdBu_r")(np.linspace(0.5, 1.0, 256)))
# THE FOUR-WAY COMPARTMENT SPLIT, IDENTICAL TO FIGURE 1'S. An earlier version of this figure used
# a three-way split that folded the normal epithelial labels in with the malignant ones, which is
# not the atlas's own grouping and made Figure 5 disagree with Figure 1 about what a compartment
# is. The lists below are copied from `writing/figures/build_figure1_v2.py` and the colours come
# from `P.COMPARTMENT`, so the two figures cannot drift apart again.
MALIG = ["Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR",
         "Basal_like_EMT", "HER2_Epithelial", "HER2_Luminal"]
NORMEPI = ["Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"]
STROMAL = ["Stromal_CAF", "Endothelial"]
IMMUNE = ["CD4_T", "CD8_T", "Treg", "NK", "B_cell", "Plasma", "DC", "Mast", "Monocyte",
          "Macrophage"]          # Cycling_T is out of Layer 2b at 911 nuclei, so 10 not 11
COMPART = ({c: "malignant epithelial" for c in MALIG}
           | {c: "normal epithelial" for c in NORMEPI}
           | {c: "stromal" for c in STROMAL}
           | {c: "immune" for c in IMMUNE})
CCOL = {"malignant epithelial": P.COMPARTMENT["Malignant epithelial"],
        "normal epithelial": P.COMPARTMENT["Normal epithelial"],
        "stromal": P.COMPARTMENT["Stromal"],
        "immune": P.COMPARTMENT["Immune"]}


def outdir(letter):
    d = os.environ.get("F5_OUT") or f"{PAN}/{letter}"   # 27 Nov 2026: final production override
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


def load():
    m = pd.read_csv(f"{G}/g4_motif_named.csv")
    s = pd.read_csv(f"{G}/g4_motifs_named.csv")
    return m, s


# =================================================================================================
# THE TWO FILTERS, both pre-specified in the plan, applied before any panel reads the lexicon.
#
#   1. A SINGLETON CLUSTER CANNOT ENTER A CROSS-CELL-TYPE COMPARISON. A motif built from one
#      pattern has never been corroborated by a second model, and by construction a one-pattern
#      cluster is also a one-cell-type cluster, so "found in exactly one cell type" and "never
#      corroborated" are the same statement, not two. Plan confound 6.
#   2. A SUPPORT FLOOR, because breadth is confounded by support. Spearman 0.891 against total
#      seqlets, 0.634 against median seqlets per cell type. The sixteen singletons carry 20 to 150
#      seqlets against 690 for the universal core, and six of the sixteen carry a name that is
#      already elsewhere in the lexicon (CEBPA twice, CTCF, KLF12, SOX10, SP1). They are noisy
#      matrices that could not reach the similarity threshold, not private factors. Plan confound 1.
#      The floor sits at 100 and not higher because 150 would drop YY1, which is in all twenty-two
#      cell types across twenty-five corroborating patterns and is excluded by nothing but its own
#      per-instance count. A floor that removes a motif the panel's own headline counts is wrong.
#
# The floor is swept and printed rather than chosen quietly, exactly as the similarity threshold was.
# =================================================================================================
FLOOR = 100.0   # median seqlets per cell type, in the cell types where the motif occurs


def lexicon(floor=FLOOR):
    """motif table with per-cell-type support, and the two filters as columns."""
    m = pd.read_csv(f"{G}/g4_motif_named.csv")
    s = pd.read_csv(f"{G}/g4_motifs_named.csv")
    med = m.groupby("motif").n_seqlets.median().rename("med_per_ct")
    s = s.merge(med, on="motif")
    s["singleton"] = s.n_patterns == 1
    s["keep"] = (~s.singleton) & (s.med_per_ct >= floor)
    return m, s


def compartments(m, s):
    m = m.copy()
    m["comp"] = m.cell_type.map(COMPART)
    out = {}
    for mo, g in m.groupby("motif"):
        u = g.drop_duplicates("cell_type").comp.value_counts()
        out[mo] = (u.idxmax(), u.max() / u.sum())
    return out


def sweep():
    m, _ = lexicon()
    cmp_ = compartments(m, None)
    print("  support floor sweep (median seqlets per cell type)")
    print("   floor   motifs kept   of which in all 22   restricted   compartment-pure")
    for f in (0, 50, 100, 150, 300, 600):
        _, s = lexicon(f)
        k = s[s.keep]
        r = k[k.n_cell_types < 22]
        pure = sum(cmp_[mo][1] == 1.0 for mo in r.motif)
        print(f"   {f:5.0f}   {len(k):10d}   {int((k.n_cell_types == 22).sum()):18d}"
              f"   {len(r):10d}   {pure:16d}")


# =================================================================================================
# a  THE LEXICON. the universal core over the restricted shell, cell types across. 170 x 134 mm.
# =================================================================================================
def panel_a():
    m, s = lexicon()
    cts = sorted(m.cell_type.unique(), key=lambda c: (list(CCOL).index(COMPART[c]), c))
    # share is computed against the WHOLE lexicon's seqlets in that cell type, not against the
    # rows drawn, so filtering rows out cannot inflate the ones that remain.
    piv = (m.pivot_table(index="motif", columns="cell_type", values="n_seqlets", aggfunc="sum")
            .reindex(columns=cts).fillna(0.0))
    frac = piv.div(piv.sum(axis=0).replace(0, np.nan), axis=1)

    k = s[s.keep]
    core = k[k.n_cell_types == 22].sort_values("n_seqlets", ascending=False)
    rest = k[k.n_cell_types < 22].sort_values(["n_cell_types", "n_seqlets"], ascending=False)
    blocks = [("in all 22 cell types", core), ("restricted", rest)]
    GAP = 0.9
    nrow = len(core) + len(rest)
    lim = float(np.nanpercentile(frac.to_numpy()[frac.to_numpy() > 0], 95))

    FH = 146.0
    ROW = 2.84                      # mm per row: the pitch a 7 pt label needs
    gh = (nrow + GAP) * ROW / FH    # grid height as a figure fraction
    b0 = 0.152
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(FH)))
    # the gutter is measured off the renderer, not guessed: the names carry family suffixes and
    # the two-family labels ("NRF1 or KLF/SP") are the widest thing on the panel.
    dn = pd.concat([core, rest])
    _d = set(dn.motif_name[dn.motif_name.duplicated(keep=False)])
    names = [f"{r.motif_name}{' m%d' % r.motif if r.motif_name in _d else ''}  {int(r.n_patterns)}"
             for _, r in dn.iterrows()]
    L = PS.widest(fig, names, AXIS, style="italic") / PS.mm(170) + 0.020
    ax = fig.add_axes([L, b0, 0.773 - L, gh])
    ax.set_xlim(0, len(cts)); ax.set_ylim(0, nrow + GAP); ax.invert_yaxis()

    # four clusters are unmatched and two are E-box, so a bare name would put the same label on
    # two different rows. Where a name repeats among the drawn rows it carries its motif id.
    drawn = pd.concat([core, rest])
    dup = set(drawn.motif_name[drawn.motif_name.duplicated(keep=False)])
    lab = {r.motif: (f"{r.motif_name} m{r.motif}" if r.motif_name in dup else r.motif_name)
           for _, r in drawn.iterrows()}

    yt, yl, ymid = [], [], []
    y = 0.0
    for title, blk in blocks:
        M = frac.reindex(blk.motif).to_numpy()
        ax.pcolormesh(np.arange(len(cts) + 1), y + np.arange(len(blk) + 1), M,
                      cmap=SEQ, vmin=0, vmax=lim, edgecolors=P.INK, linewidth=0.18)
        yt += list(y + np.arange(len(blk)) + 0.5)
        yl += [f"{lab[r.motif]}  {int(r.n_patterns)}" for _, r in blk.iterrows()]
        ymid.append((title, y + len(blk) / 2))
        y += len(blk) + GAP
    im = plt.cm.ScalarMappable(cmap=SEQ, norm=plt.Normalize(0, lim))

    ax.set_xticks(np.arange(len(cts)) + 0.5)
    ax.set_xticklabels([c.replace("_", " ") for c in cts], fontsize=AXIS, rotation=38,
                       ha="right", rotation_mode="anchor")
    ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=AXIS, style="italic")
    for t in ax.get_xticklabels():
        t.set_color(P.INK)
    # the Tn5 and DNase clusters are the bias model leaking, not factors. Grey so a reader does
    # not read them off the panel as biology; the legend says what they are.
    order = list(core.motif_name) + list(rest.motif_name)
    art = re.compile(r"tn5|dnase", re.I)
    for t, nm in zip(ax.get_yticklabels(), order):
        t.set_color(P.GRAYLT if art.search(nm) else P.INK)
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for title, ym in ymid:
        ax.text(len(cts) + 0.45, ym, title, fontsize=AXIS, rotation=270, va="center",
                ha="left", color=P.INK)

    cs = fig.add_axes([L, b0 + gh + 0.008, 0.773 - L, 0.013])
    cs.set_xlim(0, len(cts)); cs.set_ylim(0, 1); cs.axis("off")
    from matplotlib.patches import Rectangle
    for j, c in enumerate(cts):
        cs.add_patch(Rectangle((j, 0), 1, 1, facecolor=CCOL[COMPART[c]], lw=0))
    for comp in CCOL:
        ix = [j for j, c in enumerate(cts) if COMPART[c] == comp]
        cs.text(np.mean(ix) + 0.5, 1.6, comp.replace(" epithelial", "\nepithelial"),
                fontsize=AXIS, ha="center", va="bottom", color=CCOL[comp], fontweight="bold",
                linespacing=1.0)

    cax = fig.add_axes([0.868, b0 + gh * 0.62, 0.011, gh * 0.34])
    cb = fig.colorbar(im, cax=cax, extend="max")
    # The denominator is all positive-contribution seqlets in the cell type (all 73 motif
    # clusters), so the label says positive seqlets
    cb.set_label("share of that cell type's positive seqlets", fontsize=AXIS, labelpad=3)
    cb.ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
    cb.outline.set_linewidth(0.4)
    PS.audit(fig, {"motifs": AXIS, "cell types": AXIS, "key": AXIS}, "F5a lexicon")
    PS.save(fig, f"{outdir('a')}/F5a_motif_lexicon")
    cmp_ = compartments(m, s)
    pure = [r.motif_name for _, r in rest.iterrows() if cmp_[r.motif][1] == 1.0]
    print(f"      {len(s)} motifs from {len(m)} patterns; {len(k)} pass both filters")
    print(f"      {len(core)} in all 22, {len(rest)} restricted, "
          f"{len(pure)} of them in one compartment only: {', '.join(pure)}")


# =================================================================================================
# b  BREADTH AGAINST SUPPORT. why the one-cell-type class is not a private-factor class. 85 x 68 mm.
# =================================================================================================
def panel_b():
    m, s = lexicon()
    cnt = (s.assign(bin=np.where(s.keep, "keep", "low"))
            .pivot_table(index="n_cell_types", columns="bin", values="motif", aggfunc="count")
            .reindex(range(1, 23)).fillna(0))
    for c in ("keep", "low"):
        if c not in cnt: cnt[c] = 0.0
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(68)))
    ax = fig.add_axes([0.150, 0.190, 0.815, 0.720])
    x = cnt.index.to_numpy()
    ax.bar(x, cnt["keep"], color=P.RED, width=0.78, zorder=3, label="lexicon member")  # 27 Nov 2026: was "corroborated"
    ax.bar(x, cnt["low"], bottom=cnt["keep"], color=P.GRAYLT, width=0.78, zorder=3,
           label="not in the lexicon")  # 27 Nov 2026: one pattern, or below the floor
    tot = cnt.sum(axis=1)
    for k, v in tot.items():
        if v:
            ax.text(k, v + 0.5, f"{int(v)}", ha="center", fontsize=AXIS, color=P.GRAY)
    ax.set_xticks([1, 5, 10, 15, 20, 22])
    ax.set_ylim(0, tot.max() * 1.30)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    frame(ax, "cell types the motif is found in, of 22", "motifs")
    lg = ax.legend(fontsize=AXIS, frameon=False, loc="upper center", handlelength=1.0,
                   handletextpad=0.4, borderpad=0.1, labelspacing=0.25)
    for t in lg.get_texts():
        t.set_color(P.INK)
    PS.audit(fig, {"counts": AXIS, "axis": AXIS, "axis labels": LAB}, "F5b breadth against support")
    PS.save(fig, f"{outdir('b')}/F5b_breadth_against_support")
    print("      breadth: " + ", ".join(f"{k}:{int(v)}" for k, v in tot.items() if v))
    print(f"      of the {int(tot[1])} found in one cell type, "
          f"{int(cnt.loc[1, 'keep'])} are corroborated")


# =================================================================================================
# c  SOFT SYNTAX AND NO HARD SYNTAX. the section's centre. 170 x 74 mm.
#
# Liu et al. 2026 separate hard syntax, where spacing AND orientation are fixed, from soft syntax,
# where two factors co-occur with a preferred separation and no orientation rule. The two axes of
# that distinction are the two left blocks here, and SCARLET's lexicon sits entirely on the soft
# side. Spacing is against the stratified null, the harder of g6's two: it removes 169 of the 387
# pairs the free permutation called and gains 5, a net 164.
#
# THE ORIENTATION BLOCK IS THE POOLED TEST, NOT g6's PER-CELL-TYPE ONE, and the first version of
# this panel was wrong to put them on one pair of axes. g6 scored orientation by permutation at
# NPERM 2,000, so its smallest possible p was 5.0e-4 and BH over 484 tests made the best
# attainable q 0.24: **no pair could have been called however strong its bias**. It was also
# underpowered, able to see only a same-strand fraction outside 0.37 to 0.63 when the observed
# values ran 0.374 to 0.664. g7 pools each pair over the cell types it occurs in, 158,011
# close-pair observations across 316 pairs, tests the 2x2 association by Cochran-Mantel-Haenszel
# stratified on cell type, and brings the detectable deviation to 0.076. The answer survives:
# one pair of 316, and both of its partners are ETS-family matrices.
# =================================================================================================
def _hist(row, col):
    return np.array([float(v) for v in row[col].split(",")])


def panel_c():
    t = pd.read_csv(f"{G}/g6_syntax_pairs.csv")
    o = pd.read_csv(f"{G}/g7_orientation.csv")
    h = pd.read_csv(f"{G}/g6_syntax_hists.csv")
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(89)))   # 74 + 15, the author 28 Sept

    # ---- left: where the spacing excess sits --------------------------------------------------
    sg = t[t.q_strat < 0.05]
    ax = fig.add_axes([0.065, 0.1247, 0.230, 0.8005])
    cnt = sg.strat_bin.value_counts().reindex(range(20, 200, 10)).fillna(0)
    ax.bar(cnt.index, cnt.values, width=8, color=P.RED, zorder=3)
    frame(ax, "separation of the excess (bp)", "motif pairs")
    ax.set_xticks([20, 50, 100, 150])
    ax.text(0.96, 0.95, f"{len(sg)} of {len(t)} pairs\nconstrain spacing", transform=ax.transAxes,
            fontsize=AXIS, ha="right", va="top", color=P.INK)

    # ---- middle: orientation, pooled, against the distribution it would have under no rule ----
    ax2 = fig.add_axes([0.395, 0.1247, 0.195, 0.8005])
    z = o.z_orientation.dropna().to_numpy()
    ed = np.arange(-4.5, 4.75, 0.5)
    hn, _, _ = ax2.hist(z, bins=ed, color=P.GRAYLT, zorder=3)
    xs = np.linspace(-4.5, 4.5, 200)
    ax2.plot(xs, len(z) * 0.5 * np.exp(-xs ** 2 / 2) / np.sqrt(2 * np.pi), color=P.INK, lw=0.7,
             zorder=4)
    # headroom, so the annotation sits in a clear band rather than on the distribution. The taller
    # panel made the bars taller too and the note ended up inside them.
    ax2.set_ylim(0, hn.max() * 1.42)
    frame(ax2, "orientation, z pooled over cell types", "motif pairs")
    nsig = int((o.q_orientation < 0.05).sum())
    ax2.text(0.02, 0.98, f"{nsig} of {len(o)} pairs\nconstrain orientation", transform=ax2.transAxes,
             fontsize=AXIS, ha="left", va="top", color=P.INK)

    # ---- right: three exemplars ---------------------------------------------------------------
    pick = [("DC", "ETS family", "RUNX family"), ("Treg", "RUNX family", "AP-1 family"),
            ("Basal_Myoepithelial", "TEAD family", "forkhead or SOX")]
    edges = np.arange(0, 470, 10)
    mid = edges[:-1] + 5
    show = mid <= 200
    # 27 Nov 2026: the grammar tables store motif names as labels from before the full TOMTOM
    # parse, so motif 45 still reads "forkhead or SOX" there. Rows are still picked by those stored
    # labels; the TITLE now prints each motif's current name, looked up by motif number, with the
    # m-number when two lexicon motifs share a name, as panel a does.
    _cur = pd.read_csv(f"{G}/g4_motifs_named.csv").set_index("motif").motif_name
    _dup = set(_cur[_cur.duplicated(keep=False)])

    def _disp(mo):
        n = _cur[int(mo)]
        return f"{n} m{int(mo)}" if n in _dup else n
    for i, (ct, na, nb) in enumerate(pick):
        r = h[(h.cell_type == ct) & (((h.name_a == na) & (h.name_b == nb)) |
                                     ((h.name_a == nb) & (h.name_b == na)))]
        if not len(r):
            continue
        r = r.iloc[0]
        ob, mu, sd = _hist(r, "obs"), _hist(r, "strat"), _hist(r, "strat_sd")
        a3 = fig.add_axes([0.758, 0.7268 - i * 0.2952, 0.222, 0.1983])
        a3.fill_between(mid[show], (mu - sd)[show], (mu + sd)[show], color=P.BORDER, lw=0, zorder=2)
        a3.plot(mid[show], mu[show], color=P.GRAY, lw=0.6, zorder=3)
        a3.plot(mid[show], ob[show], color=P.RED, lw=0.8, zorder=4)
        a3.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
        for sp in ("top", "right"):
            a3.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            a3.spines[sp].set_linewidth(0.4)
        a3.set_xlim(0, 200)
        ida, idb = (r.motif_a, r.motif_b) if r.name_a == na else (r.motif_b, r.motif_a)
        a3.text(0.0, 1.06, f"{_disp(ida)} + {_disp(idb)}", transform=a3.transAxes, fontsize=AXIS,
                ha="left", va="bottom", color=P.INK)
        a3.text(0.97, 0.95, ct.replace("_", " "), transform=a3.transAxes, fontsize=AXIS,
                ha="right", va="top", color=CCOL[COMPART[ct]])
        if i == 2:
            a3.set_xlabel("separation (bp)", fontsize=LAB, labelpad=2)
        if i == 1:
            a3.set_ylabel("regions", fontsize=LAB, labelpad=2)
    PS.audit(fig, {"axes": AXIS, "axis labels": LAB}, "F5c soft syntax")
    PS.save(fig, f"{outdir('c')}/F5c_soft_syntax")
    print(f"      spacing: {len(sg)} of {len(t)} pair-by-cell-type tests, median separation "
          f"{sg.strat_bin.median():.0f} bp")
    print(f"      orientation, pooled: {nsig} of {len(o)} pairs, "
          f"{int(o.n.sum()):,} close-pair observations, z sd {z.std():.2f} against 1.00")


# =================================================================================================
# d  THE PREDICTED CISTROMES. how much of the landscape the lexicon accounts for. 170 x 64 mm.
#
# A cistrome is the set of regions a factor occupies, and ChromBPNet gives a PREDICTED one for
# free: every seqlet carries the region it came from, so the union of a motif's seqlet regions is
# where the model says that grammar is. The caveat belongs in the legend and is stated once: this
# is where the model places the grammar, not where a factor has been shown to bind.
#
# WHY THIS PANEL DOES NOT CONTRAST NORMAL AGAINST MALIGNANT, which is what the plan proposed. The
# atlas has three normal epithelial labels and two of them are myoepithelial, against seven
# malignant labels of which six are luminal. A normal-against-malignant slope over those groups is
# a myoepithelial-against-luminal slope wearing a different name, and it produces exactly the
# result a reader would over-read: TEAD down 1.84 log2 and GRHL2 up 1.78. Figure 4f already
# recorded this trap, where an earlier two-pole test flipped sign when the myoepithelial pole was
# swapped, and P84's promoter shift was retracted for the same reason. The paired test over motifs
# also finds no global change at all (Wilcoxon p 0.985), so there is no size effect to report and
# the redistribution cannot be separated from lineage with three normal labels. Both quantities
# here are defined per cell type and need no pole.
# =================================================================================================
def panel_d():
    m, s = lexicon()
    k = set(s[s.keep].motif)
    d = pd.read_csv(f"{G}/g5_seqlets.csv.gz")
    d = d[d.sign == "pos_patterns"].merge(m[["key", "motif"]], on="key")
    d = d[d.motif.isin(k)]
    cts = sorted(d.cell_type.unique(), key=lambda c: (list(CCOL).index(COMPART[c]), c))
    cov = (d.groupby("cell_type").example_idx.nunique() / 30000).reindex(cts)

    fig = plt.figure(figsize=(PS.mm(170), PS.mm(79)))   # 64 + 15, the author 28 Sept
    lab = [c.replace("_", " ") for c in cts]
    L = PS.widest(fig, lab, AXIS) / PS.mm(170) + 0.016
    ax = fig.add_axes([L, 0.1215, 0.415 - L, 0.8542])
    y = np.arange(len(cts))
    ax.barh(y, cov.to_numpy(), color=[CCOL[COMPART[c]] for c in cts], height=0.72, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=AXIS)
    ax.invert_yaxis()
    ax.set_xlim(0, 0.62)
    frame(ax, "share of the 30,000 interpreted regions", None)
    ax.tick_params(axis="y", length=0)
    for t in ax.get_yticklabels():
        t.set_color(P.INK)
    ax.axvline(float(cov.median()), color=P.INK, lw=0.4, ls=(0, (3, 2)), zorder=4)
    # against the shortest bar, which is the one row with clear space to the right of the median
    # line. On the bottom row it sat on the Treg bar's end.
    ax.text(float(cov.median()) + 0.012, float(np.argmin(cov.to_numpy())),
            f"median {cov.median():.2f}", fontsize=AXIS, color=P.INK, va="center")

    # ---- right: how concentrated that coverage is -------------------------------------------
    # THE CURVE IS A RUNNING UNION, NOT A CUMULATIVE SUM. Most covered regions carry more than
    # one motif, so adding the per-motif counts passes 100%: the first version of this panel
    # reported that five motifs accounted for 110.3% of covered regions.
    ax2 = fig.add_axes([0.560, 0.1215, 0.405, 0.8542])
    n5 = []
    for c in cts:
        g = d[d.cell_type == c]
        order = g.groupby("motif").example_idx.nunique().sort_values(ascending=False).index
        sets = {mo: set(v) for mo, v in g.groupby("motif").example_idx}
        tot = len(set().union(*sets.values()))
        seen, curve = set(), []
        for mo in order:
            seen |= sets[mo]
            curve.append(len(seen) / tot)
        ax2.plot(np.arange(1, len(curve) + 1), curve, lw=0.55,
                 color=CCOL[COMPART[c]], alpha=0.75, zorder=3)
        n5.append(curve[min(4, len(curve) - 1)])
    ax2.axhline(1.0, color=P.BORDER, lw=0.4, zorder=1)
    frame(ax2, "motifs, ranked by cistrome size", "covered regions accounted for")
    ax2.set_xlim(0, 30); ax2.set_ylim(0, 1.05)
    ax2.text(0.96, 0.10, f"five motifs account for\n{np.median(n5):.0%} of covered regions",
             transform=ax2.transAxes, fontsize=AXIS, ha="right", color=P.INK)
    PS.audit(fig, {"cell types": AXIS, "axes": AXIS, "axis labels": LAB}, "F5d cistromes")
    PS.save(fig, f"{outdir('d')}/F5d_cistromes")
    print(f"      lexicon covers {cov.min():.3f} to {cov.max():.3f} of the interpreted regions, "
          f"median {cov.median():.3f}")
    print(f"      five largest cistromes account for a median {np.median(n5):.1%} of covered regions")


# =================================================================================================
# e  WHAT THE CATALOGUE DOES NOT CONTAIN. 170 x 72 mm.
#
# This is the panel a motif-database analysis structurally cannot produce, because a catalogue
# method can only return what is in the catalogue. These are patterns the model learned, that
# recur across cell types, and that TOMTOM cannot name at q <= 0.05.
#
# NOT ALL OF THEM ARE FACTORS, AND THE PANEL SAYS SO RATHER THAN IMPLYING OTHERWISE. One is the
# Alu consensus, GCCTGTAATCCCAGCACTTTGGGAGGC, which is a repeat the model learned rather than a
# recognition site, and the Tn5 clusters are the bias model leaking. Both are marked. Calling the
# whole set "novel motifs" would be the overclaim this panel exists to avoid.
# =================================================================================================
BASE = {"A": "#2E7D32", "C": "#1F6FB2", "G": "#E58A00", "T": "#C8102E"}
BG4 = np.array([0.27, 0.23, 0.23, 0.27])
ALU = "GCCTGTAATCCCAGCACTTTGGGAGGC"          # AluY left arm, the diagnostic stretch


def _ic(pfm):
    q = np.clip(pfm, 1e-6, 1.0)
    q = q / q.sum(axis=1, keepdims=True)
    return (q * np.log2(q / BG4)).sum(axis=1)


def sequence_logo(ax, pfm):
    """an information-content logo: letter height is ic(position) x frequency(base)."""
    from matplotlib.textpath import TextPath
    from matplotlib.patches import PathPatch
    from matplotlib.transforms import Affine2D
    q = pfm / pfm.sum(axis=1, keepdims=True)
    h = _ic(pfm)[:, None] * q
    for i in range(len(pfm)):
        y = 0.0
        for j in np.argsort(h[i]):
            v = h[i, j]
            if v <= 0.01:
                continue
            tp = TextPath((0, 0), "ACGT"[j], size=1, prop=dict(family="DejaVu Sans", weight="bold"))
            bb = tp.get_extents()
            t = (Affine2D().translate(-bb.x0, -bb.y0)
                 .scale(1.0 / max(bb.width, 1e-9), v / max(bb.height, 1e-9))
                 .translate(i + 0.08, y) + ax.transData)
            ax.add_patch(PathPatch(tp, transform=t, facecolor=BASE["ACGT"[j]], lw=0))
            y += v
    ax.set_xlim(0, len(pfm)); ax.set_ylim(0, 2.0)
    ax.set_xticks([]); ax.set_yticks([0, 1, 2])
    ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1.5)
    for sp in ("top", "right", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_linewidth(0.4)


def panel_e():
    m, s = lexicon()
    pfms = np.load(f"{G}/g1_pfms.npz")
    un = (s[(s.motif_name == "unmatched") & (s.n_patterns > 1)]
          .sort_values(["n_cell_types", "n_seqlets"], ascending=False))
    cts = sorted(m.cell_type.unique(), key=lambda c: (list(CCOL).index(COMPART[c]), c))
    nrow = int(np.ceil(len(un) / 2))
    ROWH, TOP, BOT = 15.0, 5.0, 4.0          # mm: row pitch and the margins around the block
    FH = TOP + nrow * ROWH + BOT
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(FH)))
    f = lambda mm_from_top: 1 - mm_from_top / FH     # mm below the top edge -> figure fraction
    from matplotlib.patches import Rectangle
    for i, (_, r) in enumerate(un.iterrows()):
        cx, cy = i // nrow, i % nrow
        x0 = 0.045 + cx * 0.500
        top = TOP + cy * ROWH                         # mm from the top edge to this row's content
        g = m[m.motif == r.motif].sort_values("n_seqlets", ascending=False)
        pfm = pfms[g.iloc[0].key]
        cons = "".join("ACGT"[j] for j in pfm.argmax(axis=1))

        ax = fig.add_axes([x0, f(top + 8.5), 0.150, 8.5 / FH])
        sequence_logo(ax, pfm)
        if cy == 0:
            ax.set_ylabel("bits", fontsize=LAB, labelpad=2)

        xr = x0 + 0.176
        have = set(g.cell_type)
        tag = "Alu repeat" if ALU[:18] in cons or ALU[:18] in cons[::-1] else ""
        # the tag rides on the header line rather than beside it: as its own right-aligned text
        # it landed on top of the header, and the Alu consensus is the longest string on the panel
        head = f"{int(r.n_cell_types)} cell types, {int(r.n_seqlets):,} seqlets"
        fig.text(xr, f(top + 2.4), head + (f"   {tag}" if tag else ""), fontsize=AXIS,
                 va="baseline", color=P.RED if tag else P.GRAY)
        st = fig.add_axes([xr, f(top + 7.4), 0.145, 4.0 / FH])
        st.set_xlim(0, len(cts)); st.set_ylim(0, 1); st.axis("off")
        for j, c in enumerate(cts):
            st.add_patch(Rectangle((j + 0.1, 0.05), 0.8, 0.9, lw=0.25, edgecolor=P.BORDER,
                                   facecolor=CCOL[COMPART[c]] if c in have else "white"))
        fig.text(xr, f(top + 10.6), cons, fontsize=AXIS, va="baseline", color=P.INK,
                 family="monospace")
    PS.audit(fig, {"logos": AXIS, "labels": AXIS}, "F5e unnamed patterns")
    PS.save(fig, f"{outdir('e')}/F5e_unnamed_patterns")
    print(f"      {len(un)} corroborated motifs the catalogue cannot name, "
          f"{int(un.n_patterns.sum())} patterns, {int(un.n_seqlets.sum()):,} seqlets")
    print(f"      widest: {int(un.n_cell_types.iloc[0])} of 22 cell types")


# =================================================================================================
# f  THE EXTERNAL ANCHOR, AT THREE LEVELS. two hold and the third does not. 170 x 64 mm.
#
# This is the section's only external instrument, and the paper's other three (GTEx, CRISPRi,
# ENdb) all returned negatives, so it was built to be capable of returning one. It is read at
# three levels and the answer differs at each, which is the panel.
#
#   1. MOTIF IDENTITY, and it holds. Against a positional null that draws from the SAME 500 bp
#      window of the SAME region, so accessibility and region identity are held fixed, the
#      matching motif ranks at median percentile 0.152 of its antigen's column against 0.5 by
#      chance, p 2.0e-34. The de novo patterns sit on real binding sites at base-pair resolution.
#   2. CELL TYPE OF THE REGIONS, and it holds in both directions. This is the control the crossed
#      design needed and originally lacked: GATA3 was chosen as the positive control because it is
#      expressed in luminal breast AND T cells, and then the lexicon's GATA motif turned out to
#      occur in five cell types, four luminal and Mast, with no immune arm at all. A tissue-
#      specific factor's peaks land on the matching compartment's regions instead, needing no
#      motif and no cistrome: FOXA1 +0.68 log2 into luminal, SPI1 -1.20, IRF1 -1.29, ETS1 -1.41,
#      RUNX1 -1.15 into immune, six of seven tracks at p < 0.05.
#   3. CELL-TYPE-SPECIFIC PLACEMENT WITHIN A REGION, and it does NOT hold. Ten antigens with at
#      least five hg38 experiments in both the Breast and Blood classes, counts matched per
#      antigen, paired within cell type so the cistrome divides out: 3 of 9 tests run in the
#      predicted direction, sign test p 0.51, and CTCF, the cell-type-invariant negative control,
#      sits at 0.017 log2 units.
#
# BECAUSE LEVEL 2 WORKS, LEVEL 3's NULL IS A RESULT AND NOT A FLAT BATTERY, and the result is that
# cell-type specificity here lives in WHICH REGIONS ARE OPEN rather than in where inside a region
# the grammar sits. That is the same thing the rest of the section says from the other end: one
# largely shared grammar, deployed on each cell type's own peaks.
# =================================================================================================
def panel_f():
    rk = pd.read_csv(f"{G}/g8_chipatlas_ranks.csv")
    rc = pd.read_csv(f"{G}/g10_region_level_tests.csv")
    it = pd.read_csv(f"{G}/g9_interaction_tests.csv")
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(79)))   # 64 + 15, the author 28 Sept
    EPI, IMM = CCOL["malignant epithelial"], CCOL["immune"]
    # 27 Nov 2026, F5F_HEADINGS=1: the three levels get their own headings on the panel (they were
    # added by hand before), so the axes give up 4.6 mm at the top. Unset, as before.
    heads = bool(os.environ.get("F5F_HEADINGS"))
    AH = 0.7310 if heads else 0.7893

    # ---- 1 the anchor works: where the matching motif ranks in its antigen's column -----------
    ax = fig.add_axes([0.062, 0.1418, 0.205, AH])
    ax.hist(rk.pct, bins=np.arange(0, 1.05, 0.05), color=P.RED, zorder=3)
    ax.axvline(0.5, color=P.INK, lw=0.6, ls=(0, (3, 2)), zorder=4)
    frame(ax, "rank of the matching motif\nin its antigen's column", "tests")
    ax.text(0.97, 0.95, f"median {rk.pct.median():.2f}\nchance 0.50", transform=ax.transAxes,
            fontsize=AXIS, ha="right", va="top", color=P.INK)

    # ---- 2 the region-level control, both directions ------------------------------------------
    rc = rc.sort_values("log2_ratio")
    ax2 = fig.add_axes([0.400, 0.1418, 0.205, AH])
    y = np.arange(len(rc))
    ax2.barh(y, rc.log2_ratio, color=[EPI if t == "Breast" else IMM for t in rc.tissue],
             height=0.68, zorder=3)
    ax2.axvline(0, color=P.INK, lw=0.4, zorder=4)
    ax2.set_yticks(y); ax2.set_yticklabels(rc.factor, fontsize=AXIS)
    # the factor names carry the tissue, so no inline label has to sit anywhere near a bar
    for t, tis in zip(ax2.get_yticklabels(), rc.tissue):
        t.set_color(EPI if tis == "Breast" else IMM)
    # 27 Nov 2026: was "log2 own compartment / immune", wrong for the blood tracks. g10 divides the
    # median share of epithelial cell types' summits in the factor's peaks (luminal labels for a
    # breast track, all epithelial labels for a blood track) by the median share in immune cell types.
    frame(ax2, "log2 epithelial / immune,\nsummits in the factor's peaks", None)
    ax2.tick_params(axis="y", length=0)
    # Bars are sorted ascending, so the two positive breast bars are the top rows and run right,
    # which leaves the top-left corner the only region of this panel no bar can reach. Both
    # legend lines go there. Earlier versions put one label per row-block and both landed on a
    # bar, because ETS1 at -1.41 spans almost the full width of its row.
    ax2.text(0.03, 0.97, "breast tracks", transform=ax2.transAxes, fontsize=AXIS, color=EPI,
             ha="left", va="top", fontweight="bold")
    # 28 Nov 2026: "blood tracks" sits on the boundary between the two groups, between
    # TFAP2C (the last breast track) and CEBPB (the first blood track); at 0.855 it sat beside TFAP2C
    # and read as labelling it. Bars run ascending from y = 0, so that boundary is y = n_blood - 0.5.
    n_blood = int((rc.tissue != "Breast").sum())
    ax2.text(0.03, n_blood - 0.5 + 0.04, "blood tracks",
             transform=matplotlib.transforms.blended_transform_factory(ax2.transAxes, ax2.transData),
             fontsize=AXIS, color=IMM, ha="left", va="center", fontweight="bold")

    # ---- 3 and yet the within-region interaction is nothing -----------------------------------
    it = it.sort_values("diff")
    ax3 = fig.add_axes([0.760, 0.1418, 0.210, AH])
    y = np.arange(len(it))
    ctrl = it.antigen == "CTCF"
    ax3.barh(y, it["diff"], color=[P.GRAY if c else P.GRAYLT for c in ctrl], height=0.68, zorder=3)
    ax3.axvline(0, color=P.INK, lw=0.4, zorder=4)
    ax3.set_yticks(y)
    ax3.set_yticklabels([f"{a} / {m}" for a, m in zip(it.antigen, it.motif)], fontsize=AXIS)
    for t, c in zip(ax3.get_yticklabels(), ctrl):
        t.set_color(P.INK if c else P.GRAY)
    frame(ax3, "interaction, log2", None)
    ax3.tick_params(axis="y", length=0)
    ax3.set_xlim(-0.38, 0.52)
    # bottom rows carry the negative bars, so the bottom-right corner is the empty one here
    ax3.text(0.99, 0.04, f"{int((it['diff'] > 0).sum())} of {len(it)}\nin the predicted\ndirection",
             transform=ax3.transAxes, fontsize=AXIS, ha="right", va="bottom", color=P.INK,
             linespacing=1.15)
    if heads:
        fig.canvas.draw()
        rend = fig.canvas.get_renderer()
        HEADS = [(ax, "Motif identity", "the matching motif ranks near the top"),
                 (ax2, "Region-level cell type", "tracks favour their own compartment"),
                 (ax3, "Placement within a region", "no cell-type-specific placement")]
        for a_, h1, h2 in HEADS:
            x0 = a_.get_tightbbox(rend).transformed(fig.transFigure.inverted()).x0
            fig.text(x0, 1 - PS.mm(2.6) / PS.mm(79), h1, fontsize=AXIS, fontweight="bold",
                     color="#1A2744", ha="left", va="baseline")
            fig.text(x0, 1 - PS.mm(5.9) / PS.mm(79), h2, fontsize=AXIS, color=P.GRAY,
                     ha="left", va="baseline")
    PS.audit(fig, {"axes": AXIS, "labels": AXIS, "axis labels": LAB}, "F5f external anchor")
    PS.save(fig, f"{outdir('f')}/F5f_external_anchor")
    print(f"      identity: median rank percentile {rk.pct.median():.3f} of {len(rk)} tests")
    print(f"      region-level cell type: {int((rc.verdict == 'YES').sum())} of {len(rc)} tracks")
    print(f"      within-region interaction: {int((it['diff'] > 0).sum())} of {len(it)} "
          f"in the predicted direction")


if __name__ == "__main__":
    args = sys.argv[1:] or ["sweep", "a", "b", "c", "d", "e", "f"]
    for L in args:
        {"sweep": sweep, "a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d,
         "e": panel_e, "f": panel_f}[L]()
