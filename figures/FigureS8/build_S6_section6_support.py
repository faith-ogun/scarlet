#!/usr/bin/env python3
"""Builds panels of Figure S8 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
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
G = f"{ROOT}/analysis/layer2b_grammar/outputs"
PAN = f"{HERE}/panels"
CACHE = f"{HERE}/_cache"
matplotlib.rcParams.update(PS.RC)
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT

# THE FOUR-WAY COMPARTMENT SPLIT, IDENTICAL TO FIGURE 1'S AND TO FIGURE 5'S. Lists copied from
# `writing/figures/build_figure1_v2.py` lines 15 to 18, colours from `P.COMPARTMENT`, so the three
# figures cannot drift apart about what a compartment is. Cycling_T is out of Layer 2b permanently
# at 911 nuclei, so the immune list is 10 and the denominator is 22.
MALIG = ["Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR",
         "Basal_like_EMT", "HER2_Epithelial", "HER2_Luminal"]
NORMEPI = ["Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"]
STROMAL = ["Stromal_CAF", "Endothelial"]
IMMUNE = ["CD4_T", "CD8_T", "Treg", "NK", "B_cell", "Plasma", "DC", "Mast", "Monocyte",
          "Macrophage"]
COMPART = ({c: "malignant epithelial" for c in MALIG}
           | {c: "normal epithelial" for c in NORMEPI}
           | {c: "stromal" for c in STROMAL}
           | {c: "immune" for c in IMMUNE})
CCOL = {"malignant epithelial": P.COMPARTMENT["Malignant epithelial"],
        "normal epithelial": P.COMPARTMENT["Normal epithelial"],
        "stromal": P.COMPARTMENT["Stromal"],
        "immune": P.COMPARTMENT["Immune"]}

FLOOR = 100.0          # median seqlets per cell type, Figure 5's working support floor
SIM = 0.75             # g2's working PWM similarity threshold
QMAX = 0.05            # g4's naming threshold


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


def order_cts(cts):
    return sorted(cts, key=lambda c: (list(CCOL).index(COMPART[c]), c))


# =================================================================================================
# THE TWO KEY LAYOUTS, SHARED, BECAUSE FOUR PANELS EACH GREW THEIR OWN AND THEY DRIFTED APART.
#
# Every key here is text only: no marker, no frame, no matplotlib legend. The colour of the word is
# already the colour of the series, and a framed box at 7 pt eats a quarter of an 85 mm panel.
#
# **LINE_MM IS THE WHOLE POINT OF THE STACKED ONE.** The first drafts set the pitch in axes
# fractions, which meant the same three entries sat 3.7 mm apart in one panel and 4.4 mm apart in
# another, and at that spacing the block stops reading as one object and reads as three separate
# annotations competing with the data. 2.9 mm is 1.18 times the 7 pt body, which is tight enough to
# read as a block and loose enough not to touch. Pitch is fixed in MILLIMETRES so that a panel with
# a shorter axes does not silently get a different key.
# =================================================================================================
LINE_MM = 2.9


def stack(ax, entries, x=0.045, top=0.965, pitch_mm=LINE_MM):
    """A tight stacked key inside an axes, (text, colour) top down, pitch fixed in millimetres."""
    h_mm = ax.get_position().height * ax.figure.get_size_inches()[1] * PS.MM
    step = pitch_mm / h_mm
    for k, (txt, colr) in enumerate(entries):
        ax.text(x, top - k * step, txt, transform=ax.transAxes, fontsize=AXIS, color=colr,
                ha="left", va="top")


def rowkey(fig, entries, x0, y, gap_mm=2.21, right=False):
    """One key line across a figure. Widths come off the renderer, never from a guessed offset.

    Laid out left to right from a guess, S6a's right-hand key ran 5 mm past the canvas and PS.save
    reported a clip; `right=True` right-aligns the run to its own block instead.
    """
    w_in = fig.get_size_inches()[0]
    ent = [(t, c, b[0] if b else False) for t, c, *b in entries]
    wid = [PS.text_in(fig, t, AXIS, weight="bold" if b else "normal")[0] / w_in for t, _, b in ent]
    gap = gap_mm / PS.MM / w_in
    x = x0 - (sum(wid) + gap * (len(wid) - 1)) if right else x0
    for (txt, colr, b), w in zip(ent, wid):
        fig.text(x, y, txt, fontsize=AXIS, color=colr, va="baseline", ha="left",
                 fontweight="bold" if b else "normal")
        x += w + gap


# =================================================================================================
# THE THRESHOLD ENCODED IN THE MODEL DIRECTORY NAME, WHICH IS THE ONLY LOCAL RECORD OF IT.
#
# `09_pick_bias_and_train.sh` builds the argument as `own${TAG#_thr}` and then strips one leading
# zero, so `_thr08` becomes `own8` and `_thr12` stays `own12`. A surviving two-digit name therefore
# has no leading zero and is the threshold times ten; a three-digit name keeps its zero and is the
# threshold times a hundred, which is how Mast's `own046` encodes 0.46 after the 0.4/0.5 bracket.
# Asserted on all 22 rather than trusted, because a misparse here would silently mislabel the one
# thing this panel exists to show.
# =================================================================================================
def threshold(model):
    d = model.replace("chrombpnet_own", "")
    if not d.isdigit():
        raise SystemExit(f"cannot parse a bias threshold out of {model!r}")
    return int(d) / (100.0 if len(d) == 3 and d[0] == "0" else 10.0)


# =================================================================================================
# THE BIAS-LEAK CLUSTERS, UNDER A RULE THAT IS WRITTEN DOWN RATHER THAN EYEBALLED.
#
# A ChromBPNet bias model is meant to absorb the Tn5 insertion preference so the accessibility
# model never sees it. Where TF-MoDISco recovers a pattern that TOMTOM matches to TN5 or DNASE,
# some of it came through. Two definitions give different answers and neither is obviously right:
# clusters whose voted NAME is Tn5/DNase gives 4, and clusters holding at least one such pattern
# gives 8 and sweeps in the 60-pattern NRF1-or-KLF/SP cluster on a single match.
#
# The rule here is **at least half the cluster's patterns match TN5 or DNASE at match0**, and it
# separates cleanly: the six it keeps run 0.625 to 1.000 and the two it rejects sit at 0.200 and
# 0.033, so nothing is near the cut. It reproduces the recorded 8,592 of 623,630 positive seqlets,
# 1.38%, in 10 of 22 cell types exactly, which is the check that the recorded number and this rule
# are the same object. Significance is deliberately NOT required: a Tn5 match that misses q 0.05
# is still the model having learned the enzyme.
# =================================================================================================
def leak_motifs(m):
    import importlib.util
    sp = importlib.util.spec_from_file_location(
        "g4", f"{ROOT}/analysis/layer2b_grammar/scripts/g4_name_motifs.py")
    g4 = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(g4)
    x = m.assign(art=m.match0.map(g4.symbol).isin(["TN5", "DNASE"]))
    f = x.groupby("motif").art.mean()
    return set(f[f >= 0.5].index)


def lexicon():
    """Figure 5's lexicon and its two filters, recomputed here so S6 and F5 cannot disagree."""
    m = pd.read_csv(f"{G}/g4_motif_named.csv")
    s = pd.read_csv(f"{G}/g4_motifs_named.csv")
    med = m.groupby("motif").n_seqlets.median().rename("med_per_ct")
    s = s.merge(med, on="motif")
    s["keep"] = (s.n_patterns > 1) & (s.med_per_ct >= FLOOR)
    return m, s


# =================================================================================================
# a  THE TWENTY-TWO MODELS, ON ONE AXIS. 170 x 82 mm.
#
# Section 6 rests entirely on twenty-two ChromBPNet models and the paper never shows them. Four
# per-model quantities share the one y axis so a reader who suspects the section is carried by a
# few cell types can read across a row instead of taking it on trust.
#
# THE DENOMINATOR IS ALREADY COMMON AND THIS PANEL SAYS SO. Plan confound 1 was that seqlet counts
# are not comparable across cell types because a better model on more peaks yields more seqlets.
# It is closed by construction: every cell type contributed exactly 30,000 interpreted regions,
# asserted below by line count on all 22 `interpreted_regions/*.centres.tsv`. So the pattern,
# seqlet and pair counts drawn here are already on one denominator and need no matching.
#
# THE HEAD IS THE PROFILE HEAD, everywhere in section 6, which is plan confound 5. The counts head
# returns roughly half as many patterns and is a different object; nothing here mixes them.
# =================================================================================================
def panel_a():
    p = pd.read_csv(f"{G}/g1_patterns.csv")
    m, s = lexicon()
    t = pd.read_csv(f"{G}/g6_syntax_pairs.csv")

    # the common denominator, asserted rather than assumed
    nreg = {os.path.basename(f).split(".")[0]: sum(1 for _ in open(f"{G}/interpreted_regions/{f}"))
            for f in os.listdir(f"{G}/interpreted_regions") if f.endswith(".centres.tsv")}
    if len(nreg) != 22 or len(set(nreg.values())) != 1:
        raise SystemExit(f"interpreted regions are not uniform across 22 cell types: {nreg}")
    NREG = next(iter(nreg.values()))

    cts = order_cts(p.cell_type.unique())
    if len(cts) != 22:
        raise SystemExit(f"{len(cts)} cell types, expected 22 (Cycling_T is excluded, 911 nuclei)")
    mod = p.drop_duplicates("cell_type").set_index("cell_type").model
    thr = pd.Series({c: threshold(mod[c]) for c in cts})
    npos = p[p.sign == "pos_patterns"].groupby("cell_type").size().reindex(cts).fillna(0)
    nneg = p[p.sign == "neg_patterns"].groupby("cell_type").size().reindex(cts).fillna(0)

    lk = leak_motifs(m)
    pos_seq = m.groupby("cell_type").n_seqlets.sum().reindex(cts)
    leak_seq = m[m.motif.isin(lk)].groupby("cell_type").n_seqlets.sum().reindex(cts).fillna(0)
    leak_pct = 100 * leak_seq / pos_seq

    tested = t.groupby("cell_type").size().reindex(cts).fillna(0)
    free = t[t.q_spacing < 0.05].groupby("cell_type").size().reindex(cts).fillna(0)
    strat = t[t.q_strat < 0.05].groupby("cell_type").size().reindex(cts).fillna(0)

    FH = 82.0
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(FH)))
    lab = [c.replace("_", " ") for c in cts]
    L = PS.widest(fig, lab, AXIS) / PS.mm(170) + 0.014
    B, TOP = 10.0 / FH, 7.4 / FH                       # bottom for ticks, top for the two key lines
    H = 1 - B - TOP
    avail = 1 - L - 0.014
    GAPF = 0.042
    W = (avail - 3 * GAPF) / 4
    y = np.arange(len(cts))
    col = [CCOL[COMPART[c]] for c in cts]
    axes = []
    for i in range(4):
        ax = fig.add_axes([L + i * (W + GAPF), B, W, H])
        ax.set_ylim(-0.6, len(cts) - 0.4)
        ax.invert_yaxis()
        axes.append(ax)

    # ---- 1 the bias model each accessibility model was trained against ------------------------
    ax = axes[0]
    ax.hlines(y, 0, thr.to_numpy(), color=P.BORDER, lw=0.5, zorder=2)
    ax.scatter(thr.to_numpy(), y, s=6, c=col, lw=0, zorder=3)
    ax.set_xlim(0, 3.8)
    ax.set_xticks([0, 1, 2, 3])
    frame(ax, "bias threshold factor", None)
    ax.set_yticks(y)
    ax.set_yticklabels(lab, fontsize=AXIS)
    ax.tick_params(axis="y", length=0, pad=1.5)
    for tk, c in zip(ax.get_yticklabels(), cts):
        tk.set_color(CCOL[COMPART[c]])

    # ---- 2 what TF-MoDISco returned from the profile head -------------------------------------
    ax = axes[1]
    ax.barh(y, npos.to_numpy(), color=col, height=0.70, zorder=3)
    ax.barh(y, nneg.to_numpy(), left=npos.to_numpy(), color=P.GRAYLT, height=0.70, zorder=3)
    ax.set_xlim(0, 84)
    ax.set_xticks([0, 25, 50, 75])
    frame(ax, "patterns, profile head", None)

    # ---- 3 what the bias factorisation let through --------------------------------------------
    ax = axes[2]
    ax.barh(y, leak_pct.to_numpy(), color=P.GRAY, height=0.70, zorder=3)
    ax.set_xlim(0, 9.2)
    ax.set_xticks([0, 4, 8])
    frame(ax, "seqlets in bias-leak clusters (%)", None)

    # ---- 4 what each model contributed to the syntax result -----------------------------------
    ax = axes[3]
    ax.barh(y, tested.to_numpy(), color=P.BORDER, height=0.74, zorder=2)
    ax.barh(y, free.to_numpy(), color=P.GRAY, height=0.48, zorder=3)
    ax.barh(y, strat.to_numpy(), color=col, height=0.22, zorder=4)
    ax.set_xlim(0, 40)
    ax.set_xticks([0, 15, 30])
    frame(ax, "motif pairs", None)

    # EVERY BLOCK KEEPS ITS LEFT SPINE AND ONLY THE FIRST KEEPS THE NAMES. Blocks 2 to 4 were
    # drawn spineless on the argument that the row labels on block 1 carry the whole axis. They
    # do carry the rows, but with nothing at x = 0 the bars float and the third block, whose bars
    # are short and mostly empty, is the one that becomes hard to read. A 0.4 pt spine fixes it
    # for the cost of three hairlines; repeating the 22 names four times would cost 90 mm.
    for ax in axes[1:]:
        ax.set_yticks([])

    # ---- the key, two lines above the blocks, nothing else on the canvas ----------------------
    y0, y1 = 1 - 2.9 / FH, 1 - 6.1 / FH
    rowkey(fig, [(k, v, True) for k, v in CCOL.items()], 0.006, y0)
    rowkey(fig, [("positive", P.INK), ("negative", P.GRAYLT)], L + W + GAPF, y1)
    rowkey(fig, [("tested", P.GRAYLT), ("free null", P.GRAY), ("stratified null", P.INK)],
           L + 3 * (W + GAPF) + W, y1, right=True)

    PS.audit(fig, {"cell types": AXIS, "axes": AXIS, "key": AXIS, "axis labels": LAB},
             "S6a the 22 models")
    PS.save(fig, f"{outdir('a')}/S6a_model_provenance")
    print(f"      {len(cts)} models, {NREG:,} interpreted regions each, one common denominator")
    print(f"      bias threshold {thr.min():.2f} to {thr.max():.2f}, median {thr.median():.2f}; "
          f"{int((thr <= 1.2).sum())} of 22 at or below 1.2")
    print(f"      profile head {int(npos.sum())} positive and {int(nneg.sum())} negative patterns, "
          f"{int(npos.min())} to {int(npos.max())} positive per model")
    print(f"      bias-leak clusters {sorted(lk)}: {int(leak_seq.sum()):,} of "
          f"{int(pos_seq.sum()):,} positive seqlets ({100 * leak_seq.sum() / pos_seq.sum():.2f}%), "
          f"in {int((leak_seq > 0).sum())} of 22 cell types, worst {leak_pct.max():.2f}%")
    print(f"      spacing pairs per model: {int(tested.min())} to {int(tested.max())} tested, "
          f"{int(strat.min())} to {int(strat.max())} significant, all 22 represented")


# =================================================================================================
# b  WHAT TOMTOM ACTUALLY RETURNED. 85 x 52 mm.
#
# `modisco report` prints match0, match1 and match2 for EVERY pattern whatever the q, so a count of
# printed names is not a count of matches. This project has already withdrawn one claim to that
# effect: "1,155 of 1,155 patterns matched" was a count of rows, made against a parser that had
# taken num_seqlets as the q value in all 1,155 of them.
#
# Positive and negative patterns are drawn separately because only the positive ones enter the
# lexicon, and they are separately informative: the negative arm, which is sequence the model
# associates with LOWER accessibility, matches the catalogue far less well.
#
# A CUMULATIVE COUNT RATHER THAN A HISTOGRAM, because the two quantities a reader wants off this
# panel are both cumulative: how many patterns clear the naming cut, and where the middle of the
# distribution sits. A histogram over 21 decades answers neither without arithmetic.
# =================================================================================================
def panel_b():
    t = pd.read_csv(f"{G}/g3_tomtom.csv")
    p = pd.read_csv(f"{G}/g1_patterns.csv")
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(52)))
    ax = fig.add_axes([0.152, 0.205, 0.815, 0.740])
    out = {}
    for sign, colr, nm in (("pos_patterns", P.RED, "positive"),
                           ("neg_patterns", P.GRAY, "negative")):
        q = t[(t.sign == sign)].qval0.dropna().sort_values().to_numpy()
        ax.step(q, np.arange(1, len(q) + 1), where="post", color=colr, lw=0.9, zorder=3)
        ntot = int((p.sign == sign).sum())
        out[nm] = (len(q), ntot, int((q <= QMAX).sum()), float(np.median(q)))
    ax.set_xscale("log")
    ax.set_xlim(1e-22, 2.0)
    ax.set_xticks([1e-20, 1e-15, 1e-10, 1e-5, 1])
    ax.axvline(QMAX, color=P.INK, lw=0.6, ls=(0, (3, 2)), zorder=4)
    ax.set_ylim(0, 860)
    frame(ax, "TOMTOM q of the best match", "patterns, cumulative")
    # ONE LINE EACH AND ONE PITCH. The first draft wrapped the positive entry onto a second line
    # and left the other two unwrapped, and spread the three over 42% of the axes height, which
    # made the key rather than the two curves the first thing on the panel. The three now read as
    # one block in the corner the curves never reach, and the first two are deliberately parallel
    # so the eye compares 626 of 806 against 192 of 371 without re-reading the wording.
    def arm(nm):
        return f"{nm}  {out[nm][2]} of {out[nm][1]} at q ≤ {QMAX:g}"
    stack(ax, [(arm("positive"), P.RED), (arm("negative"), P.GRAY),
               (f"{int((t.qval0 >= 1.0).sum())} patterns at q = 1, "
                f"{int((t.qval0 > QMAX).sum())} above {QMAX:g}", P.GRAY)],
          x=0.024, top=0.965)
    PS.audit(fig, {"axes": AXIS, "labels": AXIS, "axis labels": LAB}, "S6b TOMTOM q")
    PS.save(fig, f"{outdir('b')}/S6b_tomtom_q")
    for k, (n, ntot, nsig, med) in out.items():
        print(f"      {k:8s} {n} of {ntot} patterns carry a q; {nsig} at q <= {QMAX:g}; "
              f"median q {med:.3g}")
    print(f"      all patterns: median q {t.qval0.median():.3g}, "
          f"{int((t.qval0 <= QMAX).sum())} of {len(t)} at q <= {QMAX:g}, "
          f"{int(t.qval0.isna().sum())} rows with no match at all")


# =================================================================================================
# c  THE TWO FREE PARAMETERS OF THE LEXICON. 85 x 52 mm.
#
# 73 motifs and the 39 that reach Figure 5a are both the output of a chosen number, and there are
# two: the PWM similarity at which patterns are called the same motif, and the support floor below
# which a motif is not carried into any comparison. `g2_match_patterns.py` prints its sweep and
# `build_F5_grammar.py sweep` prints the other, and neither has ever been drawn.
#
# THE SIMILARITY MATRIX IS RECOMPUTED HERE AND CHECKED AGAINST g2 RATHER THAN TRUSTED. g2 rebuilds
# the 806 by 806 matrix every run and keeps only the partition at 0.75, so a sweep needs the matrix
# back. It is recomputed with g2's own `best_sim`, cached under `_cache/`, and the partition it
# gives at 0.75 is asserted to be one-to-one with `g2_pattern_to_motif.csv` before anything is
# drawn. Four minutes on this machine, once.
#
# WHAT THE PANEL IS ACTUALLY FOR, and it is not the raw cluster count. The raw count runs 18 to 319
# across the sweep, a seventeen-fold range that would look alarming on its own. **The two filters
# absorb almost all of it**: the working lexicon runs 16 to 65, and the universal core never leaves
# 5 to 10 and sits at exactly 10 across the whole band 0.675 to 0.775. That is the sensitivity
# statement Figure 5a needs and it is new here.
# =================================================================================================
def _linkage():
    from scipy.cluster.hierarchy import linkage
    from scipy.spatial.distance import squareform
    os.makedirs(CACHE, exist_ok=True)
    f = f"{CACHE}/g2_similarity.npz"
    pat = pd.read_csv(f"{G}/g1_patterns.csv")
    pat = pat[pat.sign == "pos_patterns"].reset_index(drop=True)
    if not os.path.exists(f):
        print("      rebuilding the 806 x 806 similarity matrix with g2's own best_sim "
              "(about four minutes, cached afterwards)")
        # g2_match_patterns.py runs its whole analysis at module level, so importing it would
        # rerun the clustering and rewrite two outputs. Its two similarity functions are copied
        # verbatim instead; the partition they give at 0.75 is asserted against g2's own output
        # in _sweep_sim below, which is what makes the copy safe.
        MIN_OVERLAP = 6

        def rc(x):
            return x[::-1, ::-1]

        def best_sim(a, b):
            out = -1.0
            for mm in (b, rc(b)):
                la, lb = len(a), len(mm)
                for off in range(-(lb - MIN_OVERLAP), la - MIN_OVERLAP + 1):
                    s0, e0 = max(0, off), min(la, off + lb)
                    if e0 - s0 < MIN_OVERLAP:
                        continue
                    xx = a[s0:e0].ravel()
                    yy = mm[s0 - off:e0 - off].ravel()
                    sx, sy = xx.std(), yy.std()
                    if sx < 1e-9 or sy < 1e-9:
                        continue
                    r = float(((xx - xx.mean()) * (yy - yy.mean())).mean() / (sx * sy))
                    if r > out:
                        out = r
            return out

        z = np.load(f"{G}/g1_pfms.npz")
        Pm = [z[k] / np.clip(z[k].sum(axis=1, keepdims=True), 1e-9, None) for k in pat.key]
        n = len(Pm)
        S = np.eye(n)
        for i in range(n):
            for j in range(i + 1, n):
                S[i, j] = S[j, i] = best_sim(Pm[i], Pm[j])
        np.savez_compressed(f, S=S, keys=np.array(pat.key.tolist()))
    z = np.load(f)
    if list(z["keys"]) != list(pat.key):
        raise SystemExit("the cached similarity matrix is not in g1's pattern order; delete it")
    D = np.clip(1.0 - z["S"], 0, None)
    np.fill_diagonal(D, 0)
    return pat, linkage(squareform(D, checks=False), method="average")


def _sweep_sim():
    from scipy.cluster.hierarchy import fcluster
    pat, Z = _linkage()
    ref = pd.read_csv(f"{G}/g2_pattern_to_motif.csv")
    chk = pd.crosstab(pd.Series(fcluster(Z, 1 - SIM, criterion="distance")), ref.motif)
    if (chk > 0).sum(axis=1).max() != 1 or (chk > 0).sum(axis=0).max() != 1:
        raise SystemExit("the recomputed clustering does not reproduce g2 at 0.75")
    rows = []
    for t in np.arange(0.55, 0.9501, 0.0125):
        pat["m"] = fcluster(Z, 1 - t, criterion="distance")
        g = pat.groupby("m").agg(n_patterns=("key", "size"),
                                 n_cell_types=("cell_type", "nunique"),
                                 med=("n_seqlets", "median"))
        k = g[(g.n_patterns > 1) & (g.med >= FLOOR)]
        rows.append(dict(t=t, motifs=len(g), singletons=int((g.n_patterns == 1).sum()),
                         keep=len(k), all22=int((k.n_cell_types == 22).sum())))
    return pd.DataFrame(rows)


def _sweep_floor():
    m, _ = lexicon()
    s = pd.read_csv(f"{G}/g4_motifs_named.csv")
    med = m.groupby("motif").n_seqlets.median()
    s = s.assign(med=s.motif.map(med))
    rows = []
    for f in [0, 25, 50, 75, 100, 150, 200, 300, 400, 600, 800]:
        k = s[(s.n_patterns > 1) & (s.med >= f)]
        rows.append(dict(f=f, keep=len(k), all22=int((k.n_cell_types == 22).sum())))
    return pd.DataFrame(rows), len(s)


def panel_c():
    sw = _sweep_sim()
    fl, n_all = _sweep_floor()
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(52)))
    ax = fig.add_axes([0.140, 0.205, 0.345, 0.700])
    ax2 = fig.add_axes([0.618, 0.205, 0.345, 0.700])

    ax.plot(sw.t, sw.motifs, color=P.GRAYLT, lw=0.9, zorder=3)
    ax.plot(sw.t, sw.keep, color=P.RED, lw=0.9, zorder=4)
    ax.plot(sw.t, sw.all22, color=P.NAVY, lw=0.9, zorder=5)
    w = sw[np.isclose(sw.t, SIM)].iloc[0]
    ax.axvline(SIM, color=P.INK, lw=0.4, ls=(0, (3, 2)), zorder=2)
    for v, colr in ((w.motifs, P.GRAYLT), (w.keep, P.RED), (w.all22, P.NAVY)):
        ax.scatter([SIM], [v], s=5, c=[colr], lw=0, zorder=6)
    ax.set_yscale("log")
    ax.set_ylim(4, 700)
    ax.set_yticks([10, 100])
    ax.set_yticklabels(["10", "100"])
    ax.set_xlim(0.54, 0.96)
    ax.set_xticks([0.6, 0.75, 0.9])
    frame(ax, "PWM similarity", "motifs")

    ax2.axhline(n_all, color=P.GRAYLT, lw=0.9, zorder=3)
    ax2.plot(fl.f, fl.keep, color=P.RED, lw=0.9, zorder=4)
    ax2.plot(fl.f, fl.all22, color=P.NAVY, lw=0.9, zorder=5)
    wf = fl[fl.f == int(FLOOR)].iloc[0]
    ax2.axvline(FLOOR, color=P.INK, lw=0.4, ls=(0, (3, 2)), zorder=2)
    for v, colr in ((wf.keep, P.RED), (wf.all22, P.NAVY)):
        ax2.scatter([FLOOR], [v], s=5, c=[colr], lw=0, zorder=6)
    ax2.set_yscale("log")
    ax2.set_ylim(4, 700)
    ax2.set_yticks([10, 100])
    ax2.set_yticklabels(["10", "100"])
    ax2.set_xlim(-30, 830)
    ax2.set_xticks([0, 400, 800])
    frame(ax2, "support floor, seqlets", None)

    # THE KEY IS ABOVE THE AXES, NOT INSIDE THEM, and it is one line rather than three. Stacked
    # in the top left of the left block its longest entry reached x = 0.71 of the axes, and the
    # grey "all clusters" curve climbs to meet it there: the two were touching, with no white
    # between the word and the line it names. Nothing can be gained by moving the block down or
    # right, because the curve rises in both directions, so the key leaves the data area
    # altogether. It serves both blocks, which draw the same three series, and it uses the
    # measured left-to-right layout S6a already uses, so the two panels key the same way.
    # x starts at the left edge of the plotting area, 0.140, not at the canvas edge. At 0.010 the
    # key overhung the y-axis and read as if it were jutting out of the panel.
    rowkey(fig, [("all clusters", P.GRAYLT), ("pass both filters", P.RED),
                 ("in all 22 cell types", P.NAVY)], 0.140, 1 - 3.0 / 52.0)
    PS.audit(fig, {"axes": AXIS, "key": AXIS, "axis labels": LAB}, "S6c the two free parameters")
    PS.save(fig, f"{outdir('c')}/S6c_parameter_sweeps")
    print(f"      similarity: {int(sw.motifs.min())} to {int(sw.motifs.max())} raw clusters over "
          f"0.55 to 0.95, {int(sw.keep.min())} to {int(sw.keep.max())} after both filters")
    print(f"      the universal core holds at {int(sw.all22.min())} to {int(sw.all22.max())}; "
          f"exactly 10 from "
          f"{sw[sw.all22 == 10].t.min():.3f} to {sw[sw.all22 == 10].t.max():.3f}")
    print(f"      at the working {SIM}: {int(w.motifs)} clusters, {int(w.keep)} kept, "
          f"{int(w.all22)} in all 22, {int(w.singletons)} singletons")
    print("      floor sweep: " + ", ".join(f"{int(r.f)}:{int(r.keep)}" for _, r in fl.iterrows()))
    print(f"      the floor sits at {FLOOR:.0f} and not 150 because 150 takes the core from "
          f"{int(fl[fl.f == 100].all22.iloc[0])} to {int(fl[fl.f == 150].all22.iloc[0])}")


# =================================================================================================
# d  WHAT THE HARDER NULL DID. 85 x 44 mm.
#
# Figure 5c's headline is 223 of 484, and 223 is the survivor of a control. The free permutation
# called 387. Regions differ in how tightly their signal sits at the summit, so in a sharp region
# every motif lands near the centre and "both near the centre" reads as attraction; the stratified
# null permutes B only within quintiles of A's own distance from the window centre, so a centrally
# placed A can only receive a centrally placed B.
#
# THE MOVEMENT IS IN BOTH DIRECTIONS AND THE RECORD ONLY GIVES THE NET. 387 minus 223 is 164, but
# **169 pairs fell out and 5 came in**, and the five are the more interesting half: they are pairs
# whose excess the free null's own noise was hiding, and they sit at a median 90 bp against 30 for
# the pairs both nulls call.
#
# THE RIGHT-HAND BLOCK IS WHY THE REMOVED PAIRS WERE REMOVED. They are not a random 169: their
# excess sits further out, median 40 bp against 30 bp and none beyond 80 bp, which is the shape a
# region-level effect makes rather than a contact between two bound factors.
# =================================================================================================
def panel_d():
    t = pd.read_csv(f"{G}/g6_syntax_pairs.csv")
    free, strat = t.q_spacing < 0.05, t.q_strat < 0.05
    kept, gone, gain = t[free & strat], t[free & ~strat], t[~free & strat]
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(44)))
    ax = fig.add_axes([0.140, 0.235, 0.320, 0.700])
    ax2 = fig.add_axes([0.640, 0.235, 0.330, 0.700])

    # ---- left: the statistic itself, pair by pair, under the two nulls ------------------------
    grp = [(t[~free & ~strat], P.BORDER, 2), (gone, P.GRAY, 3), (kept, P.RED, 4),
           (gain, P.NAVY, 5)]
    for g, colr, zo in grp:
        ax.scatter(g.peak_z.abs(), g.strat_z.abs(), s=1.6, c=[colr], lw=0, zorder=zo,
                   rasterized=True)
    lim = 16.5
    ax.plot([0, lim], [0, lim], color=P.INK, lw=0.4, ls=(0, (3, 2)), zorder=6)
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xticks([0, 5, 10, 15])
    ax.set_yticks([0, 5, 10, 15])
    frame(ax, "free null, max |z|", "stratified null, max |z|")

    # ---- right: where the excess sits, for the pairs kept and the pairs removed ---------------
    # TWO OUTLINES AND NOT TWO FILLS. Filled and overlaid, the taller series hides the shorter one
    # wherever it is taller, so the reader sees the maximum of the two and reads it as one
    # distribution. Stepped, both are whole.
    ed = np.arange(15, 145, 10)
    ax2.hist(gone.peak_bin, bins=ed, histtype="step", color=P.GRAY, lw=0.8, zorder=3)
    ax2.hist(kept.strat_bin, bins=ed, histtype="step", color=P.RED, lw=0.8, zorder=4)
    ax2.set_xlim(15, 145)
    ax2.set_xticks([20, 60, 100, 140])
    frame(ax2, "separation (bp)", "motif pairs")

    # THE TOTAL LEADS AND THE THREE GROUPS FOLLOW, WHICH IS A CORRECTION AND NOT A TIDY-UP.
    # The key used to read "218 kept", and 218 is the number of pairs BOTH nulls call, not the
    # number that survives the stratified one. The survivor count is 223, it is Figure 5c's
    # headline, and reading 218 off this panel is exactly the mistake the wording invited. Both
    # numbers are right about their own quantity; only "kept" was wrong, because it reads as
    # "survived". The four entries now reconcile in front of the reader, 218 + 5 = 223, and the
    # top line is the one the rest of section 6 quotes. Colours are the point colours for the
    # three groups and ink for the total, which is not a group.
    stack(ax, [(f"{int(strat.sum())} stratified null", P.INK),
               (f"{len(kept)} both nulls", P.RED),
               (f"{len(gone)} removed", P.GRAY),
               (f"{len(gain)} gained", P.NAVY)], x=0.045, top=0.965)
    PS.audit(fig, {"axes": AXIS, "key": AXIS, "axis labels": LAB}, "S6d the two nulls")
    PS.save(fig, f"{outdir('d')}/S6d_spacing_nulls")
    print(f"      {int(free.sum())} pairs under the free null, {int(strat.sum())} under the "
          f"stratified, of {len(t)} tested")
    print(f"      {len(gone)} removed and {len(gain)} gained, a net {int(free.sum() - strat.sum())}")
    print(f"      the panel's four figures reconcile: {len(kept)} called by both + {len(gain)} "
          f"gained = {int(strat.sum())} surviving the stratified null, and {len(kept)} is NOT "
          f"the survivor count")
    print(f"      median |z| falls {t.peak_z.abs().median():.2f} to {t.strat_z.abs().median():.2f}")
    print(f"      separation: kept median {kept.strat_bin.median():.0f} bp, removed "
          f"{gone.peak_bin.median():.0f} bp, gained {gain.strat_bin.median():.0f} bp")


# =================================================================================================
# e  THE ANCHOR IS FLAT ACROSS COMPARTMENTS, AND THAT IS WHAT BOUNDS IT. 85 x 44 mm.
#
# Figure 5f's legend has to say that the ChIP-Atlas anchor validates motif IDENTITY and not
# cell-type-specific OCCUPANCY. Nothing in Figure 5 draws the evidence for that bound, so it
# arrives as an assertion. This is the evidence, and it is the control that was pre-specified
# before the anchor was run.
#
# WHAT SHOULD HAVE HAPPENED IF THE ANCHOR MEASURED OCCUPANCY. The 170 hg38 Breast experiments
# behind g8 are 33% MCF-7, 17% MDA-MB-231 and 14% T-47D, 63% in three cell lines
# (`analysis/_shared/chipseq/PROVENANCE_recovered.tsv`, verdict USED), so a breast-track anchor
# ought to work in the luminal and HER2 labels and fail in T cells. It works equally everywhere:
# four compartment medians inside 0.143 to 0.175 against 0.5 by chance. A JUND ChIP peak contains
# an AP-1 motif, so ANY cell type's AP-1 cistrome lands inside JUND peaks whether or not JUND is
# active there. **The flatness is diagnostic, not noise**, and with breast-only tracks the design
# structurally cannot do better.
#
# THE p IS NOT DRAWN AND THAT IS DELIBERATE. Cell types are not independent: their cistromes and
# their peak sets overlap heavily, so any test across them treats correlated observations as
# independent. The medians and the spread are the evidence here; the caveat belongs in the legend.
# =================================================================================================
def panel_e():
    rk = pd.read_csv(f"{G}/g8_chipatlas_ranks.csv")
    rk["comp"] = rk.cell_type.map(COMPART)
    if rk.comp.isna().any():
        raise SystemExit("a cell type in g8 is outside the four-way compartment map")
    order = list(CCOL)[::-1]
    fig = plt.figure(figsize=(PS.mm(85), PS.mm(44)))
    lab = list(order)
    med = {c: float(np.median(rk[rk.comp == c].pct.to_numpy())) for c in order}

    # THE MEDIAN IS A MARKER IN ITS OWN ROW AND A NUMBER IN ITS OWN COLUMN, AND THAT IS THE
    # SECOND DESIGN. The first drew a short tick and its value in the GAP BELOW each strip, at
    # y = i - 0.44 and i - 0.50, which put the number nearer the next compartment down than the
    # one it belonged to, and dropped it on the point cloud besides. Four numbers floating in
    # the middle of a scatter, half a row out of position, cannot be attached to anything.
    #
    # The fix is two separate jobs done in two places. WHERE the median falls is a marker in the
    # row itself: an ink diamond, 2.4 times the diameter of a dot and a different shape, with a
    # white edge so it separates from whatever it lands on, and one per row, so it cannot be
    # read as another observation. WHAT the median is, is a number in a reserved column at the
    # right, one per row, vertically centred on the row and in the row's own colour, where the
    # cloud never reaches. The axis is narrowed by the width of that column, measured off the
    # renderer, rather than the numbers being laid over the data.
    #
    # REJECTED: a vertical rule through the whole strip, which reads as a box plot and implies
    # quartiles that are not drawn; and the number beside the marker inside the row, which is
    # unambiguous about the row but lands right back on the densest part of the cloud.
    L = PS.widest(fig, lab, AXIS) / PS.mm(85) + 0.030
    NUM = PS.widest(fig, [f"{v:.3f}" for v in med.values()], AXIS) / PS.mm(85)
    GAPN = 2.2 / 85.0
    axw = 0.982 - NUM - GAPN - L
    ax = fig.add_axes([L, 0.235, axw, 0.700])
    rng = np.random.default_rng(20260928)
    for i, comp in enumerate(order):
        v = rk[rk.comp == comp].pct.to_numpy()
        ax.scatter(v, i + rng.uniform(-0.20, 0.20, len(v)), s=2.2, c=[CCOL[comp]], lw=0,
                   alpha=0.75, zorder=3, rasterized=True)
        ax.scatter([med[comp]], [i], s=14, marker="D", c=[P.INK], lw=0.5, edgecolors="white",
                   zorder=6)
        ax.text(1 + GAPN / axw, i, f"{med[comp]:.3f}", transform=ax.get_yaxis_transform(),
                fontsize=AXIS, color=CCOL[comp], ha="left", va="center")
    ax.axvline(0.5, color=P.INK, lw=0.6, ls=(0, (3, 2)), zorder=4)
    # the one key, on the line the two annotations of the panel share
    ax.scatter([0.013], [0.955], s=14, marker="D", c=[P.INK], lw=0.5, edgecolors="white",
               transform=ax.transAxes, clip_on=False, zorder=6)
    ax.text(0.013 + 2.0 / (axw * 85.0), 0.955, "median", transform=ax.transAxes, fontsize=AXIS,
            color=P.INK, ha="left", va="center")
    ax.text(0.515, 0.955, "chance", transform=ax.get_xaxis_transform(), fontsize=AXIS,
            color=P.INK, ha="left", va="center")
    ax.set_ylim(-0.50, len(order) - 0.30)
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    frame(ax, "rank of the matching motif in its antigen's column", None)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(lab, fontsize=AXIS)
    for tk, comp in zip(ax.get_yticklabels(), order):
        tk.set_color(CCOL[comp])
    ax.tick_params(axis="y", length=0, pad=1.5)
    ax.spines["left"].set_visible(False)
    PS.audit(fig, {"compartments": AXIS, "axes": AXIS, "axis labels": LAB},
             "S6e the anchor by compartment")
    PS.save(fig, f"{outdir('e')}/S6e_anchor_by_compartment")
    print(f"      {len(rk)} cell-type-by-antigen tests over {rk.cell_type.nunique()} cell types "
          f"and {rk.antigen.nunique()} antigens, overall median {rk.pct.median():.4f}")
    for comp in list(CCOL):
        v = rk[rk.comp == comp].pct
        print(f"      {comp:22s} n {len(v):3d}  median {v.median():.4f}")


if __name__ == "__main__":
    args = sys.argv[1:] or ["a", "b", "c", "d", "e"]
    for L in args:
        {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d, "e": panel_e}[L]()
