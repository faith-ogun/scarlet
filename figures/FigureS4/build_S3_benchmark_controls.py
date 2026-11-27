#!/usr/bin/env python3
"""Builds panels of Figure S4 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import printsize as PS
import scarlet_palette as P

ROOT = "/path/to/scarlet"
L1 = f"{ROOT}/analysis/layer1_accessibility/outputs"
L5 = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812"
PAN = f"{HERE}/panels"
matplotlib.rcParams.update(PS.RC)

SUBS = ["Basal", "HER2", "Luminal", "Luminal_TamR"]
# Short forms for panel a's block key: the long names ate a third of an 85 mm panel.
SHORT = {"Basal": "Basal", "HER2": "HER2", "Luminal": "Luminal", "Luminal_TamR": "TamR"}
AXIS, LAB = PS.AXIS_PT, PS.LABEL_PT


def outdir(letter):
    d = f"{PAN}/{letter}"
    os.makedirs(d, exist_ok=True)
    return d


# =================================================================================================
# a  BLOCK-DIAGONAL HEATMAP, rebuilt at print size. 85 x 92 mm.
# =================================================================================================
def panel_a():
    d = pd.read_csv(f"{L1}/blockdiag_Subtype.csv")
    # Same ordering as the July builder: by block in subtype order, then by that peak's own-block z
    # descending, which is what makes the diagonal read.
    d["_b"] = d["block"].map({s: i for i, s in enumerate(SUBS)}).fillna(9)
    d["_z"] = [r[r["block"]] for _, r in d.iterrows()]
    d = d.sort_values(["_b", "_z"], ascending=[True, False]).reset_index(drop=True)
    M = d[SUBS].to_numpy(float)

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(88)))
    # WIDER, 26 Sept. The heatmap body was 0.505 of an 85 mm canvas, so the matrix itself was
    # only 43 mm and a third of the panel went to the right-hand key. The key needs the width of
    # "Luminal" and nothing more. The colourbar also sat 14% of the height below the x labels,
    # which put a dead band across the middle of the panel.
    strip = fig.add_axes([0.100, 0.300, 0.030, 0.650])
    heat = fig.add_axes([0.134, 0.300, 0.645, 0.650])
    cbar = fig.add_axes([0.134, 0.150, 0.645, 0.022])

    for i, b in enumerate(d["block"]):
        strip.axhspan(i, i + 1, color=P.SUBTYPE[b], lw=0)
    strip.set_ylim(len(d), 0)
    strip.set_xticks([]); strip.set_yticks([])
    for s in strip.spines.values():
        s.set_visible(False)
    strip.set_ylabel(f"{len(d):,} subtype-specific peaks", fontsize=LAB, color=P.NAVY, labelpad=3)

    im = heat.imshow(M, aspect="auto", cmap=P.DIVERGING, norm=TwoSlopeNorm(0, -3, 3),
                     interpolation="nearest")
    heat.set_xticks(range(4))
    # "Luminal" and "Luminal TamR" collide at 85 mm; the right-hand key spells TamR out in full.
    heat.set_xticklabels(["Basal", "HER2", "Luminal", "TamR"], fontsize=AXIS)
    heat.set_yticks([])
    heat.tick_params(length=2, width=0.4, pad=2)
    for s in heat.spines.values():
        s.set_linewidth(0.4)

    # The key, in the graphic: each block named at its own vertical centre, in its own colour. The
    # columns are which subtype the peak is open IN; the strip is which block it was assigned to.
    n = len(d)
    for b in SUBS:
        idx = np.where(d["block"].to_numpy() == b)[0]
        if not len(idx):
            continue
        y = (idx.mean() + 0.5) / n
        fig.text(0.792, 0.300 + 0.650 * (1 - y), SHORT[b], fontsize=AXIS,
                 color=P.SUBTYPE[b], va="center", ha="left", fontweight="bold")
    fig.text(0.792, 0.300 + 0.650 + 0.012, "assigned to", fontsize=AXIS, color=P.GRAY,
             va="bottom", ha="left")

    cb = fig.colorbar(im, cax=cbar, orientation="horizontal", ticks=[-3, 0, 3])
    cb.set_label("accessibility z", fontsize=AXIS, labelpad=1)
    cb.ax.tick_params(labelsize=AXIS, length=2, width=0.4, pad=1)
    cb.outline.set_linewidth(0.4)

    PS.audit(fig, {"subtype columns": AXIS, "block key": AXIS, "colourbar": AXIS,
                   "peak count label": LAB}, "S3a blockdiag")
    PS.save(fig, f"{outdir('a')}/S3a_blockdiag_heatmap")
    print(f"      {len(d):,} peaks, {M.shape[1]} subtypes, blocks "
          f"{dict(d['block'].value_counts())}")


# =================================================================================================
# c  UpSet OF THE SUBTYPE DAR-SET OVERLAPS. 170 x 76 mm.
# =================================================================================================
SUBS4 = ["Basal", "HER2", "Luminal", "Luminal_TamR"]
FILEN = {"Basal": "Basal", "HER2": "HER2", "Luminal": "Luminal", "Luminal_TamR": "LuminalTamR"}


def _sigpeaks():
    """The RELEASED per-cell SubtypeDerived volcano family, not the older sample-level run.

    The two differ by 173 regions and it is not rounding, so the totals are asserted rather than
    trusted: 38,164 opened + 28,851 closed = 67,015. If this trips, the wrong run is being read.
    """
    out, op, cl = {}, 0, 0
    for sub in SUBS4:
        d = pd.read_csv(f"{L1}/volcano_v3_subtypederived/volcano_SubtypeDerived_{FILEN[sub]}.csv")
        lfc = pd.to_numeric(d["Log2FC"], errors="coerce")
        fdr = pd.to_numeric(d["FDR"], errors="coerce").fillna(1.0)
        sig = (fdr < 0.05) & (lfc.abs() >= 1)
        out[sub] = set(d.loc[sig, "peak"])
        op += int(((lfc >= 1) & (fdr < 0.05)).sum())
        cl += int(((lfc <= -1) & (fdr < 0.05)).sum())
    assert (op, cl) == (38164, 28851), f"expected 38,164 + 28,851; got {op:,} + {cl:,}"
    print(f"      subtype family: {op:,} opened + {cl:,} closed = {op + cl:,}")
    return out


def panel_c():
    from collections import Counter
    D = _sigpeaks()
    allp = set().union(*D.values())
    memb = Counter(tuple(s for s in SUBS4 if p in D[s]) for p in allp)
    # NOTE, corrected 3 October 2026: the `v >= 50` filter removes NOTHING here. All 15
    # non-empty intersections clear 50, the smallest being 76. The panel shows 14 because of the
    # hard [:14] cap below, which is a space decision, not a threshold. Any caption saying the
    # threshold selected 14 of 15 is wrong.
    combos = sorted([(k, v) for k, v in memb.items() if k and v >= 50], key=lambda kv: -kv[1])[:14]
    x = np.arange(len(combos))
    vals = [v for _, v in combos]

    # 61 mm, 15 shaved on 27 Sept. The bar chart keeps 30 mm and the dot matrix 22,
    # which is ample for four rows.
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(61)))
    axb = fig.add_axes([0.118, 0.475, 0.862, 0.495])
    axm = fig.add_axes([0.118, 0.085, 0.862, 0.360])

    # A private intersection is drawn in its own subtype's colour, a shared one in grey. That IS
    # the result: private sets dominate because the regions were selected for being private.
    for xi, ((k, v)) in enumerate(combos):
        col = P.SUBTYPE[k[0]] if len(k) == 1 else "#8B93A1"
        axb.bar(xi, v, width=0.70, color=col, lw=0, zorder=2)
        axb.text(xi, v + max(vals) * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=AXIS,
                 color=col, rotation=90, zorder=3)
    axb.set_ylabel("regions in intersection", fontsize=LAB, labelpad=2)
    axb.set_xticks([]); axb.set_xlim(-0.65, len(combos) - 0.35)
    axb.set_ylim(0, max(vals) * 1.32)
    axb.yaxis.set_major_formatter(
        matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
    axb.tick_params(labelsize=AXIS, length=2, width=0.4, pad=2)
    for sp in ("top", "right"):
        axb.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        axb.spines[sp].set_linewidth(0.4)

    for ri, sub in enumerate(SUBS4):
        yy = len(SUBS4) - 1 - ri
        for xi, (k, _) in enumerate(combos):
            axm.scatter(xi, yy, s=34, color=P.SUBTYPE[sub] if sub in k else "#E2E4E8",
                        zorder=3, edgecolors="none")
    for xi, (k, _) in enumerate(combos):
        ys = [len(SUBS4) - 1 - SUBS4.index(sub) for sub in k]
        if len(ys) > 1:
            axm.plot([xi, xi], [min(ys), max(ys)], color=P.NAVY, lw=1.1, zorder=2)
    axm.set_xlim(-0.65, len(combos) - 0.35); axm.set_ylim(-0.5, len(SUBS4) - 0.5)
    axm.set_yticks(range(len(SUBS4)))
    axm.set_yticklabels([s.replace("_", " ") for s in SUBS4][::-1], fontsize=AXIS)
    for t, sub in zip(axm.get_yticklabels(), SUBS4[::-1]):
        t.set_color(P.SUBTYPE[sub])
    axm.set_xticks([]); axm.tick_params(length=0, pad=2)
    for sp in axm.spines.values():
        sp.set_visible(False)

    PS.audit(fig, {"intersection counts": AXIS, "subtype names": AXIS, "y axis": AXIS,
                   "axis label": LAB}, "S3c DAR-set UpSet")
    PS.save(fig, f"{outdir('c')}/S3c_dar_overlap_upset")
    priv = sum(v for k, v in combos if len(k) == 1)
    print(f"      {len(combos)} intersections drawn of {len([1 for k, v in memb.items() if k])} "
          f"non-empty; private {priv:,} of {sum(vals):,} drawn ({priv / sum(vals):.1%})")


# =================================================================================================
# d  THE NULL'S POSITIVE AND NEGATIVE CONTROLS. 170 x 74 mm.
# =================================================================================================
ROLE = {
    "POSITIVE (luminal master TF)": ("luminal master regulator", P.RED),
    "luminal-associated":           ("luminal-associated", "#E4899A"),
    "basal-associated":             ("basal-associated", "#2C5F8A"),
    "NEGATIVE (NF-kB, immune)":     ("immune, expected absent", P.GRAY),
}
TF_ORDER = ["FOXA1", "GATA3", "TFAP2C", "SOX9", "RELA", "NFKB1"]


def panel_d():
    d = pd.read_csv(f"{L5}/l5_breadth_null_positive_control.csv")
    d["role"] = d["role"].str.replace(r"\s+", " ", regex=True).str.strip()
    missing = sorted(set(d["role"]) - set(ROLE))
    if missing:
        raise SystemExit(f"unmapped role labels in the control file: {missing}")

    # 59 mm, 15 shaved on 27 Sept.
    fig = plt.figure(figsize=(PS.mm(170), PS.mm(59)))
    L, B, H, GAP = 0.093, 0.310, 0.575, 0.016
    W = (0.985 - L - 3 * GAP) / 4

    for k, g in enumerate(SUBS):
        ax = fig.add_axes([L + k * (W + GAP), B, W, H])
        sub = d[d["group"] == g].set_index("tf")
        for i, tf in enumerate(TF_ORDER):
            r = sub.loc[tf]
            _, col = ROLE[r["role"]]
            sig = r["padj_breadth"] < 0.05
            ax.plot([r["fold_breadth"]], [i], marker="o", ms=4.2, mew=0.8,
                    mfc=col if sig else "white", mec=col, ls="none", clip_on=False, zorder=3)
        ax.axvline(1.0, color=P.GRAYLT, lw=0.5, ls=(0, (2.4, 1.8)), zorder=1)
        ax.set_xscale("log", base=2)
        ax.set_xlim(0.62, 7.2)
        ax.set_xticks([1, 2, 4])
        ax.set_xticklabels(["1", "2", "4"], fontsize=AXIS)
        ax.set_ylim(len(TF_ORDER) - 0.5, -0.5)
        ax.set_yticks(range(len(TF_ORDER)))
        ax.set_yticklabels(TF_ORDER if k == 0 else [], fontsize=AXIS)
        ax.tick_params(length=2, width=0.4, pad=2)
        ax.set_title(g.replace("_", " "), fontsize=LAB, color=P.NAVY, pad=3)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_linewidth(0.4)
        if k == 0:
            ax.set_ylabel("ChIP-seq factor", fontsize=LAB, labelpad=2)

    fig.text(0.539, 0.185, "fold enrichment of ChIP-Atlas peaks, breadth-matched null",
             fontsize=LAB, ha="center", va="bottom")
    h = [Line2D([], [], marker="o", ls="none", ms=4.2, mew=0.8, mfc=c, mec=c, label=n)
         for n, c in ROLE.values()]
    h += [Line2D([], [], marker="o", ls="none", ms=4.2, mew=0.8, mfc="white", mec=P.NAVY,
                 label="open marker, padj > 0.05")]
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.005), ncol=3,
               frameon=False, fontsize=AXIS, handletextpad=0.35, columnspacing=1.3)

    PS.audit(fig, {"motif names": AXIS, "fold axis": AXIS, "group titles": LAB,
                   "key": AXIS, "axis label": LAB}, "S3d null controls")
    PS.save(fig, f"{outdir('d')}/S3d_null_controls")
    for g in SUBS:
        s = d[d["group"] == g].set_index("tf")
        print(f"      {g:14s} FOXA1 {s.loc['FOXA1','fold_breadth']:5.2f}  "
              f"GATA3 {s.loc['GATA3','fold_breadth']:5.2f}  SOX9 {s.loc['SOX9','fold_breadth']:5.2f}  "
              f"RELA {s.loc['RELA','fold_breadth']:5.2f}  NFKB1 {s.loc['NFKB1','fold_breadth']:5.2f}")


# =================================================================================================
# b  THE FULL FUNNEL, AND WHAT SURVIVES. 85 x 88 mm, SINGLE COLUMN.
# =================================================================================================
# ONE CORRECTION RULE FOR EVERY BAR, 27 Nov 2026 (manuscript Figure S4a). The exact nulls' stored
# padj are BH within trait and the measured null's is BH across all 528, so the old bars mixed the
# two (30, 16, 14, 4, 4). Every bar now reads the across-528 values written and asserted by
# analysis/layer5_gwas/scripts/l5_padj_flat528.py: 22, 11, 14, 3, 3, as the Results quote.
NULLS = [
    ("length only",          "padj528_uniform",      "fold_uniform",          False),
    ("shuffled",             "padj528_shuffled",     "fold_shuffled",         False),
    ("measured accessibility\nbreadth", "padj528_measured", "fold_measured",  True),
    ("DAR-set membership\nbreadth", "padj528_breadth", "fold_breadth",        False),
    ("shuffled + DAR-set\nbreadth", "padj528_shuffled_breadth", "fold_shuffled_breadth", False),
]


def panel_b():
    d = pd.read_csv(f"{L5}/layer5_exact_v627812.csv")
    m = pd.read_csv(f"{L5}/l5_measured_breadth_screen.csv")
    d = d.merge(m[["set", "trait", "fold_measured", "padj_measured"]], on=["set", "trait"],
                how="left", validate="one_to_one")
    d = d.merge(pd.read_csv(f"{L5}/l5_padj_flat528.csv"), on=["set", "trait"],
                how="inner", validate="one_to_one")
    assert len(d) == 528, f"{len(d)} tests after joining the across-528 values, not 528"

    rows, surv = [], {}
    for name, pc, fc, hero in NULLS:
        k = (d[pc] < 0.05) & (d[fc] > 1)
        surv[name] = k
        rows.append((name, int(k.sum()), hero))
    top = max(r[1] for r in rows)
    assert [r[1] for r in rows] == [22, 11, 14, 3, 3], "Figure S4a counts drifted from Table SM14"

    fig = plt.figure(figsize=(PS.mm(85), PS.mm(88)))

    # ---- top, the funnel across every null
    # WIDER, 26 Sept: the label column was 0.40 of the canvas, 34 mm, for labels that
    # fit in 29. Both axes gain that back.
    ax = fig.add_axes([0.345, 0.575, 0.620, 0.345])
    for i, (name, n, hero) in enumerate(rows):
        col = P.RED if hero else "#7C8698"
        ax.barh(i, n, height=0.62, color=col, lw=0, zorder=2)
        ax.text(n + top * 0.04, i, f"{n}", fontsize=AXIS, va="center", ha="left",
                color=col, fontweight="bold" if hero else "normal", zorder=3)
    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=AXIS)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xlim(0, top * 1.24)
    xt = list(range(0, int(top * 1.24) + 1, 10))
    ax.set_xticks(xt); ax.set_xticklabels([str(v) for v in xt], fontsize=AXIS)
    ax.set_xlabel("surviving tests, of 528", fontsize=LAB, labelpad=2)
    ax.tick_params(length=2, width=0.4, pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.4)

    # ---- bottom, which variant set the survivors came from
    hero = surv["measured accessibility\nbreadth"]
    order = sorted(d["trait"].unique())
    cnt = d.loc[hero, "trait"].value_counts()
    tot = d["trait"].value_counts()
    ax2 = fig.add_axes([0.345, 0.098, 0.620, 0.355])
    for i, t in enumerate(order):
        n = int(cnt.get(t, 0))
        col = P.RED if n else "#C9CFD8"
        ax2.barh(i, n, height=0.62, color=col, lw=0, zorder=2)
        ax2.text(n + 0.26, i, f"{n} of {int(tot[t])}", fontsize=AXIS, va="center", ha="left",
                 color=col if n else P.GRAY, zorder=3)
    ax2.set_yticks(range(len(order)))
    VSET = {"fachal_overall": "Fachal, all", "fachal_strong": "Fachal, strong", "fachal_ERpos": "Fachal, ER-positive",
            "fachal_ERneg": "Fachal, ER-negative", "fachal_ERneutral": "Fachal, ER-neutral",
            "gwascat_overall": "Catalog, all", "gwascat_ERpos": "Catalog, ER-positive",
            "gwascat_ERneg": "Catalog, ER-negative"}
    ax2.set_yticklabels([VSET.get(t, t.replace("_", " ")) for t in order], fontsize=AXIS)
    ax2.set_ylim(len(order) - 0.5, -0.5)
    ax2.set_xlim(0, max(4, int(cnt.max()) if len(cnt) else 4) * 2.15)
    ax2.set_xticks([0, 2, 4, 6]); ax2.set_xticklabels(["0", "2", "4", "6"], fontsize=AXIS)
    ax2.set_xlabel("surviving region sets", fontsize=LAB, labelpad=2)
    ax2.tick_params(length=2, width=0.4, pad=2)
    for sp in ("top", "right"):
        ax2.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax2.spines[sp].set_linewidth(0.4)

    PS.audit(fig, {"null names": AXIS, "counts": AXIS, "variant sets": AXIS,
                   "axis labels": LAB}, "S3b null funnel")
    PS.save(fig, f"{outdir('b')}/S3b_null_funnel")

    # The nesting claim in the docstring is checked here rather than asserted.
    u = surv["length only"]
    print(f"      nesting: of the {int(hero.sum())} measured survivors, "
          f"{int((hero & u).sum())} also clear length-only, {int((hero & ~u).sum())} do not")
    dar = surv["DAR-set membership\nbreadth"]
    print(f"      the {int(dar.sum())} DAR-set survivors are "
          f"{'a strict subset of' if (dar & ~hero).sum() == 0 else 'NOT inside'} the measured 14")
    odd = d.loc[hero & ~u, ["set", "trait", "fold_measured", "fold_uniform", "padj528_uniform"]]
    for _, r in odd.iterrows():
        print(f"      clears measured but NOT length-only: {r['set']} | {r['trait']}  "
              f"measured {r['fold_measured']:.2f}, length-only {r['fold_uniform']:.2f} "
              f"at padj {r['padj528_uniform']:.3f}")


if __name__ == "__main__":
    want = [a for a in sys.argv[1:]] or ["a", "b", "c", "d"]
    for letter in want:
        {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d}[letter]()
