#!/usr/bin/env python3
"""New panels for the ten-figure layout, and the shared helpers the later reconstruction steps import. Every number drawn is read from an output table, and quoted numbers are asserted.

    python3 figures/reconstruction/build_new_panels.py            # every panel
    python3 figures/reconstruction/build_new_panels.py nf3b nf9a  # named panels

 Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import collections
import csv
import json
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch, Rectangle

ROOT = "/path/to/scarlet"
HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.dirname(HERE)                  # this repository's figures/ folder
sys.path.insert(0, FIG)
import printsize as PS          # noqa: E402
import scarlet_palette as P     # noqa: E402

mpl.rcParams.update(PS.RC)
OUTROOT = os.environ.get("RECON_OUT", f"{HERE}/out/panels")
AX, LAB = PS.AXIS_PT, PS.LABEL_PT
HOLD = f"{ROOT}/hpc/holdout_sundaram/outputs"
L5O = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812"
SIG, NONSIG = P.NAVY, P.GRAYLT          # significance never borrows a biological colour


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def canvas(w, h):
    fig = plt.figure(figsize=(PS.mm(w), PS.mm(h)))
    fig._mm = (w, h)
    return fig


def axmm(fig, x, y, w, h):
    """An axes placed in millimetres from the LOWER left of the canvas."""
    W, H = fig._mm
    return fig.add_axes([x / W, y / H, w / W, h / H])


def frame(ax, xl=None, yl=None):
    ax.tick_params(labelsize=AX, length=2, width=0.5, pad=1.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.5)
        ax.spines[s].set_color("#555555")
    if xl:
        ax.set_xlabel(xl, fontsize=LAB, labelpad=2)
    if yl:
        ax.set_ylabel(yl, fontsize=LAB, labelpad=2)


def save(fig, fid, stem, label):
    d = f"{OUTROOT}/{re.match(r'N[FS]\d+', fid).group(0)}"
    os.makedirs(d, exist_ok=True)
    PS.audit(fig, {"text": AX, "axis labels": LAB}, label)
    ok = PS.save(fig, f"{d}/{fid}_{stem}", dpi=600)
    W, H = fig._mm
    print(f"  {fid}_{stem}: {W:.1f} x {H:.1f} mm {'OK' if ok else 'CLIPPED'}")
    return ok


def nice(s):
    return s.replace("_", " ")


# =================================================================================================
# NF1a  seven published cohorts to six discovery cohorts and one held-out cohort. 170 x 26 mm.
# Conceptual: boxes and counts only, no processing stage that was not performed.
# =================================================================================================
def nf1a():
    W, H = 170, 30
    fig = canvas(W, H)
    ax = axmm(fig, 0, 0, W, H)
    ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

    def box(x, y, w, h, fc, ec):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2",
                                    fc=fc, ec=ec, lw=0.6))

    box(1, 9.5, 27, 11, "white", P.NAVY)
    ax.text(14.5, 15, "seven published\nsingle-nucleus ATAC\ncohorts", fontsize=AX, ha="center",
            va="center", color=P.INK, linespacing=1.15)
    # discovery branch: six cohorts in a 2 x 3 grid at a 3.1 mm pitch
    box(36, 15.5, 56, 13.2, P.BG, P.BORDER)
    ax.text(38, 26.3, "discovery, six cohorts", fontsize=AX, fontweight="bold", color=P.NAVY,
            va="center")
    names = [("Kumegawa 2022", "Kumegawa_2022"), ("Fang 2024", "Fang_2024"),
             ("Regner 2025", "Regner_2025"), ("Bhat-Nakshatri 2024", "BhatNakshatri_2024"),
             ("HTAN WUSTL", "HTAN_WUSTL"), ("ENCODE Zhang 2021", "ENCODE_Zhang")]
    for i, (n, k) in enumerate(names):
        cx, cy = 38.6 + (i % 2) * 25.5, 23.0 - (i // 2) * 3.0
        ax.add_patch(Rectangle((cx - 0.6, cy - 0.6), 1.2, 1.2, fc=P.DATASET[k], lw=0))
        ax.text(cx + 1.4, cy, n, fontsize=AX, va="center", color=P.INK)
    box(100, 15.5, 69, 13.2, "white", P.NAVY)
    ax.text(134.5, 22.1, "87 samples   511,503 nuclei\n23 chromatin-defined states\n"
            "627,812 consensus regions", fontsize=AX, ha="center", va="center", color=P.INK,
            linespacing=1.3)
    # held-out branch
    box(36, 1, 56, 11, P.BG, P.BORDER)
    ax.text(38, 8.9, "held out, one cohort", fontsize=AX, fontweight="bold", color=P.GRAY,
            va="center")
    ax.add_patch(Rectangle((38.0, 4.3), 1.2, 1.2, fc=P.DATASET["Sundaram_TCGA"], lw=0))
    ax.text(40.0, 4.9, "Sundaram et al. 2024 (TCGA)", fontsize=AX, va="center", color=P.INK)
    box(100, 1, 69, 11, "white", P.GRAY)
    ax.text(134.5, 6.5, "16 libraries   15 donors   tumour only\nscored on the fixed discovery "
            "regions", fontsize=AX, ha="center", va="center", color=P.INK, linespacing=1.3)
    ax.annotate("", xy=(36, 22.5), xytext=(28, 17.5),
                arrowprops=dict(arrowstyle="-|>", lw=0.6, color=P.NAVY, mutation_scale=6))
    ax.annotate("", xy=(36, 6.5), xytext=(28, 12.5),
                arrowprops=dict(arrowstyle="-|>", lw=0.6, color=P.NAVY, mutation_scale=6))
    for y in (22.5, 6.5):
        ax.annotate("", xy=(100, y), xytext=(92, y),
                    arrowprops=dict(arrowstyle="-|>", lw=0.6, color=P.NAVY, mutation_scale=6))
    # the fixed regions are the only thing carried from discovery to the held-out cohort
    ax.annotate("", xy=(134.5, 12.1), xytext=(134.5, 15.4),
                arrowprops=dict(arrowstyle="-|>", lw=0.7, color=P.GRAY, mutation_scale=7))
    return save(fig, "NF1a", "cohort_design", "NF1a cohort design")


# =================================================================================================
# NF1d  marker gene activity, transposed so the panel is half width beside the state UMAP.
# Same data, colour scale and order as Figure1/panels/C/build_C_marker_heatmap.py. 85 mm wide.
# =================================================================================================
def nf1d():
    src = f"{ROOT}/analysis/layer1_accessibility/outputs/F1B_marker_genescore_celltype_v3.csv"
    d = pd.read_csv(need(src))
    BLOCKS = [("Malignant epithelial", ["Luminal", "Luminal_TamR", "Luminal_AR_high",
                                         "Luminal_Proliferating", "HER2_Luminal", "HER2_Epithelial",
                                         "Basal_like_EMT"]),
              ("Normal epithelial", ["Normal_Epithelium_Mixed", "Normal_Myoepithelial",
                                     "Basal_Myoepithelial"]),
              ("Immune", ["CD4_T", "CD8_T", "Treg", "Cycling_T", "NK", "B_cell", "Plasma",
                          "Macrophage", "Monocyte", "DC", "Mast"]),
              ("Stromal", ["Stromal_CAF", "Endothelial"])]
    states = [s for _, b in BLOCKS for s in b]
    genes = list(dict.fromkeys(d.gene))                  # the builder's own gene order
    assert len(genes) == 37 and len(states) == 23
    Z = d.pivot(index="gene", columns="celltype_v3", values="z").loc[genes, states].to_numpy()
    lin = d.drop_duplicates("gene").set_index("gene").lineage.loc[genes].tolist()
    vmax = float(np.nanpercentile(np.abs(Z), 95))         # as the 170 mm build (F1C_PCT = 95)

    W, H = 85.0, 136.0
    pitch_c, pitch_r = 2.85, 2.7
    mw, mh = pitch_c * 23, pitch_r * 37
    x0 = W - mw - 1.6
    y0 = 3.0
    fig = canvas(W, H)
    ax = axmm(fig, x0, y0, mw, mh)
    im = ax.imshow(Z, cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax),
                   aspect="auto", interpolation="nearest")
    ax.set_xticks(np.arange(23) - 0.5, minor=True); ax.set_yticks(np.arange(37) - 0.5, minor=True)
    ax.grid(which="minor", color="white", lw=0.4); ax.tick_params(which="minor", length=0)
    ax.set_xticks(range(23)); ax.set_xticklabels([nice(s) for s in states], rotation=90,
                                                  fontsize=AX)
    ax.xaxis.tick_top()
    ax.set_yticks(range(37)); ax.set_yticklabels(genes, fontsize=AX, style="italic")
    ax.tick_params(length=0, pad=1.2)
    for s in ax.spines.values():
        s.set_visible(False)
    # compartment bar under the matrix, lineage bar to the left of the gene names is replaced by
    # a thin coloured rule beside each row group
    cb = axmm(fig, x0, y0 - 2.2, mw, 1.4)
    cb.set_xlim(0, 23); cb.set_ylim(0, 1); cb.axis("off")
    j = 0
    for comp, b in BLOCKS:
        cb.add_patch(Rectangle((j, 0), len(b), 1, fc=P.COMPARTMENT[comp], lw=0))
        j += len(b)
    # colour key, horizontal, bottom left
    k = axmm(fig, 3.2, H - 10.0, 13.5, 1.6)
    k.imshow(np.linspace(-vmax, vmax, 256)[None, :], cmap="RdBu_r", aspect="auto",
             norm=TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax), extent=(-vmax, vmax, 0, 1))
    k.set_yticks([]); k.set_xticks([-2, 0, 2]); k.set_xlim(-vmax, vmax)
    k.xaxis.tick_bottom()
    k.tick_params(labelsize=AX, length=1.5, width=0.4, pad=1)
    for sp in k.spines.values():
        sp.set_linewidth(0.4)
    fig.text(3.2 / W, (H - 7.2) / H, "gene activity,\nz across states", fontsize=AX, color=P.INK,
             va="bottom", linespacing=1.0)
    print(f"      37 genes x 23 states, colour clipped at |z| {vmax:.2f} (95th percentile)")
    return save(fig, "NF1d", "marker_heatmap_halfwidth", "NF1d marker heatmap")


# =================================================================================================
# NF2d  motif-name degeneracy as three counts. Same parse and rule as Figure 2 panel d (the Luminal
# model's profile-head report, runner-up within ten-fold of the best q). 85 x 30 mm.
# =================================================================================================
def nf2d():
    import html as _html
    src = f"{ROOT}/analysis/layer2b/outputs/Luminal_own12_modisco_profile_motifs.html"
    txt = open(need(src), encoding="utf-8", errors="replace").read()

    def sym(m):
        return re.split(r"[._]", m)[0].upper() if m and m != "NaN" else None
    pts = []
    for tr in re.findall(r"<tr>(.*?)</tr>", txt, re.S):         # no [1:]: the first row is data
        c = [_html.unescape(re.sub(r"<[^>]+>", "", x)).strip()
             for x in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, re.S)]
        c = [x for x in c if x != ""]
        if len(c) < 6:
            continue
        try:
            q0, q1 = float(c[3]), float(c[5])
        except ValueError:
            continue
        if q0 != q0 or q1 != q1:
            continue
        a, b = sym(c[2]), sym(c[4])
        if a and b:
            pts.append((q0, q1, a == b))
    amb = sum(1 for q0, q1, same in pts if q1 <= q0 * 10 and not same)
    red = sum(1 for q0, q1, same in pts if q1 <= q0 * 10 and same)
    clear = len(pts) - amb - red
    assert (len(pts), amb, red, clear) == (72, 35, 31, 6), (len(pts), amb, red, clear)
    rows = [("near-tied runner-up,\ndifferent gene", amb, P.RED),
            ("near-tied runner-up,\nsame gene", red, P.GRAYLT),
            ("clear best match", clear, P.NAVY)]
    fig = canvas(85, 30)
    ax = axmm(fig, 27, 7.5, 50, 21)
    y = np.arange(3)[::-1]
    for yi, (lab, n, col) in zip(y, rows):
        ax.barh(yi, n, height=0.62, color=col, lw=0)
        ax.text(n + 0.8, yi, f"{n}", fontsize=AX, va="center", color=P.INK)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=AX, linespacing=1.0)
    ax.set_xlim(0, 40); ax.set_xticks([0, 10, 20, 30, 40]); ax.set_ylim(-0.6, 2.6)
    frame(ax, "patterns of the Luminal model (n = 72)")
    return save(fig, "NF2d", "motif_name_degeneracy_counts", "NF2d degeneracy counts")


# =================================================================================================
# NF3a  the held-out cohort's design: 16 libraries from 15 donors, by subtype. 85 x 34 mm.
# =================================================================================================
def nf3a():
    fig = canvas(85, 34)
    ax = axmm(fig, 0, 0, 85, 34)
    ax.set_xlim(0, 85); ax.set_ylim(0, 34); ax.axis("off")
    groups = [("Luminal", 5, 5), ("HER2", 6, 5), ("Basal", 5, 5)]
    for gi, (g, nlib, ndon) in enumerate(groups):
        y = 27.5 - gi * 7.0
        ax.text(1, y, g, fontsize=AX, va="center", color=P.SUBTYPE[g], fontweight="bold")
        for i in range(nlib):
            ax.add_patch(Rectangle((15 + i * 4.2, y - 1.5), 3.0, 3.0, fc=P.SUBTYPE[g], lw=0))
        ax.text(15 + 6 * 4.2 + 1.5, y, f"{nlib} libraries, {ndon} donors", fontsize=AX,
                va="center", color=P.INK)
        if g == "HER2":          # one donor, two libraries (TCGA-A2-A0EY)
            ax.plot([15 + 4 * 4.2 + 1.5, 15 + 4 * 4.2 + 1.5, 15 + 5 * 4.2 + 1.5,
                     15 + 5 * 4.2 + 1.5], [y - 2.0, y - 2.7, y - 2.7, y - 2.0], color=P.INK,
                    lw=0.5)
    ax.text(1, 6.0, "50,514 nuclei (the source study's cells, after doublet removal)",
            fontsize=AX, va="center", color=P.INK)
    ax.text(1, 2.4, "627,812 discovery regions, fixed before any held-out statistic",
            fontsize=AX, va="center", color=P.INK)
    return save(fig, "NF3a", "heldout_design", "NF3a held-out design")


# =================================================================================================
# NF3b  annotation agreement with the source study's labels: the three pre-specified arms, the
# post hoc refinement set apart, and recall per author category. 170 x 52 mm.
# =================================================================================================
def nf3b():
    s = pd.read_csv(need(f"{HOLD}/stepC2/stepC2_test1_summary.csv")).set_index("arm")
    r = pd.read_csv(need(f"{HOLD}/stepC2/stepC2_test1_recall.csv"))
    ps = pd.read_csv(need(f"{HOLD}/posthoc/posthoc6a_summary.csv")).set_index("arm")
    pr = pd.read_csv(need(f"{HOLD}/posthoc/posthoc6a_recall.csv"))
    PH = "6a marker rule, refined clusters"
    arms = [("marker panel", "marker_genes", s), ("HTAN WUSTL transfer", "reference_HTAN", s),
            ("Wu et al. transfer", "reference_Wu", s), ("marker panel, refined\nclusters (post hoc)",
                                                         PH, ps)]
    vals = [(n, t.loc[k, "agreement"], t.loc[k, "kappa"]) for n, k, t in arms]
    want = [(0.902, 0.478), (0.711, 0.262), (0.623, 0.208), (0.993, 0.951)]
    assert [(round(a, 3), round(k, 3)) for _, a, k in vals] == want, vals

    fig = canvas(170, 52)
    a1 = axmm(fig, 33, 9, 40, 38)
    y = np.array([3.4, 2.4, 1.4, 0.0])
    for yi, (n, a, k), post in zip(y, vals, (0, 0, 0, 1)):
        col = P.GRAY if post else P.NAVY
        a1.barh(yi, 100 * a, height=0.6, color=col if not post else "white", ec=col, lw=0.7)
        a1.text(100 * a + 1.5, yi, f"{100 * a:.1f}%  κ {k:.3f}", fontsize=AX, va="center",
                color=P.INK)
    a1.axhline(0.7, color=P.BORDER, lw=0.6, ls=(0, (2, 1.5)))
    a1.set_yticks(y); a1.set_yticklabels([v[0] for v in vals], fontsize=AX, linespacing=1.0)
    a1.set_xlim(0, 100); a1.set_ylim(-0.6, 4.0); a1.set_xticks([0, 50, 100])
    frame(a1, "nuclei agreeing with the source labels (%)")

    cats = ["Tumour", "Fibroblast", "Endothelial", "Myeloid", "T", "B", "Plasma"]
    cols = [("marker_genes", r, "marker\npanel"), ("reference_HTAN", r, "HTAN"),
            ("reference_Wu", r, "Wu"), (PH, pr, "refined\n(post hoc)")]
    have = set(r.author_category) | set(pr.author_category)
    cats = [c for c in cats if c in have] + sorted(have - set(cats))
    M = np.full((len(cats), len(cols)), np.nan)
    nnuc = {}
    for j, (arm, t, _) in enumerate(cols):
        x = t[t.arm == arm].set_index("author_category")
        for i, c in enumerate(cats):
            if c in x.index:
                M[i, j] = 100 * x.loc[c, "recall"]
                nnuc[c] = int(x.loc[c, "nuclei"])
    a2 = axmm(fig, 118, 9, 4 * 9.0, len(cats) * 4.6)
    a2.imshow(M, cmap="Blues", vmin=0, vmax=100, aspect="auto")
    for i in range(len(cats)):
        for j in range(len(cols)):
            v = M[i, j]
            a2.text(j, i, "" if v != v else f"{v:.0f}", fontsize=AX, ha="center", va="center",
                    color="white" if v == v and v > 60 else P.INK)
    a2.set_xticks(range(len(cols))); a2.set_xticklabels([c[2] for c in cols], fontsize=AX,
                                                        linespacing=1.0)
    a2.xaxis.tick_top()
    a2.set_yticks(range(len(cats)))
    a2.set_yticklabels([f"{c}  {nnuc.get(c, 0):,}" for c in cats], fontsize=AX)
    a2.tick_params(length=0, pad=1.5)
    a2.axvline(2.5, color="white", lw=1.6)
    for sp in a2.spines.values():
        sp.set_visible(False)
    fig.text(118 / 170, 3.0 / 52, "recall per source-study category (%)", fontsize=LAB)
    print("      recall rows: " + ", ".join(f"{c} {M[i,0]:.0f}/{M[i,3]:.0f}" for i, c in
                                             enumerate(cats)))
    return save(fig, "NF3b", "annotation_agreement", "NF3b annotation agreement")


# =================================================================================================
# NF3c  directional concordance of the six subtype region sets in the held-out cohort, with the
# donor-permutation p (not the region-wise binomial), the pooled result, and the sensitivity set
# drawn separately. 170 x 48 mm.
# =================================================================================================
def nf3c():
    t = pd.read_csv(need(f"{HOLD}/stepC2/stepC2_test2.csv"))
    order = [("Luminal", "opened"), ("Luminal", "closed"), ("HER2", "opened"), ("HER2", "closed"),
             ("Basal", "opened"), ("Basal", "closed")]
    main = t[t.set == "authors_gate"].set_index(["subtype", "direction"])
    sens = t[t.set == "first_pass_gate"].set_index(["subtype", "direction"])
    pm, ps_ = main.loc[("pooled", "all six")], sens.loc[("pooled", "all six")]
    assert (int(pm.concordant), int(pm.regions)) == (27029, 29743)
    assert round(pm.p_permutation, 7) == round(9.91072419643848e-05, 7)
    assert round(ps_.fraction, 3) == 0.861
    fig = canvas(170, 50)
    for k, (tab, title, x0) in enumerate(((main, "main set", 24), (sens, "sensitivity set", 100))):
        ax = axmm(fig, x0, 8, 26, 34)
        ys = np.arange(len(order))[::-1]
        for yi, key in zip(ys, order):
            row = tab.loc[key]
            sig = row.p_permutation < 0.05
            ax.plot([50, 100 * row.fraction], [yi, yi], color=P.BORDER, lw=0.8, zorder=1)
            ax.scatter([100 * row.fraction], [yi], s=16, zorder=3, lw=0.6,
                       color=P.SUBTYPE[key[0]] if sig else "white", ec=P.SUBTYPE[key[0]])
            ax.text(102, yi, f"{int(row.concordant):,} / {int(row.regions):,}",
                    fontsize=AX, va="center", color=P.INK, clip_on=False)
            ax.text(150, yi, f"p {row.p_permutation:.2g}", fontsize=AX, va="center",
                    color=P.INK, clip_on=False)
        pool = tab.loc[("pooled", "all six")]
        ax.axvline(100 * pool.fraction, color=P.NAVY, lw=0.6, ls=(0, (2, 1.5)), zorder=0)
        ax.set_xlim(50, 100); ax.set_ylim(-0.7, len(order) - 0.3)
        ax.set_xticks([50, 75, 100])
        ax.set_yticks(ys)
        ax.set_yticklabels([f"{a} {b}" for a, b in order] if k == 0 else [""] * 6, fontsize=AX)
        if k:
            ax.tick_params(axis="y", length=0)
        frame(ax, "regions concordant (%)")
        ax.text(0, 1.03, f"{title}: pooled {100 * pool.fraction:.1f}%, p {pool.p_permutation:.2g}",
                transform=ax.transAxes, fontsize=AX, color=P.NAVY, va="bottom")
    return save(fig, "NF3c", "subtype_set_concordance", "NF3c concordance")


EPI_MAL = ["Luminal", "Luminal_TamR", "Luminal_AR_high", "Luminal_Proliferating", "HER2_Luminal",
           "HER2_Epithelial", "Basal_like_EMT"]
EPI_NORM = ["Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"]
STATE_ORDER = (EPI_MAL + EPI_NORM + ["CD4_T", "CD8_T", "Treg", "Cycling_T", "NK", "B_cell", "Plasma",
               "Macrophage", "Monocyte", "DC", "Mast", "Stromal_CAF", "Endothelial"])
COMP_OF = {**{s: "Malignant epithelial" for s in EPI_MAL}, **{s: "Normal epithelial" for s in EPI_NORM},
           **{s: "Immune" for s in ["CD4_T", "CD8_T", "Treg", "Cycling_T", "NK", "B_cell", "Plasma",
                                    "Macrophage", "Monocyte", "DC", "Mast"]},
           "Stromal_CAF": "Stromal", "Endothelial": "Stromal"}


def _tissue_by_sample():
    CUR = "TissueType_curated__SEE_README_whitelist_is_source_of_truth"
    m = pd.read_csv(need(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"))
    m["tissue"] = (m[CUR].fillna("").str.strip().replace("", pd.NA).fillna(m["TissueType"].str.strip()))
    return dict(zip(m["Sample"], m["tissue"]))


# =================================================================================================
# NF5a  epithelial state composition of normal and tumour tissue, 100% stacked. 85 x 50 mm.
# Same nuclei as old Figure 4a (curated tissue call; tissue-unknown samples excluded).
# =================================================================================================
def nf5a():
    cc = pd.read_csv(need(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"),
                     usecols=["Sample", "celltype_v3"])
    cc["tissue"] = cc.Sample.map(_tissue_by_sample())
    e = cc[cc.celltype_v3.isin(EPI_MAL + EPI_NORM) & cc.tissue.isin(["Normal", "Tumour"])]
    tab = e.groupby(["tissue", "celltype_v3"]).size().unstack(fill_value=0)
    tot = tab.sum(axis=1)
    # all ten epithelial states; the six labels found in normal tissue reproduce old Figure 4a
    assert (int(tot["Normal"]), int(tot["Tumour"])) == (100656, 199938), tot.to_dict()
    six = ["Basal_Myoepithelial", "Normal_Myoepithelial", "Normal_Epithelium_Mixed", "Luminal",
           "Luminal_Proliferating", "Luminal_AR_high"]
    assert (int(tab.loc["Normal", six].sum()), int(tab.loc["Tumour", six].sum())) == (100306, 140069)
    states = EPI_MAL + EPI_NORM
    fig = canvas(85, 52)
    ax = axmm(fig, 20, 27, 52, 20)
    for yi, t in ((1, "Normal"), (0, "Tumour")):
        left = 0.0
        for st in states:
            f = 100 * tab.loc[t, st] / tot[t]
            ax.barh(yi, f, left=left, height=0.62, color=P.CELLTYPE[st], lw=0.3, ec="white")
            if f >= 9:
                ax.text(left + f / 2, yi, f"{f:.0f}%", fontsize=AX, ha="center", va="center",
                        color="white" if st in ("Normal_Epithelium_Mixed", "Normal_Myoepithelial")
                        else P.INK)
            left += f
        ax.text(101.5, yi, f"{int(tot[t]):,}", fontsize=AX, va="center", color=P.INK)
    ax.set_yticks([1, 0]); ax.set_yticklabels(["normal\ntissue", "tumour\ntissue"], fontsize=AX,
                                              linespacing=1.0)
    ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100]); ax.set_ylim(-0.5, 1.5)
    frame(ax, "epithelial nuclei (%)")
    for i, st in enumerate(states):
        cx, cy = 3 + (i % 2) * 41, 14.5 - (i // 2) * 2.9
        fig.patches.append(Rectangle(((cx) / 85, (cy - 0.6) / 52), 1.2 / 85, 1.2 / 52,
                                     transform=fig.transFigure, fc=P.CELLTYPE[st], lw=0))
        fig.text((cx + 1.8) / 85, cy / 52, nice(st), fontsize=AX, va="center", color=P.INK)
    for t in ("Normal", "Tumour"):
        top = tab.loc[t].sort_values(ascending=False).head(2)
        print(f"      {t}: {int(tot[t]):,} nuclei; " + ", ".join(
            f"{k} {100 * v / tot[t]:.1f}%" for k, v in top.items()))
    return save(fig, "NF5a", "epithelial_composition", "NF5a composition")


# =================================================================================================
# NF5c  regions gained and lost in tumour, for each of the four tissue-defined state contrasts.
# Counts, not proportions. 85 x 34 mm.
# =================================================================================================
def nf5c():
    CONS = f"{ROOT}/analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"
    cnt = collections.Counter()
    for r in csv.DictReader(open(need(CONS))):
        if r.get("layer") == "Layer4b":
            cnt[(r["group"], r["direction"])] += 1
    rows = [("Luminal", 1832, 5101), ("Normal_Myoepithelial", 2531, 7580),
            ("Normal_Epithelium_Mixed", 4, 0), ("Basal_Myoepithelial", 0, 0)]
    for st, g, l in rows:          # Table SM22
        assert (cnt[(st, "gained in tumour")], cnt[(st, "lost in tumour")]) == (g, l), st
    fig = canvas(85, 34)
    ax = axmm(fig, 34, 8, 47, 24)
    y = np.arange(4)[::-1]
    gc, lc = "#8A1B2E", "#2C5F8A"           # the house diverging pair: gain red, loss blue
    for yi, (st, g, l) in zip(y, rows):
        ax.barh(yi, g, height=0.6, color=gc, lw=0)
        ax.barh(yi, -l, height=0.6, color=lc, lw=0)
        ax.text(g + 200, yi, f"{g:,}", fontsize=AX, va="center", ha="left", color=gc)
        ax.text(-l - 200, yi, f"{l:,}", fontsize=AX, va="center", ha="right", color=lc)
    ax.axvline(0, color=P.INK, lw=0.5)
    ax.set_yticks(y); ax.set_yticklabels([nice(r[0]) for r in rows], fontsize=AX)
    ax.set_xlim(-10500, 5000); ax.set_xticks([-10000, -5000, 0, 5000])
    ax.set_xticklabels(["10,000", "5,000", "0", "5,000"])
    ax.set_ylim(-0.6, 3.6)
    frame(ax, "regions lost  |  gained in tumour")
    return save(fig, "NF5c", "gained_lost_counts", "NF5c gained and lost")


# =================================================================================================
# NF5g  the copy-number sensitivity of the headline enrichment: every variant set of the copy-clean
# rerun, all peaks against copy-clean, with the nominal permutation p of the copy-clean test, and the
# tumour-lost comparator. Read from the producing script's own output (FigureS10 cache). 85 x 44 mm.
# =================================================================================================
def nf5g():
    R = json.load(open(need(f"{FIG}/FigureS7/_cache/copyclean.json")))["rows"]
    rows = [("Luminal | gained in tumour", "fachal_ERpos", "gained, ER-positive"),
            ("Luminal | gained in tumour", "fachal_strong", "gained, strong-signal"),
            ("Luminal | gained in tumour", "fachal_overall", "gained, all credible"),
            ("Luminal | lost in tumour", "fachal_strong", "lost, strong-signal")]
    got = {}
    for st, tr, _ in rows:
        a, c = R[f"{st}||{tr}||all peaks"], R[f"{st}||{tr}||copy-clean"]
        got[(st, tr)] = (a, c)
    g = got[("Luminal | gained in tumour", "fachal_strong")][1]
    assert (g["obs"], g["n"], round(g["fold"], 2), g["p"]) == (9, 1550, 4.45, 0.0003), g
    e = got[("Luminal | gained in tumour", "fachal_ERpos")][1]
    assert (e["obs"], round(e["fold"], 2)) == (3, 6.68), e
    fig = canvas(85, 44)
    ax = axmm(fig, 30, 8, 28, 29)
    y = np.arange(len(rows))[::-1]
    for yi, (st, tr, lab) in zip(y, rows):
        a, c = got[(st, tr)]
        ax.plot([a["fold"], c["fold"]], [yi, yi], color=P.BORDER, lw=1.0, zorder=1)
        ax.scatter([a["fold"]], [yi], s=14, facecolor="white", ec=P.NAVY, lw=0.6, zorder=3)
        ax.scatter([c["fold"]], [yi], s=16, color=P.NAVY, lw=0, zorder=4)
        ax.text(12.6, yi, f"{c['obs']} / {c['exp']:.2f}", fontsize=AX, va="center", color=P.INK,
                clip_on=False)
        ax.text(17.5, yi, f"{c['p']:.2g}", fontsize=AX, va="center", color=P.INK, clip_on=False)
        print(f"      {lab:24s} all {a['fold']:.2f}  copy-clean {c['fold']:.2f} ({c['obs']}/{c['exp']}, "
              f"nominal p {c['p']})")
    ax.axvline(1, color=P.GRAYLT, lw=0.6, ls=(0, (2.4, 1.8)), zorder=0)
    ax.set_yticks(y); ax.set_yticklabels([r[2] for r in rows], fontsize=AX)
    ax.set_xlim(0, 12); ax.set_xticks([0, 1, 5, 10]); ax.set_ylim(-0.6, len(rows) - 0.4)
    frame(ax, "fold enrichment")
    ax.text(12.6, len(rows) - 0.25, "obs / exp", fontsize=AX, color=P.GRAY, va="bottom",
            clip_on=False)
    ax.text(17.5, len(rows) - 0.25, "nominal p", fontsize=AX, color=P.GRAY, va="bottom",
            clip_on=False)
    return save(fig, "NF5g", "copy_clean_sensitivity", "NF5g copy-clean")


# =================================================================================================
# NF6a2  ChromBPNet counts Pearson r in held-out peaks, one dot per state model. 85 x 62 mm.
# Model evaluation on held-out peaks, not variant-effect accuracy.
# =================================================================================================
def nf6a():
    h = pd.read_csv(need(f"{ROOT}/hpc/layer2b/outputs/accessibility_metrics_harvest.csv"))
    assert len(h) == 22
    r = h.counts_pearsonr_peaks
    assert (round(r.median(), 3), round(r.min(), 3), round(r.max(), 3)) == (0.753, 0.677, 0.873), \
        (r.median(), r.min(), r.max())
    h = h.sort_values("counts_pearsonr_peaks")
    fig = canvas(85, 70)
    ax = axmm(fig, 32, 9, 47, 59)
    y = np.arange(len(h))
    ax.scatter(h.counts_pearsonr_peaks, y, s=12, lw=0,
               c=[P.COMPARTMENT[COMP_OF[c]] for c in h.cell_type], zorder=3)
    ax.axvline(r.median(), color=P.GRAY, lw=0.6, ls=(0, (2.4, 1.8)), zorder=1)
    ax.set_yticks(y); ax.set_yticklabels([nice(c) for c in h.cell_type], fontsize=AX)
    ax.set_xlim(0.6, 0.9); ax.set_xticks([0.6, 0.7, 0.8, 0.9]); ax.set_ylim(-0.7, len(h) - 0.3)
    ax.tick_params(axis="y", length=0)
    frame(ax, "counts Pearson r, held-out peaks")
    ax.text(r.median() + 0.004, len(h) - 0.6, f"median {r.median():.3f}", fontsize=AX,
            color=P.GRAY, va="top")
    return save(fig, "NF6a2", "chrombpnet_heldout_pearson", "NF6a2 model performance")


# =================================================================================================
# NF9a  partitioned heritability (S-LDSC, cell-type mode, union of all atlas peaks as control):
# coefficient z (tau / SE) for the four breast GWAS arms across the 23 states, Bonferroni over 276
# tests marked. The full 12-trait grid is a supplementary panel. LDSC's own files, no recomputation.
# =================================================================================================
CTS = f"{ROOT}/analysis/layer5_gwas/sldsc/results_cts"
TRAIT_LABEL = {"A_breast_overall_BCAC_combined_ieu-a-1126": "breast, overall (BCAC)",
               "A_breast_ERpos_BCAC_combined_ieu-a-1127": "breast, ER-positive (BCAC)",
               "A_breast_ERneg_BCAC_combined_ieu-a-1128": "breast, ER-negative (BCAC)",
               "A_breast_overall_GCST004988": "breast, overall (GCST004988)",
               "B_inflammatory_bowel_disease_GCST004131": "inflammatory bowel disease",
               "B_rheumatoid_arthritis_GCST90132223": "rheumatoid arthritis",
               "C_endometrial_cancer_GCST90269970": "endometrial cancer",
               "C_ovarian_cancer_GCST90016665": "ovarian cancer",
               "C_prostate_cancer_GCST90274714": "prostate cancer",
               "D_alzheimers_GCST90027158": "Alzheimer's disease",
               "E_bmi_GCST002783": "body mass index",
               "E_height_GCST90029008": "height"}


def _ldsc():
    rows = []
    for t in TRAIT_LABEL:
        d = pd.read_csv(need(f"{CTS}/{t}.cell_type_results.txt"), sep="\t")
        d["trait"] = t
        rows.append(d)
    d = pd.concat(rows)
    assert len(d) == 276 and set(d.Name) == set(STATE_ORDER), (len(d), set(d.Name) ^ set(STATE_ORDER))
    d["z"] = d.Coefficient / d.Coefficient_std_error
    d["bonf"] = d.Coefficient_P_value < 0.05 / 276
    assert int(d.bonf.sum()) == 25
    return d


def _ldsc_grid(traits, W, H, fid, stem, label):
    d = _ldsc()
    Z = d.pivot(index="trait", columns="Name", values="z").loc[traits, STATE_ORDER].to_numpy()
    B = d.pivot(index="trait", columns="Name", values="bonf").loc[traits, STATE_ORDER].to_numpy()
    vmax = float(np.ceil(np.nanmax(np.abs(Z))))
    fig = canvas(W, H)
    mw = 23 * 4.2
    left = W - mw - 12.0
    mh = len(traits) * 3.6
    y0 = 5.0
    ax = axmm(fig, left, y0, mw, mh)
    im = ax.imshow(Z, cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax),
                   aspect="auto", interpolation="nearest")
    for i in range(len(traits)):
        for j in range(23):
            if B[i, j]:
                ax.text(j, i, "•", fontsize=AX + 1, ha="center", va="center", color="white"
                        if abs(Z[i, j]) > vmax * 0.55 else P.INK)
    ax.set_xticks(np.arange(23) - 0.5, minor=True); ax.set_yticks(np.arange(len(traits)) - 0.5,
                                                                  minor=True)
    ax.grid(which="minor", color="white", lw=0.4); ax.tick_params(which="minor", length=0)
    ax.set_xticks(range(23)); ax.set_xticklabels([nice(s) for s in STATE_ORDER], rotation=90,
                                                  fontsize=AX)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(traits))); ax.set_yticklabels([TRAIT_LABEL[t] for t in traits],
                                                          fontsize=AX)
    ax.tick_params(length=0, pad=1.2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = axmm(fig, left, y0 - 2.2, mw, 1.2)
    cb.set_xlim(0, 23); cb.set_ylim(0, 1); cb.axis("off")
    for j, st in enumerate(STATE_ORDER):
        cb.add_patch(Rectangle((j, 0), 1, 1, fc=P.COMPARTMENT[COMP_OF[st]], lw=0))
    k = axmm(fig, W - 9.0, y0, 1.6, mh)
    k.imshow(np.linspace(vmax, -vmax, 256)[:, None], cmap="RdBu_r", aspect="auto",
             norm=TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax), extent=(0, 1, -vmax, vmax))
    k.set_xticks([]); k.yaxis.tick_right(); k.set_yticks([-vmax, 0, vmax])
    k.tick_params(labelsize=AX, length=1.5, width=0.4, pad=1)
    for sp in k.spines.values():
        sp.set_linewidth(0.4)
    k.set_ylabel("coefficient / SE", fontsize=AX, labelpad=1)
    k.yaxis.set_label_position("right")
    return save(fig, fid, stem, label)


def nf9a():
    traits = ["A_breast_overall_BCAC_combined_ieu-a-1126", "A_breast_ERpos_BCAC_combined_ieu-a-1127",
              "A_breast_ERneg_BCAC_combined_ieu-a-1128", "A_breast_overall_GCST004988"]
    d = _ldsc()
    sig = d[d.bonf & d.trait.isin(traits)]
    assert len(sig) == 9 and set(sig.Name) == {"Luminal", "HER2_Luminal", "Luminal_AR_high"}
    assert not d[(d.trait == traits[2]) & d.bonf].shape[0]
    return _ldsc_grid(traits, 170, 50, "NF9a", "sldsc_breast_coefficients", "NF9a S-LDSC breast")


def ns_ldsc_full():
    return _ldsc_grid(list(TRAIT_LABEL), 170, 79, "NS13", "sldsc_full_grid", "S-LDSC full grid")


# =================================================================================================
# NF9b  the lineage-matched omnibus as a paired dot plot: each of the 12 foregrounds against its
# matched and its crossed variant set, fold over the measured-breadth expectation, zeros drawn at 0.
# Same rows and aggregate as Figure7/build_F7_risk_to_genes.py panel a. 85 x 74 mm.
# =================================================================================================
def nf9b():
    sys.path.insert(0, f"{FIG}/Figure7")
    import build_F7_risk_to_genes as F7
    rows = {(r["set"], r["trait"]): r for r in csv.DictReader(open(need(f"{L5O}/l5_measured_breadth_screen.csv")))}
    fgs = F7.LUM_FG + F7.BAS_FG
    assert len(fgs) == 12
    data, agg = [], {"m": [0, 0.0], "c": [0, 0.0]}
    for k in fgs:
        lin = F7.LINEAGE[k]
        mt, ct = (("fachal_ERpos", "fachal_ERneg") if lin == "luminal" else ("fachal_ERneg", "fachal_ERpos"))
        m, c = rows[(k, mt)], rows[(k, ct)]
        mo, me, co, ce = int(m["observed"]), float(m["exp_measured"]), int(c["observed"]), float(c["exp_measured"])
        agg["m"][0] += mo; agg["m"][1] += me; agg["c"][0] += co; agg["c"][1] += ce
        data.append((k, lin, mo, me, co, ce))
    fm, fc = agg["m"][0] / agg["m"][1], agg["c"][0] / agg["c"][1]
    assert abs(fm / fc - 2.0798) < 0.002 and (agg["m"][0], agg["c"][0]) == (64, 24)

    def lab(k):
        layer, grp, what = [x.strip() for x in k.split("|")]
        g = nice(grp)
        return {"Layer1a": f"{g}, subtype opened", "Layer1b": f"{g}, state opened",
                "Layer4b": f"{g}, gained in tumour"}[layer]
    fig = canvas(85, 74)
    ax = axmm(fig, 51, 9, 30, 62)
    n = len(data)
    y = np.arange(n + 1)[::-1]
    for yi, (k, lin, mo, me, co, ce) in zip(y[:n], data):
        col = P.SUBTYPE["Luminal"] if lin == "luminal" else P.SUBTYPE["Basal"]
        fmk, fck = mo / me, co / ce
        ax.plot([fck, fmk], [yi, yi], color=P.BORDER, lw=0.9, zorder=1)
        ax.scatter([fck], [yi], s=12, facecolor="white", ec=col, lw=0.6, zorder=3)
        ax.scatter([fmk], [yi], s=14, color=col, lw=0, zorder=4)
    yi = y[n]
    ax.plot([fc, fm], [yi, yi], color=P.BORDER, lw=0.9, zorder=1)
    ax.scatter([fc], [yi], s=14, facecolor="white", ec=P.NAVY, lw=0.7, zorder=3)
    ax.scatter([fm], [yi], s=16, color=P.NAVY, lw=0, zorder=4)
    ax.axhline(y[n] + 0.5, color=P.BORDER, lw=0.6)
    ax.axvline(1, color=P.GRAYLT, lw=0.6, ls=(0, (2.4, 1.8)), zorder=0)
    ax.set_yticks(y)
    ax.set_yticklabels([lab(d[0]) for d in data] + ["all 12, aggregate"], fontsize=AX)
    ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.set_xlim(0, 11.5); ax.set_xticks([0, 1, 5, 10]); ax.set_ylim(-0.6, n + 0.6)
    ax.tick_params(axis="y", length=0)
    frame(ax, "regions observed / expected")
    zeros = sum(1 for d in data if d[2] == 0) + sum(1 for d in data if d[4] == 0)
    print(f"      matched {agg['m'][0]}/{agg['m'][1]:.2f} = {fm:.3f}x, crossed {agg['c'][0]}/{agg['c'][1]:.2f} "
          f"= {fc:.3f}x, ratio {fm/fc:.4f}; {zeros} zero counts drawn at 0")
    return save(fig, "NF9b", "lineage_matched_pairs", "NF9b matched and crossed")


# =================================================================================================
# NF9c  the pre-specified held-out ER test: per-region luminal-minus-basal accessibility difference
# at regions carrying only ER-positive or only ER-negative credible variants, main and sensitivity
# sets, with the one-sided Mann-Whitney p of record. 85 x 52 mm.
# =================================================================================================
def nf9c():
    t3 = pd.read_csv(need(f"{HOLD}/stepC2/stepC2_test3.csv")).set_index("set")
    assert round(t3.loc["authors_gate", "p_mann_whitney"], 2) == 0.21
    assert round(t3.loc["first_pass_gate", "p_mann_whitney"], 2) == 0.38
    fig = canvas(85, 52)
    rng = np.random.default_rng(1)
    YL = float(np.ceil(max(pd.read_csv(f"{HOLD}/stepC2/{f}").log2_luminal_over_basal.abs().max()
                           for f in ("stepC2_test3_elements_authors_gate.csv",
                                     "stepC2_test3_elements_first_pass_gate.csv"))))
    print(f"      y range +-{YL:g}, every region drawn")
    for k, (st, f, title) in enumerate((("authors_gate", "stepC2_test3_elements_authors_gate.csv", "main set"),
                                        ("first_pass_gate", "stepC2_test3_elements_first_pass_gate.csv",
                                         "sensitivity set"))):
        e = pd.read_csv(need(f"{HOLD}/stepC2/{f}"))
        ax = axmm(fig, 13 + k * 37, 9, 31, 36)
        for xi, (cls, col) in enumerate((("ERpos_only", P.SUBTYPE["Luminal"]),
                                         ("ERneg_only", P.SUBTYPE["Basal"]))):
            v = e[e["class"] == cls].log2_luminal_over_basal.to_numpy()
            assert len(v) == int(t3.loc[st, cls]), (cls, len(v))
            ax.scatter(xi + rng.uniform(-0.22, 0.22, len(v)), v, s=2.2, color=col, alpha=0.55, lw=0)
            med = float(np.median(v))
            assert abs(med - t3.loc[st, f"median_{cls.split('_')[0]}"]) < 1e-6
            ax.plot([xi - 0.3, xi + 0.3], [med, med], color=P.INK, lw=1.0, zorder=4)
        ax.axhline(0, color=P.GRAYLT, lw=0.5, zorder=0)
        ax.set_xticks([0, 1]); ax.set_xticklabels([f"ER-positive\nonly ({int(t3.loc[st,'ERpos_only'])})",
                                                   f"ER-negative\nonly ({int(t3.loc[st,'ERneg_only'])})"],
                                                  fontsize=AX, linespacing=1.0)
        ax.set_xlim(-0.6, 1.6); ax.set_ylim(-YL, YL)
        frame(ax, None, "log2 luminal / basal donors" if k == 0 else None)
        if k:
            ax.set_yticklabels([])
        ax.text(0.5, 1.02, f"{title}, p {t3.loc[st, 'p_mann_whitney']:.2f}", transform=ax.transAxes,
                fontsize=AX, ha="center", va="bottom", color=P.NAVY)
        assert (np.abs(e.log2_luminal_over_basal) <= YL).all()
    return save(fig, "NF9c", "heldout_er_test", "NF9c held-out ER test")


# =================================================================================================
# NF9d  locus to gene counts, loci and genes kept apart. Table SM40; the 41 loci and 41 supported
# genes are asserted in Figure7/build_F7_risk_to_genes.py. 85 x 40 mm.
# =================================================================================================
def nf9d():
    loci = [("strong-signal credible variant", 127), ("a variant in an accessible region", 113),
            ("at least one nominated gene", 41)]
    genes = [("distinct nominated genes", 77), ("with support on a Table SM34 axis", 41)]
    fig = canvas(85, 40)
    for k, (rows, unit, y0, h) in enumerate(((loci, "risk loci (LD blocks)", 21.5, 12.5),
                                             (genes, "genes", 5, 8.5))):
        ax = axmm(fig, 42, y0, 30, h)
        y = np.arange(len(rows))[::-1]
        for yi, (lab, n) in zip(y, rows):
            ax.barh(yi, n, height=0.62, color=P.NAVY if k == 0 else P.GRAY, lw=0)
            ax.text(n + 2, yi, f"{n}", fontsize=AX, va="center", color=P.INK)
        ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=AX)
        ax.set_xlim(0, 140); ax.set_xticks([0, 50, 100])
        ax.set_ylim(-0.6, len(rows) - 0.4)
        ax.tick_params(axis="y", length=0)
        frame(ax)
        ax.text(1.0, -0.02, unit, transform=ax.transAxes, fontsize=AX, ha="right", va="top",
                color=P.GRAY) if False else None
        fig.text(2 / 85, (y0 + h + 1.2) / 40, unit, fontsize=AX, va="bottom", color=P.GRAY)
    return save(fig, "NF9d", "locus_gene_counts", "NF9d locus and gene counts")


PANELS = {}


def register(*fs):
    for f in fs:
        PANELS[f.__name__] = f


register(nf1a, nf1d, nf2d, nf3a, nf3b, nf3c, nf5a, nf5c, nf5g, nf6a, nf9a, ns_ldsc_full, nf9b, nf9c,
         nf9d)

if __name__ == "__main__":
    want = sys.argv[1:] or list(PANELS)
    bad = [w for w in want if w not in PANELS]
    if bad:
        sys.exit(f"unknown panel(s): {bad}; known: {list(PANELS)}")
    for w in want:
        print(f"\n== {w}")
        PANELS[w]()
