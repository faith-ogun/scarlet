#!/usr/bin/env python3
"""Builds panels of Figure S2 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, sys, collections
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import scarlet_palette as P
import printsize as PS

mpl.rcParams.update(PS.RC)
# 27 Nov 2026, final production: S2_OUT and the *_W_MM settings replot c to f for the paired
# supplementary layout; with none set, the build is the one it always was.
OUT = os.environ.get("S2_OUT", os.path.dirname(os.path.abspath(__file__)) + "/panels")
FS = {"cell type names": 7.0, "compartment names": 7.0, "axis text": 7.0,
      "axis label": 8.0, "key": 7.0, "value": 7.0, "sub-panel name": 7.5}

# identical to panels a and b, so the three stack row for row
BLOCKS = [
 ("Malignant\nepithelial", ["Luminal","Luminal_TamR","Luminal_AR_high","Luminal_Proliferating",
                            "HER2_Luminal","HER2_Epithelial","Basal_like_EMT"]),
 ("Normal\nepithelial",    ["Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial"]),
 ("Immune",                ["CD4_T","CD8_T","Treg","Cycling_T","NK","B_cell","Plasma",
                            "Macrophage","Monocyte","DC","Mast"]),
 ("Stromal",               ["Stromal_CAF","Endothelial"]),
]
COMPKEY = {"Malignant\nepithelial":"Malignant epithelial","Normal\nepithelial":"Normal epithelial",
           "Immune":"Immune","Stromal":"Stromal"}
ORDER = [ct for _, cts in BLOCKS for ct in cts]
NR = len(ORDER)

COHORTS = ["HTAN_WUSTL", "Regner2025", "BhatNakshatri_2024", "Fang_2024", "ENCODE_2021",
           "Kumegawa_2022"]
NICE = {"HTAN_WUSTL": "HTAN WUSTL", "Regner2025": "Regner 2025",
        "BhatNakshatri_2024": "Bhat-Nakshatri 2024", "Fang_2024": "Fang 2024",
        "ENCODE_2021": "ENCODE Zhang", "Kumegawa_2022": "Kumegawa 2022"}
PALKEY = {"Regner2025": "Regner_2025", "ENCODE_2021": "ENCODE_Zhang"}

CELLS = list(csv.DictReader(open(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv")))
CT = {x["cell"]: x["celltype_v3"] for x in CELLS}
print(f"analysis set: {len(CT):,} nuclei")
if len(CT) != 511503: sys.exit(f"expected 511,503, got {len(CT):,}")


def rowlabels(ax, aw_in, w_ct, w_comp, gap, br, pad_l):
    """Compartment bracket and rotated name, left of the axes, as in panels a and b.

    POSITIONS ARE DERIVED FROM THE AXIS'S OWN DATA RANGE. A hand-written x in data units cannot be
    shared between a 0-to-1 score axis and a 0-to-100 percentage axis, and when it was, the bracket
    on panel c landed a whole axis-width off to the left. Everything here is measured in inches and
    converted with the axis's own units-per-inch, and nothing widens xlim: the labels are drawn
    outside the data range with clip_on=False, so the bottom spine still spans the data only.
    """
    lo, hi = ax.get_xlim()
    upi = (hi - lo) / aw_in
    x_br = lo - (pad_l + w_ct + gap + br / 2) * upi
    x_tx = lo - (pad_l + w_ct + gap + br + gap + w_comp / 2) * upi
    i = 0
    for comp, cts in BLOCKS:
        a, b = i - 0.48, i + len(cts) - 0.52
        ax.plot([x_br] * 2, [a, b], color=P.COMPARTMENT[COMPKEY[comp]], lw=2.6,
                solid_capstyle="butt", clip_on=False)
        ax.text(x_tx, (a + b) / 2, comp, rotation=90, ha="center", va="center", linespacing=1.05,
                fontsize=FS["compartment names"], color=P.COMPARTMENT[COMPKEY[comp]],
                clip_on=False)
        i += len(cts)


def frame(ax, xlab=None):
    ax.tick_params(labelsize=FS["axis text"], length=2, width=0.5)
    ax.tick_params(axis="y", length=0, pad=3)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.5); ax.spines["bottom"].set_color("#555555")
    if xlab: ax.set_xlabel(xlab, fontsize=FS["axis label"], labelpad=2)


# ============================ c : transfer confidence, 105 mm ===================================
def panel_c():
    REFS = [("HTAN WUSTL L4", "pred_HTAN_v2rna.csv", "predScore_HTAN", "#1A2744"),
            ("Wu 2021", "pred_WuMaj_v2rna.csv", "predScore_WuMaj", "#7E93B8")]
    stat = {}
    for label, fn, col, _ in REFS:
        d = collections.defaultdict(list)
        for x in csv.DictReader(open(f"{ROOT}/build/annotation_rna/outputs/{fn}")):
            c = CT.get(x["cell"])
            if c: d[c].append(float(x[col]))
        stat[label] = {k: np.percentile(v, [25, 50, 75]) for k, v in d.items()}
        allv = np.concatenate([np.array(v) for v in d.values()])
        print(f"  c: {label:16} median {np.median(allv):.3f}, {np.mean(allv > 0.5):.1%} above 0.5")
    for label in stat:
        s = sorted(stat[label], key=lambda k: stat[label][k][1])
        print(f"     {label:16} lowest {', '.join(f'{k} {stat[label][k][1]:.2f}' for k in s[:3])}")

    W = PS.mm(float(os.environ.get("S2C_W_MM", 105.0)))   # 85 left a band of white at the composite's right edge
    probe = plt.figure(figsize=(W, 4.0), dpi=300)
    names = [c.replace("_", " ") for c in ORDER]
    w_ct = PS.widest(probe, names, FS["cell type names"])
    w_comp = PS.text_in(probe, "Malignant\nepithelial", FS["compartment names"], rotation=90)[0]
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
    plt.close(probe)
    PAD, GAP, BR = PS.mm(0.6), PS.mm(1.1), PS.mm(0.9)
    left = PAD + w_comp + GAP + BR + GAP + w_ct + PS.mm(1.0)
    aw = W - left - PAD - PS.mm(2.5)
    ah = PS.mm(3.05) * NR
    bottom = PAD + h_xl + PS.mm(1.6) + PS.text_in(plt.figure(figsize=(1,1)), "0", FS["axis text"])[1] + PS.mm(1.8)
    plt.close("all")
    keyh = len(REFS) * (h_k + PS.mm(0.9))
    H = bottom + ah + PS.mm(1.6) + keyh + PAD
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    off = 0.21
    for j, (label, _, _, col) in enumerate(REFS):
        dy = off if j == 0 else -off
        for i, ct in enumerate(ORDER):
            q1, med, q3 = stat[label][ct]
            ax.plot([q1, q3], [i + dy] * 2, color=col, lw=1.5, solid_capstyle="butt", zorder=2)
            ax.scatter([med], [i + dy], s=7, c="white", edgecolors=col, linewidths=0.8, zorder=3)
    ax.axvline(0.5, color=P.GRAY, lw=0.6, ls=(0, (2.5, 1.5)), zorder=1)
    ax.set_ylim(NR - 0.45, -0.55)
    ax.set_xlim(0, 1.0); ax.set_xticks([0, 0.5, 1.0])
    ax.set_yticks(range(NR)); ax.set_yticklabels(names, fontsize=FS["cell type names"])
    frame(ax, "prediction score")
    rowlabels(ax, aw, w_ct, w_comp, GAP, BR, PS.mm(1.0))
    y = bottom + ah + PS.mm(1.6) + keyh - h_k
    for label, _, _, col in REFS:
        fig.patches.append(plt.Rectangle((PAD / W, (y + h_k * 0.30) / H), PS.mm(3.4) / W,
                                         (h_k * 0.18) / H, facecolor=col, edgecolor="none",
                                         transform=fig.transFigure, figure=fig))
        fig.text((PAD + PS.mm(4.4)) / W, (y + h_k * 0.22) / H,
                 f"{label}   median and interquartile range", fontsize=FS["key"],
                 color="#1F1F1F", va="baseline")
        y -= h_k + PS.mm(0.9)
    ok = PS.audit(fig, FS, "Figure S2c")
    PS.save(fig, f"{OUT}/c/S2c_transfer_confidence")
    print(f"  wrote S2c_transfer_confidence  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  floor {'OK' if ok else 'BREACHED'}")


# ============================ d : cohort representation, 105 mm =================================
def panel_d():
    t = collections.defaultdict(collections.Counter)
    for x in CELLS: t[x["celltype_v3"]][x["Dataset"]] += 1
    n_ge2 = 0
    single = []
    for ct in ORDER:
        tot = sum(t[ct].values())
        ge1 = sum(1 for v in t[ct].values() if v / tot >= 0.01)
        n_ge2 += ge1 >= 2
        dom = max(t[ct], key=t[ct].get)
        if t[ct][dom] / tot >= 0.90: single.append((ct, dom, t[ct][dom] / tot))
    print(f"  d: {n_ge2} of {NR} states drawn from >=2 cohorts at >=1% each")
    for ct, dom, f in sorted(single, key=lambda x: -x[2]):
        print(f"     effectively single-source: {ct:24} {f:.1%} {NICE[dom]}")

    W = PS.mm(float(os.environ.get("S2D_W_MM", 105.0)))   # 85 left a band of white at the composite's right edge
    probe = plt.figure(figsize=(W, 4.0), dpi=300)
    names = [c.replace("_", " ") for c in ORDER]
    w_ct = PS.widest(probe, names, FS["cell type names"])
    w_comp = PS.text_in(probe, "Malignant\nepithelial", FS["compartment names"], rotation=90)[0]
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
    w_ent = PS.widest(probe, [NICE[c] for c in COHORTS], FS["key"])
    w_xt = PS.widest(probe, ["100"], FS["axis text"]) / 2
    plt.close(probe)
    PAD, GAP, BR = PS.mm(0.6), PS.mm(1.1), PS.mm(0.9)
    left = PAD + w_comp + GAP + BR + GAP + w_ct + PS.mm(1.0)
    w_xt = PS.widest(probe, ["100"], FS["axis text"]) / 2   # the last tick label is centred
    aw = W - left - PAD - w_xt - PS.mm(0.8)
    ah = PS.mm(3.05) * NR
    bottom = PAD + h_xl + PS.mm(1.6) + h_k + PS.mm(1.8)
    NCOL = 2
    keyrows = -(-len(COHORTS) // NCOL)
    keyh = keyrows * (h_k + PS.mm(0.9))
    H = bottom + ah + PS.mm(1.6) + keyh + PAD
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    for i, ct in enumerate(ORDER):
        tot = sum(t[ct].values()); acc = 0.0
        for co in COHORTS:
            f = 100.0 * t[ct].get(co, 0) / tot
            if f <= 0: continue
            ax.barh(i, f, left=acc, height=0.68, color=P.DATASET[PALKEY.get(co, co)],
                    edgecolor="white", lw=0.35)
            acc += f
    ax.set_ylim(NR - 0.45, -0.55)
    ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100])
    ax.set_yticks(range(NR)); ax.set_yticklabels(names, fontsize=FS["cell type names"])
    frame(ax, "nuclei (%)")
    rowlabels(ax, aw, w_ct, w_comp, GAP, BR, PS.mm(1.0))
    colw = (W - 2 * PAD) / NCOL
    y = bottom + ah + PS.mm(1.6) + keyh - h_k
    for i, co in enumerate(COHORTS):
        cx, cy = divmod(i, keyrows)
        x = PAD + cx * colw
        yy = y - cy * (h_k + PS.mm(0.9))
        fig.patches.append(plt.Rectangle((x / W, (yy + h_k * 0.26) / H), PS.mm(1.7) / W,
                                         (h_k * 0.48) / H, facecolor=P.DATASET[PALKEY.get(co, co)],
                                         edgecolor="none", transform=fig.transFigure, figure=fig))
        fig.text((x + PS.mm(2.7)) / W, (yy + h_k * 0.22) / H, NICE[co], fontsize=FS["key"],
                 color="#1F1F1F", va="baseline")
    ok = PS.audit(fig, FS, "Figure S2d")
    PS.save(fig, f"{OUT}/d/S2d_cohort_representation")
    print(f"  wrote S2d_cohort_representation  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  floor {'OK' if ok else 'BREACHED'}")


# ============================ e and f : the copy-number check, 105 mm each ======================
# SPLIT ON 26 SEPTEMBER. This was one 170 x 95 mm panel with the score distribution on the left and
# the fraction over the gate on the right, so "panel e" meant two charts and the right half carried
# no row labels of its own: they lived on the left axis and were shared across the gutter. Split,
# f has to draw its own compartment bracket and cell-type names, which is the width it needed.
# Both are 115 mm and both are 23 rows, so the pair comes out the same size, 115 x 100 mm.
def _cnv():
    """WHY THIS PANEL EXISTS. celltype_v3 was assigned on marker gene activity and QC and NEVER used
    copy number, so per-nucleus CNV is a genuinely independent audit of the taxonomy: it asks, of
    every state, what a method that never saw the labels makes of it.

    THE GATE IS ITS OWN POSITIVE CONTROL. 4.9062 is the 99th percentile of the 119,963 immune nuclei,
    so by construction about 1% of immune nuclei must exceed it. They do, 0.38% to 1.59% in tumour
    tissue, which is the panel checking itself.

    BOTH HALVES ARE SPLIT BY TISSUE, because pooled the panel says the wrong thing. Pooled,
    Normal_Myoepithelial reads 12.33% above the gate and looks like a second contaminated state
    beside Normal_Epithelium_Mixed. Split, it is 0.64% in tumour tissue and 20.62% in NORMAL tissue,
    which is the opposite of aneuploidy: normal myoepithelium cannot be a fifth aneuploid. It is two
    Fang normal samples, NT_rep1 at 44.8% and NT_rep2 at 48.3%, supplying 97% of its flagged nuclei.
    Basal_Myoepithelial, the same lineage, sits at 0.36% and 0.34%, so it is not myoepithelium as a
    class. That is a caveat on the CNV SCORE, not on the taxonomy, and disclosing it is worth more
    than a clean-looking bar.

    THE LEFT HALF IS WHY THE RIGHT HALF IS NOT ENOUGH. A fraction above a threshold cannot say
    whether a state is contaminated or has a tail. Normal_Epithelium_Mixed has a tumour-tissue median
    of 0.06 with an interquartile range of -0.23 to 0.48, so its BULK IS DIPLOID and the 12.01% is a
    tail, which is the P66 result reproduced from a different direction. Its pooled 2.82% at 1,646 of
    58,452 reproduces P66's canonical number exactly.

    Every malignant state is 0.00% in normal tissue. The five HTAN samples with no curated tissue
    call, 34,930 nuclei, are excluded from the split rather than assigned to either side. Anything
    drawn from fewer than 500 nuclei is pale.
    """
    THR = 4.9062
    CUR = "TissueType_curated__SEE_README_whitelist_is_source_of_truth"
    meta = {}
    for r in csv.DictReader(open(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv")):
        meta[r["Sample"]] = (r.get(CUR) or "").strip() or (r["TissueType"].strip() or "Normal")
    raw = collections.defaultdict(lambda: collections.defaultdict(list))
    for x in csv.DictReader(open(f"{ROOT}/analysis/cnv_malignancy/outputs/per_cell_cnv_score_v5.csv")):
        if CT.get(x["cell"]) is None: continue
        try: sc = float(x["cnv_score"])
        except ValueError: continue
        if sc != sc: continue
        raw[x["CellType"]][meta.get(x["sample"], "Unknown")].append(sc)
    n_unk = sum(len(v["Unknown"]) for v in raw.values())
    st = {c: {t: (len(v), np.percentile(v, [25, 50, 75]), 100 * np.mean(np.array(v) > THR))
              for t, v in d.items() if v} for c, d in raw.items()}
    print(f"  e: gate {THR}, the 99th percentile of the immune nuclei; "
          f"{n_unk:,} uncalled-tissue nuclei excluded from the split")
    for ct in ORDER:
        r = []
        for t in ("Tumour", "Normal"):
            if t in st[ct]:
                n, q, f = st[ct][t]
                r.append(f"{t.lower()} med {q[1]:6.2f} IQR {q[0]:6.2f}-{q[2]:5.2f} {f:6.2f}% (n={n:>6,})")
        print(f"     {ct:26} " + "   ".join(r))

    return THR, st, n_unk


ARMS_E = [("tumour tissue", "Tumour", "#C8102E"), ("normal tissue", "Normal", "#2E7D32")]
NMIN = 500


def _cnv_frame(W_mm):
    """Measurements both halves need, at their own width."""
    W = PS.mm(W_mm)
    probe = plt.figure(figsize=(W, 4.0), dpi=300)
    names = [c.replace("_", " ") for c in ORDER]
    m = dict(W=W, names=names,
             w_ct=PS.widest(probe, names, FS["cell type names"]),
             w_comp=PS.text_in(probe, "Malignant\nepithelial", FS["compartment names"],
                               rotation=90)[0],
             h_k=PS.text_in(probe, "Ag", FS["key"])[1],
             h_xl=PS.text_in(probe, "Ag", FS["axis label"])[1],
             h_t=PS.text_in(probe, "Ag", FS["sub-panel name"])[1],
             w_num=PS.widest(probe, ["44.3"], FS["value"]))
    plt.close(probe)
    return m


def _cnv_footer(fig, W, H, PAD, h_k, n_unk):
    """The same four-line footer on both halves. e used to hold the tumour/normal key and f the two
    notes, which worked only while they shared one canvas; split, f had red and green bars and no
    key at all. Both notes are true of both halves, so both carry the whole block and the two
    panels come out the same height."""
    y = PAD + 4 * (h_k + PS.mm(1.0)) - h_k
    for alab, _, col in ARMS_E:
        fig.patches.append(plt.Rectangle((PAD / W, (y + h_k * 0.22) / H), PS.mm(1.7) / W,
                                         (h_k * 0.46) / H, facecolor=col, edgecolor="none",
                                         transform=fig.transFigure, figure=fig))
        fig.text((PAD + PS.mm(2.7)) / W, (y + h_k * 0.16) / H, alab, fontsize=FS["key"],
                 color="#1F1F1F", va="baseline")
        y -= h_k + PS.mm(1.0)
    fig.text(PAD / W, (y + h_k * 0.16) / H, f"pale: fewer than {NMIN} nuclei",
             fontsize=FS["key"], color=P.GRAY, va="baseline")
    y -= h_k + PS.mm(1.0)
    fig.text(PAD / W, (y + h_k * 0.16) / H, f"{n_unk:,} uncalled-tissue nuclei not shown",
             fontsize=FS["key"], color=P.GRAY, va="baseline")


def panel_e():
    THR, st, n_unk = _cnv()
    m = _cnv_frame(float(os.environ.get("S2EF_W_MM", 115.0))); W = m["W"]   # matched to f; the pair must be the same size
    PAD, GAP, BR = PS.mm(0.6), PS.mm(1.1), PS.mm(0.9)
    left = PAD + m["w_comp"] + GAP + BR + GAP + m["w_ct"] + PS.mm(1.0)
    aw = W - left - PAD - PS.mm(2.0)
    ah = PS.mm(3.05) * NR
    bottom = PAD + 4 * (m["h_k"] + PS.mm(1.0)) + PS.mm(2.0) + m["h_xl"] + PS.mm(1.6) + PS.mm(1.4)
    HEAD = m["h_t"] + m["h_k"] + PS.mm(2.6)
    H = bottom + ah + HEAD + PAD

    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    off, XL0, XL1 = 0.20, -1.2, 9.0
    for i, ct in enumerate(ORDER):
        for ai, (_, tkey, col) in enumerate(ARMS_E):
            if tkey not in st[ct]: continue
            n, q, _ = st[ct][tkey]
            a = 1.0 if n >= NMIN else 0.32
            y = i + (off if ai == 0 else -off)
            ax.plot([max(q[0], XL0), min(q[2], XL1)], [y, y], color=col, lw=1.5,
                    solid_capstyle="butt", alpha=a, zorder=2)
            ax.scatter([np.clip(q[1], XL0, XL1)], [y], s=7, c="white", edgecolors=col,
                       linewidths=0.8, zorder=3, alpha=a)
    ax.axvline(THR, color="#6B7280", lw=0.7, ls=(0, (2.5, 1.5)), zorder=1)
    ax.axvline(0, color="#E4E7EB", lw=0.6, zorder=0)
    ax.text(THR - 0.18, -1.15, f"gate {THR:.3f}", fontsize=FS["key"], color="#6B7280",
            ha="right", va="center", clip_on=False)
    ax.set_xlim(XL0, XL1); ax.set_xticks([0, 4, 8])
    ax.set_ylim(NR - 0.45, -1.6)
    ax.set_yticks(range(NR)); ax.set_yticklabels(m["names"], fontsize=FS["cell type names"])
    frame(ax, "per-nucleus CNV score")
    rowlabels(ax, aw, m["w_ct"], m["w_comp"], GAP, BR, PS.mm(1.0))
    fig.text(PAD / W, (bottom + ah + PS.mm(1.8) + m["h_t"]) / H, "score distribution",
             fontsize=FS["sub-panel name"], fontweight="bold", color="#1A2744", va="baseline")
    fig.text(PAD / W, (bottom + ah + PS.mm(1.8)) / H, "median and interquartile range",
             fontsize=FS["key"], color=P.GRAY, va="baseline")
    _cnv_footer(fig, W, H, PAD, m["h_k"], n_unk)
    os.makedirs(f"{OUT}/e", exist_ok=True)
    ok = PS.audit(fig, FS, "Figure S2e")
    PS.save(fig, f"{OUT}/e/S2e_cnv_score_distribution")
    print(f"  wrote S2e_cnv_score_distribution  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


def panel_f():
    THR, st, n_unk = _cnv()
    m = _cnv_frame(float(os.environ.get("S2EF_W_MM", 115.0))); W = m["W"]   # 5 mm wider than e: f carries two numeric columns
    PAD, GAP, BR, NUMGAP = PS.mm(0.6), PS.mm(1.1), PS.mm(0.9), PS.mm(1.6)
    left = PAD + m["w_comp"] + GAP + BR + GAP + m["w_ct"] + PS.mm(1.0)
    # the two numeric columns hang off the right of the bars, so they are reserved here rather
    # than allowed to overhang the canvas
    aw = W - left - PAD - NUMGAP - 2 * m["w_num"] - PS.mm(1.2) - PS.mm(1.8)
    ah = PS.mm(3.05) * NR
    bottom = PAD + 4 * (m["h_k"] + PS.mm(1.0)) + PS.mm(2.0) + m["h_xl"] + PS.mm(1.6) + PS.mm(1.4)
    HEAD = m["h_t"] + m["h_k"] + PS.mm(2.6)
    H = bottom + ah + HEAD + PAD

    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    bh = 0.66 / len(ARMS_E)
    XMAX = 50.0
    for i, ct in enumerate(ORDER):
        for ai, (_, tkey, col) in enumerate(ARMS_E):
            if tkey not in st[ct]: continue
            n, _, f = st[ct][tkey]
            a = 1.0 if n >= NMIN else 0.32
            y = i + (ai - (len(ARMS_E) - 1) / 2) * bh
            ax.barh(y, min(f, XMAX), height=bh * 0.86, color=col, linewidth=0, alpha=a)
            xn = XMAX + (NUMGAP + (ai + 1) * m["w_num"] + ai * PS.mm(1.2)) / aw * XMAX
            ax.text(xn, i, f"{f:.1f}", fontsize=FS["value"], va="center", ha="right", color=col,
                    alpha=1.0 if n >= NMIN else 0.55, clip_on=False)
    for ai, (_, _, col) in enumerate(ARMS_E):
        xn = XMAX + (NUMGAP + (ai + 1) * m["w_num"] + ai * PS.mm(1.2)) / aw * XMAX
        ax.text(xn, -1.05, "%", fontsize=FS["value"], va="center", ha="right", color=col,
                clip_on=False)
    ax.set_xlim(0, XMAX); ax.set_xticks([0, 25, 50])
    ax.set_ylim(NR - 0.45, -1.6)
    ax.set_yticks(range(NR)); ax.set_yticklabels(m["names"], fontsize=FS["cell type names"])
    frame(ax, "nuclei above the gate (%)")
    rowlabels(ax, aw, m["w_ct"], m["w_comp"], GAP, BR, PS.mm(1.0))
    fig.text(PAD / W, (bottom + ah + PS.mm(1.8) + m["h_t"]) / H, "fraction above the copy-number gate",
             fontsize=FS["sub-panel name"], fontweight="bold", color="#1A2744", va="baseline")
    fig.text(PAD / W, (bottom + ah + PS.mm(1.8)) / H,
             "the gate is the 99th percentile of the immune nuclei",
             fontsize=FS["key"], color=P.GRAY, va="baseline")
    _cnv_footer(fig, W, H, PAD, m["h_k"], n_unk)
    os.makedirs(f"{OUT}/f", exist_ok=True)
    ok = PS.audit(fig, FS, "Figure S2f")
    PS.save(fig, f"{OUT}/f/S2f_fraction_aneuploid")
    print(f"  wrote S2f_fraction_aneuploid  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


PANELS = {"c": panel_c, "d": panel_d, "e": panel_e, "f": panel_f}
for k in ([a for a in sys.argv[1:] if a in PANELS] or list(PANELS)):
    print(f"\n--- panel {k} ---")
    PANELS[k]()
