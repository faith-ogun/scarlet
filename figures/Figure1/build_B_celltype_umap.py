#!/usr/bin/env python3
"""Builds panels of Figure 1 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, sys, collections
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import printsize as PS

mpl.rcParams.update(PS.RC)
OUT = os.path.dirname(os.path.abspath(__file__))
L1  = f"{ROOT}/analysis/layer1_accessibility"
FS  = {"key": 7.0}
# _run.R: geom_point(size=.18) over a cloud of about 165 mm. ggplot's size unit is roughly one
# millimetre of diameter, so this reproduces that density at any cloud width.
REF_DOT_MM, REF_CLOUD_MM = 0.18, 165.0

# copied verbatim from _run.R so the panel does not change colour between builders
CT = {"B_cell":"#1f77b4","Basal_like_EMT":"#ff7f0e","Basal_Myoepithelial":"#2ca02c",
      "CD4_T":"#d62728","CD8_T":"#9467bd","Cycling_T":"#8c564b","DC":"#e377c2",
      "Endothelial":"#7f7f7f","HER2_Epithelial":"#bcbd22","HER2_Luminal":"#17becf",
      "Luminal":"#ffbb78","Luminal_AR_high":"#98df8a","Luminal_Proliferating":"#ff9896",
      "Luminal_TamR":"#c5b0d5","Macrophage":"#c49c94","Mast":"#f7b6d2","Monocyte":"#dbdb8d",
      "NK":"#9edae5","Normal_Epithelium_Mixed":"#393b79","Normal_Myoepithelial":"#637939",
      "Plasma":"#8c6d31","Stromal_CAF":"#843c39","Treg":"#7b4173"}

umap = list(csv.DictReader(open(f"{L1}/figures/umap_coords_celltype.csv")))
ann  = list(csv.DictReader(open(f"{ROOT}/build/annotation_rna/outputs/cell_annotations.csv")))
X    = np.array([[float(u["UMAP1"]), float(u["UMAP2"])] for u in umap])
v3   = np.array([a["celltype_v3"] for a in ann])
if len(v3) != len(X): sys.exit(f"coords and annotations disagree: {len(X)} vs {len(v3)}")
KEEP = v3 != "Low_Quality_Doublet"
X, v3 = X[KEEP], v3[KEEP]
N = len(v3)
print(f"analysis set: {N:,} nuclei, {len(set(v3))} cell types ({(~KEEP).sum():,} doublets excluded)")
if N != 511503: print(f"  NOTE: expected 511,503, got {N:,}.")
missing = set(v3) - set(CT)
if missing: sys.exit(f"no colour for {sorted(missing)}")

# The R build shuffles before plotting so no cell type is painted last over all the others. Same
# seed, same reason: without it the alphabetically-last state sits on top of the whole embedding.
# The shuffle only does anything if the points then go down in ONE scatter, which they now do.
rng = np.random.default_rng(1)
perm = rng.permutation(N)
Xs, v3s = X[perm], v3[perm]
RGBA = np.array([to_rgba(CT[c]) for c in v3s])
counts = collections.Counter(v3)
ORDER = sorted(CT)
ASPECT = (X[:, 0].max() - X[:, 0].min()) / (X[:, 1].max() - X[:, 1].min())


def build(w_mm, ncol, stem, key="side", cap_mm=None):
    """key='side' puts the key to the right of the cloud, key='below' puts it underneath.

    WHICH ONE REMOVES THE WHITE SPACE depends on the width. Genome Biology asks for figures cropped
    close, and a 23-entry key is a tall narrow block that rarely matches a square cloud, so the two
    leave a dead corner if they are just set side by side and the canvas trimmed to the taller.
    At 170 mm the cloud is the taller, and the key's rows are SPREAD down it to fill, up to twice
    their natural pitch. At 85 mm the key is the taller and cannot be spread anywhere useful, so it
    goes underneath in two columns instead, which fills the width instead of wasting it.
    """
    W = PS.mm(w_mm)
    probe = plt.figure(figsize=(W, 3.0), dpi=300)
    entries = [f"{c.replace('_', ' ')}  {counts[c]:,}" for c in ORDER]
    w_ent = PS.widest(probe, entries, FS["key"])
    h_ent = PS.text_in(probe, "Ag", FS["key"])[1]
    plt.close(probe)

    PAD, SW, GAPC, GAPK = PS.mm(0.6), PS.mm(1.7), PS.mm(3.0), PS.mm(2.5)
    colw = SW + PS.mm(1.0) + w_ent
    keyw = ncol * colw + (ncol - 1) * GAPC
    nrow = -(-len(ORDER) // ncol)
    NAT = h_ent + PS.mm(1.05)                          # the natural row pitch

    if key == "side":
        uw = W - 2 * PAD - keyw - GAPK
        if uw <= 0: sys.exit(f"a {ncol}-column key leaves no room at {w_mm} mm")
        uh = uw / ASPECT                               # never distort a UMAP
        # A HEIGHT CAP, because Figure 1 does not close otherwise. Never squash the cloud to meet
        # it: shrink it in both axes and give the width back to the key, spread across the gap.
        if cap_mm and uh > PS.mm(cap_mm):
            uh = PS.mm(cap_mm); uw = uh * ASPECT
            GAPK = W - 2 * PAD - keyw - uw
        ROWP = min(max(uh / nrow, NAT), 2.0 * NAT)     # spread to fill, but not absurdly
        keyh = nrow * ROWP
        H = 2 * PAD + max(uh, keyh)
        x_key, y_key = PAD + uw + GAPK, H - PAD
    else:
        uw = W - 2 * PAD
        uh = uw / ASPECT
        ROWP, keyh = NAT, nrow * NAT
        H = 2 * PAD + uh + PS.mm(2.0) + keyh
        x_key, y_key = PAD, H - PAD - uh - PS.mm(2.0)
        if keyw > uw + 1e-9: sys.exit(f"a {ncol}-column key is {keyw*PS.MM:.1f} mm under {w_mm} mm")

    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([PAD / W, (H - PAD - uh) / H, uw / W, uh / H])
    dot_pt = REF_DOT_MM * (uw * PS.MM / REF_CLOUD_MM) / PS.MM * 72.0
    ax.scatter(Xs[:, 0], Xs[:, 1], s=dot_pt ** 2, c=RGBA, linewidths=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color("#CCCCCC"); sp.set_linewidth(0.5)
    ax.set_xlim(X[:, 0].min() - 0.6, X[:, 0].max() + 0.6)
    ax.set_ylim(X[:, 1].min() - 0.6, X[:, 1].max() + 0.6)

    # the key, placed in measured inches rather than handed to a legend that sizes itself
    for i, c in enumerate(ORDER):
        cx, cy = divmod(i, nrow)
        x = x_key + cx * (colw + GAPC)
        y = y_key - (cy + 1) * ROWP + (ROWP - NAT) / 2
        fig.patches.append(plt.Rectangle((x / W, (y + h_ent * 0.26) / H), SW / W,
                                         (h_ent * 0.48) / H, facecolor=CT[c], edgecolor="none",
                                         transform=fig.transFigure, figure=fig))
        fig.text((x + SW + PS.mm(1.0)) / W, (y + h_ent * 0.22) / H,
                 f"{c.replace('_', ' ')}  {counts[c]:,}", fontsize=FS["key"], color="#1F1F1F",
                 va="baseline")
    if x_key + keyw > W - PAD + 1e-9:
        sys.exit(f"the {ncol}-column key reaches {(x_key+keyw)*PS.MM:.1f} mm on {w_mm} mm")
    ok = PS.audit(fig, FS, f"Figure 1B, {w_mm:.0f} mm, {ncol}-column key {key}")
    print(f"      cloud {uw*PS.MM:.1f} x {uh*PS.MM:.1f} mm, key {keyw*PS.MM:.1f} x {nrow*ROWP*PS.MM:.1f} mm, "
          f"dot {dot_pt/72*PS.MM:.3f} mm")
    PS.save(fig, f"{OUT}/{stem}")
    print(f"wrote {stem}  {W*PS.MM:.1f} x {H*PS.MM:.1f} mm  floor {'OK' if ok else 'BREACHED'}")


build(PS.FULL_MM, 2, "B_celltype_umap_full", key="side")
build(PS.HALF_MM, 2, "B_celltype_umap_half", key="below")
build(PS.FULL_MM, 2, "B_celltype_umap_capped", key="side", cap_mm=48.0)
