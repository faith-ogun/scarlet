#!/usr/bin/env python3
"""Builds panels of Figure 1 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, re, sys
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scarlet_palette import COMPARTMENT, GRAY
import printsize as PS

mpl.rcParams.update(PS.RC)
OUT = os.path.dirname(os.path.abspath(__file__))
L1  = f"{ROOT}/analysis/layer1_accessibility"

FS = {"compartment name": 7.5, "count and share": 7.0}
W_MM = float(os.environ.get("E_WIDTH_MM", PS.cols(4) * PS.MM))   # one of four across 170 mm

MALIG   = ["Luminal","Luminal_Proliferating","Luminal_AR_high","Luminal_TamR","Basal_like_EMT",
           "HER2_Epithelial","HER2_Luminal"]
NORMEPI = ["Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial"]
IMMUNE  = ["CD4_T","CD8_T","Treg","NK","B_cell","Plasma","DC","Mast","Cycling_T","Monocyte",
           "Macrophage"]
STROMAL = ["Stromal_CAF","Endothelial"]
def comp(ct):
    if ct in MALIG:   return "Malignant epithelial"
    if ct in NORMEPI: return "Normal epithelial"
    if ct in IMMUNE:  return "Immune"
    if ct in STROMAL: return "Stromal"
    return "Low-quality"

ORDER = [("Malignant epithelial", "malignant"), ("Normal epithelial", "normal_epi"),
         ("Immune", "immune"), ("Stromal", "stromal")]

umap = list(csv.DictReader(open(f"{L1}/figures/umap_coords_celltype.csv")))
ann  = list(csv.DictReader(open(f"{ROOT}/build/annotation_rna/outputs/cell_annotations.csv")))
X   = np.array([[float(u["UMAP1"]), float(u["UMAP2"])] for u in umap])
v3  = np.array([a["celltype_v3"] for a in ann])
if len(v3) != len(X): sys.exit(f"coords and annotations disagree: {len(X)} vs {len(v3)}")

KEEP = v3 != "Low_Quality_Doublet"
X, v3 = X[KEEP], v3[KEEP]
cp = np.array([comp(c) for c in v3])
N = len(v3)
print(f"analysis set: {N:,} nuclei, {len(set(v3))} cell types ({(~KEEP).sum():,} doublets excluded)")
if N != 511503: print(f"  NOTE: expected 511,503, got {N:,}. Check celltype_v3 before shipping.")
if (cp == "Low-quality").any():
    sys.exit(f"{(cp=='Low-quality').sum():,} nuclei fall outside the four compartments; "
             "the panel would state four shares that do not sum to the atlas")

SHARE = {cc: ((cp == cc).sum(), 100.0 * (cp == cc).sum() / N) for cc, _ in ORDER}
for cc, _ in ORDER: print(f"  {cc:22} {SHARE[cc][0]:>8,}  {SHARE[cc][1]:5.1f}%")
assert abs(sum(s for _, s in SHARE.values()) - 100) < 1e-6

PAD_MM, GAP_MM = 0.6, 3.0
W = PS.mm(W_MM)
probe = plt.figure(figsize=(W, 2.0), dpi=300)
h_name  = PS.text_in(probe, "Malignant epithelial", FS["compartment name"], weight="bold")[1]
h_share = PS.text_in(probe, "199,452 nuclei, 39.0%", FS["count and share"])[1]
w_name  = PS.widest(probe, [cc for cc, _ in ORDER], FS["compartment name"], weight="bold")
w_share = PS.widest(probe, [f"{n:,} nuclei, {s:.1f}%" for n, s in SHARE.values()],
                    FS["count and share"])
plt.close(probe)
if max(w_name, w_share) > W - 2 * PS.mm(PAD_MM):
    print(f"  NOTE: the widest key line is {max(w_name,w_share)*PS.MM:.1f} mm in a "
          f"{W_MM:.1f} mm panel and will overrun. Raise E_WIDTH_MM.")

PAD  = PS.mm(PAD_MM)
KEYH = PAD + h_name + 0.012 + h_share + 0.035     # the two key lines above the cloud
H    = KEYH + (W - 2 * PAD) + PAD                 # square cloud


def draw(ax, cc):
    """Grey the whole atlas, then colour this compartment over it. Markers are sized for the
    canvas: at 40 mm the 0.4 pt^2 used on the old 107 mm panel rendered as scattered dust."""
    k = (W - 2 * PAD) / PS.mm(107.0)              # relative to the size those sizes were tuned at
    m = cp == cc
    ax.scatter(X[~m, 0], X[~m, 1], s=0.40 * k, c="#E9ECF0", linewidths=0, rasterized=True)
    ax.scatter(X[m, 0],  X[m, 1],  s=0.55 * k, c=COMPARTMENT[cc], linewidths=0,
               rasterized=True, alpha=0.75)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color("#CCCCCC"); s.set_linewidth(0.5)
    ax.set_xlim(X[:, 0].min() - 0.6, X[:, 0].max() + 0.6)
    ax.set_ylim(X[:, 1].min() - 0.6, X[:, 1].max() + 0.6)


def key(fig, cc, x0, w, ytop):
    """Compartment name, then its count and share. The share is the panel's whole reason for
    existing, so it is in the compartment's own colour and the name sits above it."""
    n, s = SHARE[cc]
    fig.text(x0 / fig.get_size_inches()[0], (ytop - h_name) / fig.get_size_inches()[1], cc,
             fontsize=FS["compartment name"], fontweight="bold", color=COMPARTMENT[cc], va="bottom")
    fig.text(x0 / fig.get_size_inches()[0],
             (ytop - h_name - 0.012 - h_share) / fig.get_size_inches()[1],
             f"{n:,} nuclei, {s:.1f}%", fontsize=FS["count and share"], color=GRAY, va="bottom")


# ---- one file per compartment, for dropping in singly ------------------------------------------
for cc, slug in ORDER:
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([PAD / W, PAD / H, (W - 2 * PAD) / W, (W - 2 * PAD) / H])
    draw(ax, cc)
    key(fig, cc, PAD, W - 2 * PAD, H - PAD)
    PS.save(fig, f"{OUT}/E_compartment_{slug}")
    print(f"  wrote E_compartment_{slug}  {W*PS.MM:.1f} x {H*PS.MM:.1f} mm")

# ---- and the assembled strip, so the whole panel can go in as one -------------------------------
GAP = PS.mm(GAP_MM)
SW  = 4 * W + 3 * GAP
fig = plt.figure(figsize=(SW, H), dpi=300)
for i, (cc, _) in enumerate(ORDER):
    x0 = i * (W + GAP)
    ax = fig.add_axes([(x0 + PAD) / SW, PAD / H, (W - 2 * PAD) / SW, (W - 2 * PAD) / H])
    draw(ax, cc)
    key(fig, cc, x0 + PAD, W - 2 * PAD, H - PAD)
PS.save(fig, f"{OUT}/E_compartments_row")
ok = PS.audit(fig, FS, "Figure 1E, assembled strip")
print(f"wrote E_compartments_row  {SW*PS.MM:.1f} x {H*PS.MM:.1f} mm  floor {'OK' if ok else 'BREACHED'}")
