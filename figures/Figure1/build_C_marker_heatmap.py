#!/usr/bin/env python3
"""Builds panels of Figure 1 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, sys
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scarlet_palette import CELLTYPE, COMPARTMENT, INK, GRAY
import printsize as PS

mpl.rcParams.update(PS.RC)

SRC = f"{ROOT}/analysis/layer1_accessibility/outputs/F1B_marker_genescore_celltype_v3.csv"
OUT = os.path.dirname(os.path.abspath(__file__))
CMAP = os.environ.get("F1C_CMAP", "RdBu_r")
PCT  = float(os.environ.get("F1C_PCT", "95"))
TAG  = os.environ.get("F1C_TAG", "")
W_MM = float(os.environ.get("F1C_WIDTH_MM", PS.FULL_MM))   # the column it will be PRINTED in
# Rows default to SQUARE cells. Figure 1 does not fit in 195 mm of artwork with this panel at
# its square height, so F1C_ROW_MM sets the row pitch directly; the floor is what a rotated
# 7 pt label needs, 1.15 * 7 / 72 inch = 2.84 mm, below which the cell type names collide.
ROW_MM = os.environ.get("F1C_ROW_MM")

# every point size on the page, in one place, all at or above our 7 pt floor
FS = {"gene names": 7.0, "cell type names": 7.0, "lineage names": 7.0,
      "compartment names": 7.0, "colourbar label": 7.0, "colourbar ticks": 7.0}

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
LIN_ORDER = ["Epithelial","Luminal","AR","Cycling","HER2","Basal","T","Treg","NK","B","Plasma",
             "Myeloid","DC","Mast","Fibroblast","Endothelial"]
LINCOL = {"Epithelial":"#C8102E","Luminal":"#C8102E","AR":"#C8102E","Cycling":"#C8102E",
          "HER2":"#C8102E","Basal":"#2E7D32","T":"#E58A00","Treg":"#E58A00","NK":"#E58A00",
          "B":"#E58A00","Plasma":"#E58A00","Myeloid":"#E58A00","DC":"#E58A00","Mast":"#E58A00",
          "Fibroblast":"#1F6FB2","Endothelial":"#1F6FB2"}

rows = list(csv.DictReader(open(SRC)))
lin_of, genes = {}, []
for r in rows:
    if r["gene"] not in lin_of:
        lin_of[r["gene"]] = r["lineage"]; genes.append(r["gene"])
genes.sort(key=lambda g: (LIN_ORDER.index(lin_of[g]) if lin_of[g] in LIN_ORDER else 99, g))
order = [ct for _, cts in BLOCKS for ct in cts]
present = {r["celltype_v3"] for r in rows}
if set(order) != present: sys.exit(f"block order and data disagree: {set(order) ^ present}")

Z = np.full((len(order), len(genes)), np.nan)
ci = {c: i for i, c in enumerate(order)}; gi = {g: j for j, g in enumerate(genes)}
for r in rows:
    Z[ci[r["celltype_v3"]], gi[r["gene"]]] = float(r["z"]) if r["z"] not in ("", "NA") else np.nan
nr, ng = Z.shape

# ---- margins MEASURED from the text they must hold, in inches, not guessed as fractions --------
W = PS.mm(W_MM)
probe = plt.figure(figsize=(W, 4.0), dpi=300)
ct_names   = [c.replace("_", " ") for c in order]
w_ct       = PS.widest(probe, ct_names, FS["cell type names"])
h_gene     = max(PS.text_in(probe, g, FS["gene names"], style="italic", rotation=90)[1] for g in genes)
h_lin      = max(PS.text_in(probe, l, FS["lineage names"], rotation=90)[1] for l in LIN_ORDER)
w_comp     = PS.text_in(probe, "Malignant\nepithelial", FS["compartment names"], rotation=90)[0]
CB_LABEL   = "gene activity\nz across cell types"   # two lines: one line overran the canvas edge
w_cblab, h_cblab = PS.text_in(probe, CB_LABEL, FS["colourbar label"])
h_cbtick   = PS.text_in(probe, "-2", FS["colourbar ticks"])[1]
plt.close(probe)

PAD        = 0.045
BRACKET    = 0.055                       # the 3 pt compartment bracket plus its gap
BAND_H     = 0.055                       # the lineage colour band
left       = PAD + w_comp + 0.05 + BRACKET
right      = PAD + w_ct + 0.045
bottom     = PAD + h_gene + PS.mm(2.2)
top        = PAD + h_lin + 0.05 + BAND_H + 0.035
mw         = W - left - right            # the matrix itself
colw       = mw / ng
ROW_MIN    = 1.15 * 7.0 / 72
rowh       = PS.mm(float(ROW_MM)) if ROW_MM else colw
if rowh < ROW_MIN:
    sys.exit(f"a {rowh*PS.MM:.2f} mm row pitch collides {FS['cell type names']:.0f} pt names; "
             f"the floor is {ROW_MIN*PS.MM:.2f} mm")
mh         = rowh * nr
H          = bottom + mh + top

fig = plt.figure(figsize=(W, H), dpi=300)
ax  = fig.add_axes([left / W, bottom / H, mw / W, mh / H])
lax = fig.add_axes([left / W, (bottom + mh + 0.035) / H, mw / W, BAND_H / H])
# the colourbar stack reads UPWARD from the bar: bar, then its tick numbers, then its label, and
# all three have to fit under the top pad. Hand-placing the bar clipped the label off the canvas.
CB_BAR = 0.055
CB_W   = max(w_cblab, min(1.15, right - 0.10))   # never narrower than its own label
cb_top = PAD + h_cblab + 0.03 + h_cbtick + CB_BAR
cax = fig.add_axes([(W - PAD - CB_W) / W, (H - cb_top) / H, CB_W / W, CB_BAR / H])

vmax = float(np.nanpercentile(np.abs(Z), PCT))
im = ax.imshow(Z, cmap=CMAP, norm=TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax),
               aspect="auto", interpolation="nearest")

# A thin rule between every cell so the blocks read as discrete squares. Drawn as explicit
# segments BOUNDED TO THE DATA, not as a minor grid: a minor grid spans the whole xlim and would
# rule the empty label margin on the left as well. lw raised to 0.4: the journal's only line rule
# is that everything exceed 0.25 pt, and 0.30 left no margin for a rasteriser.
for x in np.arange(0.5, ng - 0.5, 1):
    ax.plot([x, x], [-0.5, nr - 0.5], color=INK, lw=PS.MIN_LINE_PT, alpha=0.5, zorder=3, clip_on=False)
for yv in np.arange(0.5, nr - 0.5, 1):
    ax.plot([-0.5, ng - 0.5], [yv, yv], color=INK, lw=PS.MIN_LINE_PT, alpha=0.5, zorder=3, clip_on=False)
ax.plot([-0.5, ng - 0.5, ng - 0.5, -0.5, -0.5], [-0.5, -0.5, nr - 0.5, nr - 0.5, -0.5],
        color=INK, lw=0.6, zorder=4, clip_on=False)

ax.set_xticks(range(ng)); ax.set_xticklabels(genes, rotation=90, fontsize=FS["gene names"], style="italic")
ax.yaxis.tick_right()
ax.set_yticks(range(nr)); ax.set_yticklabels(ct_names, fontsize=FS["cell type names"])
ax.tick_params(axis="y", length=0, pad=3); ax.tick_params(axis="x", length=1.6)
for s in ax.spines.values(): s.set_visible(False)

# the band axis MUST span exactly what the matrix spans, or every lineage block is offset from its
# own columns. Both are now the same add_axes rectangle and the same data limits, so they cannot
# drift apart the way they did when the band carried a hand-written xlim.
lax.set_xlim(-0.5, ng - 0.5); lax.set_ylim(0, 1); lax.axis("off")
for lin in LIN_ORDER:
    idx = [gi[g] for g in genes if lin_of[g] == lin]
    if not idx: continue
    a, b = min(idx) - 0.5, max(idx) + 0.5
    lax.add_patch(plt.Rectangle((a, 0.0), b - a, 1.0, facecolor=LINCOL.get(lin, GRAY),
                                edgecolor="white", lw=0.8))
    lax.text((a + b) / 2, 1.45, lin, rotation=90, ha="center", va="bottom",
             fontsize=FS["lineage names"], color=INK, clip_on=False)

i = 0
for comp, cts in BLOCKS:
    a, b = i - 0.42, i + len(cts) - 0.58
    xb = -0.5 - BRACKET / colw * 0.55
    ax.plot([xb, xb], [a, b], color=COMPARTMENT[COMPKEY[comp]], lw=3.0,
            solid_capstyle="butt", clip_on=False)
    ax.text(-0.5 - (BRACKET + w_comp * 0.55) / colw, (a + b) / 2, comp, rotation=90,
            ha="center", va="center", linespacing=1.05,
            fontsize=FS["compartment names"], color=COMPARTMENT[COMPKEY[comp]], clip_on=False)
    i += len(cts)
ax.set_xlim(-0.5, ng - 0.5)

cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label(CB_LABEL, fontsize=FS["colourbar label"], labelpad=3, linespacing=1.15)
cax.xaxis.set_label_position("top"); cax.xaxis.tick_top()
cb.ax.tick_params(labelsize=FS["colourbar ticks"], length=1.8, pad=1.5); cb.outline.set_visible(False)

ok = PS.audit(fig, FS, f"Figure 1C{TAG}")
print(f"      matrix {mw*PS.MM:.1f} x {mh*PS.MM:.1f} mm, {colw*PS.MM:.2f} mm per column, "
      f"{rowh*PS.MM:.2f} mm per row "
      f"(needs > {1.15*FS['gene names']/72*PS.MM:.2f} mm for rotated {FS['gene names']:.0f} pt names)")
PS.save(fig, f"{OUT}/C_marker_geneactivity{TAG}")
print(f"wrote C_marker_geneactivity{TAG}  cmap={CMAP} pct={PCT}  {nr} x {ng}  floor {'OK' if ok else 'BREACHED'}")
