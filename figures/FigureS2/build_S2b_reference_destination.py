#!/usr/bin/env python3
"""Builds panels of Figure S2 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, sys, collections
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scarlet_palette import COMPARTMENT, INK
import printsize as PS

mpl.rcParams.update(PS.RC)

# every point size on the page, in one place, all at or above our floor
FS = {"column labels": 7.0, "cell type names": 7.0, "compartment names": 7.0,
      "reference titles": 8.0, "colourbar label": 7.0, "colourbar ticks": 7.0}
W_MM = float(os.environ.get("S2B_WIDTH_MM", PS.FULL_MM))

B = f"{ROOT}/build/annotation_rna/outputs"
OUT = os.path.dirname(os.path.abspath(__file__))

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
order = [ct for _, cts in BLOCKS for ct in cts]

HTAN_COLS = ["Tumor","Luminal mature","Luminal progenitor","Basal progenitor","T-cells","B-cells",
             "Plasma","Macrophages","DC","Mast","Fibroblasts","Pericytes","Endothelial"]
WU_COLS   = ["Cancer Epithelial","Normal Epithelial","T-cells","B-cells","Plasmablasts","Myeloid",
             "CAFs","PVL","Endothelial"]

ct_of = {x["cell"]: x["celltype_v3"]
         for x in csv.DictReader(open(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"))}
print(f"analysis set: {len(ct_of):,} nuclei")

def matrix(fn, field, cols):
    tally = collections.defaultdict(collections.Counter)
    for x in csv.DictReader(open(fn)):
        c = ct_of.get(x["cell"])
        if c: tally[c][x[field]] += 1
    M = np.full((len(order), len(cols)), np.nan)
    ns = []
    for i, ct in enumerate(order):
        t = tally[ct]; n = sum(t.values()); ns.append(n)
        if n: M[i] = [100.0 * t.get(c, 0) / n for c in cols]
    return M, ns

MH, nH = matrix(f"{B}/pred_HTAN_v2rna.csv", "predGroup_HTAN", HTAN_COLS)
MW, nW = matrix(f"{B}/pred_WuMaj_v2rna.csv", "predGroup_WuMaj", WU_COLS)
print(f"scored per reference: HTAN {sum(nH):,}  Wu {sum(nW):,}")

nr = len(order)

# ---- margins MEASURED from the text they must hold, in inches, not guessed as fractions --------
W = PS.mm(W_MM)
probe = plt.figure(figsize=(W, 5.0), dpi=300)
ct_names = [c.replace("_", " ") for c in order]
w_ct     = PS.widest(probe, ct_names, FS["cell type names"])
h_col    = max(PS.text_in(probe, c, FS["column labels"], rotation=90)[1]
               for c in HTAN_COLS + WU_COLS)
w_comp   = PS.text_in(probe, "Malignant\nepithelial", FS["compartment names"], rotation=90)[0]
h_title  = PS.text_in(probe, "Wu 2021 (GSE176078)", FS["reference titles"])[1]
CB_LABEL = "% of the state's nuclei\nassigned to that label"
w_cblab  = PS.text_in(probe, CB_LABEL, FS["colourbar label"], rotation=90)[0]
w_cbtick = PS.widest(probe, ["100"], FS["colourbar ticks"])
plt.close(probe)

PAD, BRACKET, GAP, GAP_MID, CB_BAR = 0.045, 0.055, 0.05, 0.26, 0.085
gutter = GAP + w_comp + GAP + BRACKET + GAP          # the label gutter INSIDE axH
left   = PAD + w_ct + 0.045
# RPAD keeps the ROTATED colourbar label off the canvas edge. It must be subtracted in the
# cax x below as well: adding it to `right` alone only narrows the matrix and leaves the bar,
# and therefore its label, exactly where it was.
RPAD   = PS.mm(1.8)
right  = PAD + w_cblab + 0.04 + w_cbtick + 0.05 + CB_BAR + 0.10 + RPAD
bottom = PAD + h_col + PS.mm(2.0)
top    = PAD + h_title + 0.045
nH_c, nW_c = len(HTAN_COLS), len(WU_COLS)
colw   = (W - left - right - gutter - GAP_MID) / (nH_c + nW_c)
mh     = colw * nr                                   # square cells
H      = bottom + mh + top

fig = plt.figure(figsize=(W, H), dpi=300)
xH  = left
axH = fig.add_axes([xH / W, bottom / H, (gutter + nH_c * colw) / W, mh / H])
xW  = xH + gutter + nH_c * colw + GAP_MID
axW = fig.add_axes([xW / W, bottom / H, (nW_c * colw) / W, mh / H])
cax = fig.add_axes([(W - PAD - RPAD - w_cblab - 0.04 - w_cbtick - 0.05 - CB_BAR) / W,
                    (bottom + mh * 0.58) / H, CB_BAR / W, (mh * 0.42) / H])

for ax, M, cols, title in ((axH, MH, HTAN_COLS, "HTAN WUSTL L4"),
                           (axW, MW, WU_COLS, "Wu 2021 (GSE176078)")):
    im = ax.imshow(M, cmap="magma_r", vmin=0, vmax=100, aspect="auto", interpolation="nearest")
    ng = len(cols)
    for x in np.arange(0.5, ng - 0.5, 1):
        ax.plot([x, x], [-0.5, nr - 0.5], color="white", lw=0.45, zorder=3)
    for yv in np.arange(0.5, nr - 0.5, 1):
        ax.plot([-0.5, ng - 0.5], [yv, yv], color="white", lw=0.45, zorder=3)
    ax.plot([-0.5, ng - 0.5, ng - 0.5, -0.5, -0.5], [-0.5, -0.5, nr - 0.5, nr - 0.5, -0.5],
            color=INK, lw=0.6, zorder=4, clip_on=False)
    ax.set_xticks(range(ng)); ax.set_xticklabels(cols, rotation=90, fontsize=FS["column labels"])
    ax.set_yticks(range(nr)); ax.set_yticklabels([])
    ax.tick_params(axis="x", length=1.5); ax.tick_params(axis="y", length=0)
    for s in ax.spines.values(): s.set_visible(False)
    # centred on the MATRIX, not on the axes: axH's axes rectangle also holds the left gutter,
    # so transAxes 0.5 would push HTAN's title into the compartment labels.
    fx = (gutter + nH_c * colw / 2) / (gutter + nH_c * colw) if ax is axH else 0.5
    ax.text(fx, 1.012, title, transform=ax.transAxes, ha="center", va="bottom",
            fontsize=FS["reference titles"], color=INK)
    LAST = im

axH.set_yticklabels(ct_names, fontsize=FS["cell type names"])
axH.tick_params(axis="y", length=0, pad=3)

i = 0
for comp, cts in BLOCKS:
    a, b = i - 0.42, i + len(cts) - 0.58
    axH.plot([-(GAP + BRACKET / 2) / colw - 0.5] * 2, [a, b], color=COMPARTMENT[COMPKEY[comp]],
             lw=3.0, solid_capstyle="butt", clip_on=False)
    axH.text(-(GAP + BRACKET + GAP + w_comp / 2) / colw - 0.5, (a + b) / 2, comp, rotation=90,
             ha="center", va="center", linespacing=1.05,
             fontsize=FS["compartment names"], color=COMPARTMENT[COMPKEY[comp]], clip_on=False)
    i += len(cts)
axH.set_xlim(-0.5 - gutter / colw, nH_c - 0.5)

cb = fig.colorbar(LAST, cax=cax)
cb.set_label(CB_LABEL, fontsize=FS["colourbar label"], linespacing=1.2, labelpad=4)
cb.ax.tick_params(labelsize=FS["colourbar ticks"], length=1.8); cb.outline.set_visible(False)

ok = PS.audit(fig, FS, "Figure S2b")
print(f"      {colw*PS.MM:.2f} mm per column "
      f"(needs > {1.15*FS['column labels']/72*PS.MM:.2f} mm for rotated {FS['column labels']:.0f} pt labels)")
PS.save(fig, f"{OUT}/S2b_reference_destination")
print(f"wrote {OUT}/S2b_reference_destination.png  floor {'OK' if ok else 'BREACHED'}")
for i, ct in enumerate(order):
    jh = int(np.nanargmax(MH[i])); jw = int(np.nanargmax(MW[i]))
    print(f"   {ct:26} HTAN {HTAN_COLS[jh]:20}{MH[i,jh]:5.0f}%   Wu {WU_COLS[jw]:18}{MW[i,jw]:5.0f}%")
