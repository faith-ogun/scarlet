#!/usr/bin/env python3
"""Builds panels of Figure S2 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, sys, collections
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scarlet_palette import COMPARTMENT, INK, GRAY
import printsize as PS

mpl.rcParams.update(PS.RC)

# every point size on the page, in one place, all at or above our floor
FS = {"cell type names": 7.0, "reference tags": 7.0, "x tick numbers": 7.0,
      "x axis label": 8.0, "legend": 7.0, "compartment names": 7.0}
W_MM = float(os.environ.get("S2A_WIDTH_MM", PS.FULL_MM))
ROW_IN = 0.225                       # two stacked bars plus their two 7 pt tags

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

# (compartment, lineage) for each chromatin state
STATE = {
 "Luminal":("epi","malignant"),"Luminal_TamR":("epi","malignant"),
 "Luminal_AR_high":("epi","malignant"),"Luminal_Proliferating":("epi","malignant"),
 "HER2_Luminal":("epi","malignant"),"HER2_Epithelial":("epi","malignant"),
 "Basal_like_EMT":("epi","malignant"),
 "Normal_Epithelium_Mixed":("epi","normal_epi"),"Normal_Myoepithelial":("epi","normal_epi"),
 "Basal_Myoepithelial":("epi","normal_epi"),
 "CD4_T":("imm","tnk"),"CD8_T":("imm","tnk"),"Treg":("imm","tnk"),"Cycling_T":("imm","tnk"),
 "NK":("imm","tnk"),"B_cell":("imm","b"),"Plasma":("imm","plasma"),
 "Macrophage":("imm","myeloid"),"Monocyte":("imm","myeloid"),"DC":("imm","myeloid"),
 "Mast":("imm","mast"),
 "Stromal_CAF":("str","fibroblast"),"Endothelial":("str","endothelial"),
}
HTAN = {"Tumor":("epi","malignant"),"Luminal mature":("epi","normal_epi"),
 "Luminal progenitor":("epi","normal_epi"),"Basal progenitor":("epi","normal_epi"),
 "T-cells":("imm","tnk"),"B-cells":("imm","b"),"Plasma":("imm","plasma"),
 "Macrophages":("imm","myeloid"),"DC":("imm","myeloid"),"Mast":("imm","mast"),
 "Fibroblasts":("str","fibroblast"),"Pericytes":("str","pericyte"),
 "Endothelial":("str","endothelial")}
WU = {"Cancer Epithelial":("epi","malignant"),"Normal Epithelial":("epi","normal_epi"),
 "T-cells":("imm","tnk"),"B-cells":("imm","b"),"Plasmablasts":("imm","plasma"),
 "Myeloid":("imm","myeloid"),"CAFs":("str","fibroblast"),"PVL":("str","pericyte"),
 "Endothelial":("str","endothelial")}

def grade(state, label, vocab):
    v = vocab.get(label)
    if v is None: return 2
    sc, sl = STATE[state]
    if v[0] != sc: return 2                       # different compartment
    return 0 if v[1] == sl else 1                 # lineage match, else same compartment

ct_of = {x["cell"]: x["celltype_v3"]
         for x in csv.DictReader(open(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"))}

def tally(fn, field, vocab):
    t = collections.defaultdict(lambda: np.zeros(3))
    for x in csv.DictReader(open(fn)):
        c = ct_of.get(x["cell"])
        if c: t[c][grade(c, x[field], vocab)] += 1
    return {k: v / v.sum() * 100 for k, v in t.items()}, {k: int(v.sum()) for k, v in t.items()}

TH, nH = tally(f"{B}/pred_HTAN_v2rna.csv", "predGroup_HTAN", HTAN)
TW, _  = tally(f"{B}/pred_WuMaj_v2rna.csv", "predGroup_WuMaj", WU)

COLS = ["#1A2744", "#7E93B8", "#E3E7ED"]
NAMES = ["lineage match", "same compartment,\nwrong branch", "different\ncompartment"]

nr = len(order); h = 0.36

# ---- margins MEASURED from the text they must hold, in inches, not guessed as fractions --------
W = PS.mm(W_MM)
probe = plt.figure(figsize=(W, 6.0), dpi=300)
ct_names = [c.replace("_", " ") for c in order]
w_ct     = PS.widest(probe, ct_names, FS["cell type names"])
w_tag    = PS.widest(probe, ["HTAN", "reference"], FS["reference tags"])
w_comp   = PS.text_in(probe, "Malignant\nepithelial", FS["compartment names"], rotation=90)[0]
h_xtick  = PS.text_in(probe, "100", FS["x tick numbers"])[1]
h_xlab   = PS.text_in(probe, "nuclei (%)", FS["x axis label"])[1]
h_leg    = PS.text_in(probe, "same compartment,\nwrong branch", FS["legend"])[1]
plt.close(probe)

PAD, BRACKET, GAP = 0.045, 0.055, 0.05
left   = PAD + w_ct + 0.045
right  = PAD + w_tag + 0.035
bottom = PAD + h_xlab + PS.mm(1.6) + h_xtick + PS.mm(1.4)
top    = PAD + h_leg + PS.mm(2.4)
neg_in = GAP + w_comp + GAP + BRACKET + GAP          # the label gutter INSIDE the axes
axw    = W - left - right
barw   = axw - neg_in                                 # inches the 0-100 range actually gets
UPI    = 100.0 / barw                                 # data units per inch, so the gutter scales
axh    = ROW_IN * nr
H      = bottom + axh + top

fig = plt.figure(figsize=(W, H), dpi=300)
ax = fig.add_axes([left / W, bottom / H, axw / W, axh / H])
for i, ct in enumerate(order):
    for off, T in ((+h/2 + 0.02, TH), (-h/2 - 0.02, TW)):
        left = 0.0
        for k in range(3):
            w = T[ct][k]
            ax.barh(i + off, w, left=left, height=h, color=COLS[k], edgecolor="white", lw=0.4)
            left += w
ax.set_xlim(0, 100); ax.set_ylim(nr - 0.45, -0.55)
ax.set_yticks(range(nr)); ax.set_yticklabels(ct_names, fontsize=FS["cell type names"])
ax.tick_params(axis="y", length=0, pad=3)
ax.set_xlabel("nuclei (%)", fontsize=FS["x axis label"], labelpad=2)
ax.tick_params(axis="x", labelsize=FS["x tick numbers"], length=2)
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
TAGX = 100 + 0.03 * UPI
for i in range(nr):
    ax.text(TAGX, i + h/2 + 0.02, "HTAN", va="center", fontsize=FS["reference tags"], color=GRAY)
    ax.text(TAGX, i - h/2 - 0.02, "Wu",   va="center", fontsize=FS["reference tags"], color=GRAY)
ax.text(TAGX, -1.05, "reference", va="center", fontsize=FS["reference tags"], color=INK)

i = 0
for comp, cts in BLOCKS:
    a, b = i - 0.48, i + len(cts) - 0.52
    ax.plot([-(GAP + BRACKET / 2) * UPI] * 2, [a, b], color=COMPARTMENT[COMPKEY[comp]], lw=3.0,
            solid_capstyle="butt", clip_on=False)
    ax.text(-(GAP + BRACKET + GAP + w_comp / 2) * UPI, (a + b) / 2, comp, rotation=90,
            ha="center", va="center", linespacing=1.05,
            fontsize=FS["compartment names"], color=COMPARTMENT[COMPKEY[comp]], clip_on=False)
    i += len(cts)
ax.set_xlim(-neg_in * UPI, 100)

hs = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="none") for c in COLS]
ax.legend(hs, NAMES, fontsize=FS["legend"], frameon=False, ncol=3, loc="lower center",
          bbox_to_anchor=(0.5, 1.005), handlelength=1.1, columnspacing=1.6, handletextpad=0.5)

ok = PS.audit(fig, FS, "Figure S2a")
PS.save(fig, f"{OUT}/S2a_transfer_agreement")
print(f"wrote {OUT}/S2a_transfer_agreement.png  floor {'OK' if ok else 'BREACHED'}\n")
print(f"{'state':26}{'n':>8}   {'HTAN lineage/comp/diff':>26}   {'Wu lineage/comp/diff':>24}")
for ct in order:
    a, b = TH[ct], TW[ct]
    print(f"{ct:26}{nH[ct]:>8,}   {a[0]:7.0f}{a[1]:7.0f}{a[2]:7.0f}   {b[0]:7.0f}{b[1]:7.0f}{b[2]:7.0f}")
