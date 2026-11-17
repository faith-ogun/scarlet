"""Reads crossed_track_test.tsv and answers one question: does asking AlphaGenome for the RIGHT. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv, gzip, sys
import numpy as np
from scipy.stats import spearmanr

O = "/path/to/scarlet/analysis/alphagenome/outputs"
EPI = ["Luminal","Luminal_TamR","Luminal_AR_high","Luminal_Proliferating","HER2_Luminal",
       "HER2_Epithelial","Basal_like_EMT","Normal_Epithelium_Mixed","Normal_Myoepithelial",
       "Basal_Myoepithelial"]
# queried lymphoid track -> the atlas state it is matched to
LYM = {"bcell":"B_cell", "cd4t":"CD4_T", "cd8t":"CD8_T", "nk":"NK", "treg":"Treg"}

pred, cols = {}, None
for r in csv.DictReader(open(f"{O}/crossed_track_test.tsv"), delimiter="\t"):
    cols = cols or [c for c in r if c.startswith("ag_")]
    pred[f"{r['chr']}:{r['start']}-{r['end']}"] = {c: float(r[c]) for c in cols}
print(f"  {len(pred):,} peaks predicted  ({len(pred)/627812*100:.0f}% of the atlas)\n")

with gzip.open(f"{O}/peak_activity_by_celltype_v3_CPM.tsv.gz","rt") as fh:
    rd = csv.reader(fh, delimiter="\t"); cts = next(rd)[1:]
    keys, M = [], []
    for row in rd:
        if row[0] in pred:
            keys.append(row[0]); M.append([float(x) for x in row[1:]])
M = np.array(M)
P = {c: np.array([pred[k][c] for k in keys]) for c in cols}

epi_i = [cts.index(c) for c in EPI]
lym_i = [cts.index(c) for c in LYM.values()]
epi_mean = M[:, epi_i].mean(1)
lym_mean = M[:, lym_i].mean(1)
# epithelial arm = mean of the two breast tracks, as the released artefact defines it
ag_epi = (P["ag_mcf7"] + P["ag_brepi"]) / 2
ag_lym = np.mean([P[f"ag_{k}"] for k in LYM], axis=0)

thr = np.median(M, axis=0); breadth = (M > thr).sum(1)
MID = (breadth >= 8) & (breadth <= 14)       # the stratum where the original run collapsed

def blk(title, strata):
    print(f"  {title}")
    print(f"    {'':<26}{'epithelial cells':>18}{'lymphoid cells':>18}")
    for lab, m in strata:
        a = spearmanr(ag_epi[m], epi_mean[m])[0]; b = spearmanr(ag_epi[m], lym_mean[m])[0]
        c = spearmanr(ag_lym[m], epi_mean[m])[0]; d = spearmanr(ag_lym[m], lym_mean[m])[0]
        print(f"    {lab+' / epithelial track':<26}{a:>18.3f}{b:>18.3f}")
        print(f"    {lab+' / lymphoid track':<26}{c:>18.3f}{d:>18.3f}")
        print(f"    {'':<26}{'  diagonal '+f'{a:.3f}':>18}{'  diagonal '+f'{d:.3f}':>18}")
        print()

blk("ALL PEAKS", [("all", np.ones(len(keys), bool))])
blk("MID-BREADTH (open in 8-14 of 23), where the original run collapsed", [("mid", MID)])

print("  per matched pair, mid-breadth: own track vs the breast track on the SAME cells")
print(f"    {'atlas state':<14}{'own track':>12}{'breast track':>14}{'gain':>9}")
for k, ct in LYM.items():
    y = M[MID, cts.index(ct)]
    own = spearmanr(P[f"ag_{k}"][MID], y)[0]
    brs = spearmanr(ag_epi[MID], y)[0]
    print(f"    {ct:<14}{own:>12.3f}{brs:>14.3f}{own-brs:>+9.3f}")
