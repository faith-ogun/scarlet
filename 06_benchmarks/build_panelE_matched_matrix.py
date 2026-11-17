#!/usr/bin/env python3
"""The producing script for the rebuilt Fig. 2e heatmap: each cell state scored against its OWN track. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv, gzip, json, sys
import numpy as np
from scipy.stats import spearmanr

ROOT = "/path/to/scarlet"
OUT = f"{ROOT}/analysis/alphagenome/outputs"
BINS = [(0, 0), (1, 3), (4, 7), (8, 14), (15, 21), (22, 23)]
MIN_N = 200
TOL = 1e-9
EPI = ["Luminal", "Luminal_TamR", "Luminal_AR_high", "Luminal_Proliferating", "HER2_Luminal",
       "HER2_Epithelial", "Basal_like_EMT", "Normal_Epithelium_Mixed", "Normal_Myoepithelial",
       "Basal_Myoepithelial"]
LYM = {"B_cell": "ag_bcell", "CD4_T": "ag_cd4t", "CD8_T": "ag_cd8t", "NK": "ag_nk", "Treg": "ag_treg"}

pred = {}
for r in csv.DictReader(open(f"{OUT}/crossed_track_test.tsv"), delimiter="\t"):
    pred[f"{r['chr']}:{r['start']}-{r['end']}"] = r
with gzip.open(f"{OUT}/peak_activity_by_celltype_v3_CPM.tsv.gz", "rt") as fh:
    rdr = csv.reader(fh, delimiter="\t")
    cts = next(rdr)[1:]
    M, rows = [], []
    for row in rdr:
        p = pred.get(row[0])
        if p is None:
            continue
        M.append([float(x) for x in row[1:]]); rows.append(p)
M = np.array(M)
if M.shape[0] != 627812:
    sys.exit(f"  expected 627,812 matched peaks, got {M.shape[0]:,}")
col = lambda k: np.array([float(r[k]) for r in rows])
# the breast track is read from the file the released matrix was built from, at full precision;
# crossed_track_test.tsv rounds to five decimals, which moves rho in the fifth place
full = {}
for r in csv.DictReader(open(f"{OUT}/predicted_vs_measured_atac.tsv"), delimiter="\t"):
    full[f"{r['chr']}:{r['start']}-{r['end']}"] = (float(r["ag_mcf7"]) + float(r["ag_breastepi"])) / 2
breast = np.array([full[f"{r['chr']}:{r['start']}-{r['end']}"] for r in rows])
track = {c: breast for c in EPI}
track.update({c: col(k) for c, k in LYM.items()})

breadth = (M > np.median(M, axis=0)).sum(1)
labs, masks = [], []
for lo, hi in BINS:
    m = (breadth >= lo) & (breadth <= hi)
    if m.sum() >= MIN_N:
        labs.append(f"{lo}" if lo == hi else f"{lo}-{hi}"); masks.append(m)

def by_bin(pv, i):
    return [float(spearmanr(pv[m], M[m, i])[0]) for m in masks]

Z, overall, breast_on_lym = {}, {}, {}
for c in cts:
    i = cts.index(c)
    if c in track:
        Z[c] = by_bin(track[c], i)
        overall[c] = float(spearmanr(track[c], M[:, i])[0])
    else:
        Z[c] = [None] * len(labs)
    if c in LYM:
        breast_on_lym[c] = (float(spearmanr(breast, M[:, i])[0]), by_bin(breast, i))

# ---- the 10 epithelial columns must reproduce the released matrix ----------------------------
rel = json.load(open(f"{OUT}/panelG_matrix.json"))
if rel["bins"] != labs:
    sys.exit(f"  REFUSING TO WRITE: bins {labs} differ from the released {rel['bins']}")
dmax = max(abs(a - b) for c in EPI for a, b in zip(Z[c], rel["Z"][rel["cts"].index(c)]))
print(f"  epithelial columns against the released panelG_matrix.json: largest |diff| {dmax:.2e}")
if dmax > TOL:
    sys.exit("  REFUSING TO WRITE: the breast-track columns do not reproduce the released matrix")

json.dump({"cts": cts, "bins": labs, "Z": Z, "overall": overall,
           "untestable": [c for c in cts if c not in track],
           "rule": "epithelial states on the mean of the two breast ATAC tracks; B_cell, CD4_T, "
                   "CD8_T, NK and Treg on their own lymphoid track; other states have no matched track"},
          open(f"{OUT}/panelE_matched_matrix.json", "w"), indent=1)

with open(f"{OUT}/TableSM16_matched_track.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["state", "track", "overall_rho"] + [f"breadth_{l}" for l in labs] +
                ["overall_rho_breast_track", "breadth_8-14_rho_breast_track"])
    w.writerow(["peaks_in_bin", "", M.shape[0]] + [int(m.sum()) for m in masks] + ["", ""])
    for c in cts:
        if c not in track:
            w.writerow([c, "no matched track"] + [""] * (len(labs) + 3)); continue
        extra = ["", ""]
        if c in breast_on_lym:
            b_all, b_bins = breast_on_lym[c]
            extra = [f"{b_all:.3f}", f"{b_bins[labs.index('8-14')]:.3f}"]
        w.writerow([c, "breast (mean of MCF-7 and breast epithelium)" if c in EPI else LYM[c][3:],
                    f"{overall[c]:.3f}"] + [f"{v:.3f}" for v in Z[c]] + extra)

mid = labs.index("8-14")
print(f"  bins {labs}")
for c in EPI + list(LYM):
    s = f"  {c:24s} overall {overall[c]:+.3f}   8-14 {Z[c][mid]:+.3f}"
    if c in breast_on_lym:
        s += f"   (breast track: overall {breast_on_lym[c][0]:+.3f}, 8-14 {breast_on_lym[c][1][mid]:+.3f})"
    print(s)
print(f"  no matched track: {', '.join(c for c in cts if c not in track)}")
