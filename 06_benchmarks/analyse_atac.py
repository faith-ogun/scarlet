#!/usr/bin/env python3
"""Reads predicted_vs_measured_atac.tsv and the per-state CPM table and reports how well AlphaGenome's breast tracks predict measured accessibility, overall and by breadth. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv, gzip
import numpy as np
from scipy.stats import spearmanr

AG = "analysis/alphagenome/outputs/predicted_vs_measured_atac.tsv"
CPM = "analysis/alphagenome/outputs/peak_activity_by_celltype_v3_CPM.tsv.gz"

pred = {}
for r in csv.DictReader(open(AG), delimiter="\t"):
    pred[f"{r['chr']}:{r['start']}-{r['end']}"] = (float(r["ag_mcf7"]), float(r["ag_breastepi"]))
print(f"  {len(pred):,} predictions")

with gzip.open(CPM, "rt") as fh:
    rdr = csv.reader(fh, delimiter="\t")
    hdr = next(rdr)
    cts = hdr[1:]
    keys, M, P = [], [], []
    for row in rdr:
        p = pred.get(row[0])
        if p is None: continue
        keys.append(row[0]); M.append([float(x) for x in row[1:]]); P.append(p)
M = np.array(M); P = np.array(P)
print(f"  {len(keys):,} peaks matched across {len(cts)} cell types")
mcf7, bep = P[:, 0], P[:, 1]
mean2 = (mcf7 + bep) / 2
mean_ct = M.mean(1)
# breadth from the matrix itself: open = above that cell type's own median
thr = np.median(M, axis=0)
breadth = (M > thr).sum(1)

print("\n=== 1. DOES IT PREDICT WHERE BREAST CHROMATIN IS OPEN? ===")
print(f"  vs mean accessibility across all 23 cell types   rho {spearmanr(mean2, mean_ct)[0]:+.3f}")
print(f"  vs Luminal                                        rho {spearmanr(mean2, M[:, cts.index('Luminal')])[0]:+.3f}")
print(f"  vs Basal_Myoepithelial                            rho {spearmanr(mean2, M[:, cts.index('Basal_Myoepithelial')])[0]:+.3f}")

print("\n=== 2. CAN IT TELL THE CELL TYPES APART, OR ONLY REPORT THE MEAN? ===")
rs = sorted(((spearmanr(mean2, M[:, i])[0], c) for i, c in enumerate(cts)), reverse=True)
print(f"  best  {rs[0][1]:26s} {rs[0][0]:+.3f}")
print(f"  worst {rs[-1][1]:26s} {rs[-1][0]:+.3f}")
print(f"  spread across the 23: {rs[0][0]-rs[-1][0]:.3f}")
print(f"  MEAN of all 23 cell types:              {spearmanr(mean2, mean_ct)[0]:+.3f}")
print("  -> if the mean beats every individual type, the model is a bulk reporter")

print("\n=== 3. BY ACCESSIBILITY BREADTH ===")
print(f"  {'breadth':>9s} {'n':>8s} {'rho(pred, that peak mean)':>26s} {'median predicted':>18s}")
for lo, hi in [(0, 0), (1, 3), (4, 7), (8, 14), (15, 21), (22, 23)]:
    m = (breadth >= lo) & (breadth <= hi)
    if m.sum() < 200: continue
    lab = f"{lo}" if lo == hi else f"{lo}-{hi}"
    print(f"  {lab:>9s} {m.sum():8,} {spearmanr(mean2[m], mean_ct[m])[0]:+26.3f} "
          f"{float(np.median(mean2[m])):18.3f}")
print(f"\n  Spearman(predicted, breadth) rho {spearmanr(mean2, breadth)[0]:+.3f}")
print(f"  Spearman(measured mean, breadth) rho {spearmanr(mean_ct, breadth)[0]:+.3f}")

print("\n=== 4. THE LINEAGE CONTRAST, which is Figure 3's axis ===")
lum = M[:, cts.index("Luminal")]; bas = M[:, cts.index("Basal_Myoepithelial")]
dm = lum - bas
dp = mcf7 - bep       # MCF-7 is luminal-like; breast epithelium is the mixed reference
print(f"  measured  Luminal - Basal_Myoepithelial")
print(f"  predicted MCF-7 - breast epithelium")
print(f"  Spearman rho {spearmanr(dp, dm)[0]:+.3f}   (positive would mean the model")
print( "    recovers the luminal-versus-basal direction)")
