#!/usr/bin/env python3
"""The producing script for Fig. 2e's 23 x 6 matrix, and for supplementary Table S9. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv, gzip, json, os, sys
import numpy as np
from scipy.stats import spearmanr

ROOT = "/path/to/scarlet"
OUT = f"{ROOT}/analysis/alphagenome/outputs"
AG = f"{OUT}/predicted_vs_measured_atac.tsv"
CPM = f"{OUT}/peak_activity_by_celltype_v3_CPM.tsv.gz"
BINS = [(0, 0), (1, 3), (4, 7), (8, 14), (15, 21), (22, 23)]
MIN_N = 200          # analyse_atac.py's floor, kept so the bins are the same bins
TOL = 1e-9

pred = {}
for r in csv.DictReader(open(AG), delimiter="\t"):
    pred[f"{r['chr']}:{r['start']}-{r['end']}"] = (float(r["ag_mcf7"]), float(r["ag_breastepi"]))

with gzip.open(CPM, "rt") as fh:
    rdr = csv.reader(fh, delimiter="\t")
    cts = next(rdr)[1:]
    M, P = [], []
    for row in rdr:
        p = pred.get(row[0])
        if p is None:
            continue
        M.append([float(x) for x in row[1:]]); P.append(p)
M = np.array(M); P = np.array(P)
mean2 = P.mean(1)                                   # the predicted value: mean of the two breast tracks
thr = np.median(M, axis=0)
breadth = (M > thr).sum(1)
print(f"  {len(pred):,} predictions, {M.shape[0]:,} peaks matched across {len(cts)} cell types")

overall = {c: spearmanr(mean2, M[:, i])[0] for i, c in enumerate(cts)}

labs, masks = [], []
for lo, hi in BINS:
    m = (breadth >= lo) & (breadth <= hi)
    if m.sum() < MIN_N:
        print(f"  bin {lo}-{hi} dropped, only {m.sum()} peaks"); continue
    labs.append(f"{lo}" if lo == hi else f"{lo}-{hi}"); masks.append(m)

# rows ordered by mean agreement ACROSS THE SIX BINS, best first, which is the order the released
# JSON carries. Not the overall rho: the two differ, because the bins hold very unequal peak counts
# and the overall figure is dominated by the broad bins. Checked against the artefact below.
rows = {c: [spearmanr(mean2[m], M[m, cts.index(c)])[0] for m in masks] for c in cts}
order = sorted(cts, key=lambda c: -float(np.mean(rows[c])))
Z = [rows[c] for c in order]
built = {"cts": order, "bins": labs, "Z": Z}

# ---- verify against the released artefact before writing anything ---------------------------
rel = json.load(open(f"{OUT}/panelG_matrix.json"))
same = rel["cts"] == order and rel["bins"] == labs
dmax = float(np.abs(np.array(rel["Z"]) - np.array(Z)).max()) if same else float("nan")
print(f"  released JSON: cell-type order and bins match: {same}")
print(f"  largest absolute difference over the {len(order)}x{len(labs)} cells: {dmax:.3e}")
if not same or dmax > TOL:
    sys.exit("  REFUSING TO WRITE: this does not reproduce the released matrix")

json.dump(built, open(f"{OUT}/panelG_matrix.json", "w"))

# ---- supplementary Table S9: the matrix with its per-bin peak counts -------------------------
contact = json.load(open(f"{OUT}/panelG_contact.json"))
with open(f"{OUT}/TableS9_alphagenome_vs_atlas.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["# Table S9a. AlphaGenome predicted accessibility against measured, Spearman rho,"
                " by cell type and accessibility breadth bin. Breadth recomputed from the CPM matrix."])
    w.writerow(["cell_type", "overall_rho"] + [f"breadth_{l}" for l in labs])
    w.writerow(["peaks_in_bin", M.shape[0]] + [int(m.sum()) for m in masks])
    for c, row in zip(order, Z):
        w.writerow([c, f"{overall[c]:.4f}"] + [f"{v:.4f}" for v in row])
    w.writerow([])
    w.writerow(["# Table S9b. AlphaGenome predicted contact against measured, by genomic distance,"
                " with the reproducibility ceiling of the three measured arms in the same bin."])
    w.writerow(["distance_kb", "n_links", "alphagenome_rho", "reproducibility_ceiling",
                "fraction_of_ceiling"])
    for b, n, ag, cl in zip(contact["bins"], contact["n"], contact["ag"], contact["ceiling"]):
        w.writerow([b, n, f"{ag:.4f}", f"{cl:.4f}", f"{ag/cl:.4f}"])
print(f"  wrote {OUT}/TableS9_alphagenome_vs_atlas.tsv")

print("\n  what the matrix says, read across the breadth bins:")
colmean = np.array(Z).mean(0)
for l, m, v in zip(labs, masks, colmean):
    print(f"    breadth {l:>5s}  {int(m.sum()):7,} peaks   mean rho across the 23 cell types {v:+.3f}")
spread = [max(col) - min(col) for col in zip(*Z)]
print(f"  spread across cell types within a bin, widest {max(spread):.3f}, narrowest {min(spread):.3f}")
