#!/usr/bin/env python3
"""Figure 5 step 2: match TF-MoDISco patterns ACROSS cell types, so anything can be compared. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import os
import numpy as np
import pandas as pd

ROOT = "/path/to/scarlet"
IN = f"{ROOT}/analysis/layer2b_grammar/outputs"
MIN_OVERLAP = 6
BG = np.array([0.27, 0.23, 0.23, 0.27])


def rc(p):
    return p[::-1, ::-1]


def best_sim(a, b):
    """Best mean-column Pearson over offsets and both orientations."""
    out = -1.0
    for m in (b, rc(b)):
        la, lb = len(a), len(m)
        for off in range(-(lb - MIN_OVERLAP), la - MIN_OVERLAP + 1):
            s0, e0 = max(0, off), min(la, off + lb)
            if e0 - s0 < MIN_OVERLAP:
                continue
            x = a[s0:e0].ravel()
            y = m[s0 - off:e0 - off].ravel()
            sx, sy = x.std(), y.std()
            if sx < 1e-9 or sy < 1e-9:
                continue
            r = float(((x - x.mean()) * (y - y.mean())).mean() / (sx * sy))
            if r > out:
                out = r
    return out


pat = pd.read_csv(f"{IN}/g1_patterns.csv")
z = np.load(f"{IN}/g1_pfms.npz")
# POSITIVE PATTERNS ONLY for the lexicon. A negative pattern is a sequence the model associates
# with LOWER accessibility, which is a different object and must not be matched against a positive
# one; they are counted separately and reported.
pat = pat[pat["sign"] == "pos_patterns"].reset_index(drop=True)
keys = pat["key"].tolist()
P = [z[k] / np.clip(z[k].sum(axis=1, keepdims=True), 1e-9, None) for k in keys]
n = len(P)
print(f"{n} positive patterns over {pat.cell_type.nunique()} cell types")

print("computing the similarity matrix")
S = np.eye(n)
for i in range(n):
    for j in range(i + 1, n):
        S[i, j] = S[j, i] = best_sim(P[i], P[j])
    if (i + 1) % 150 == 0:
        print(f"  {i+1}/{n}")

from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
D = np.clip(1.0 - S, 0, None); np.fill_diagonal(D, 0)
Z = linkage(squareform(D, checks=False), method="average")

print(f"\n{'threshold':>10}{'motifs':>9}{'singletons':>12}{'largest':>9}   what a cluster looks like")
for t in (0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90):
    lab = fcluster(Z, 1 - t, criterion="distance")
    sz = pd.Series(lab).value_counts()
    big = pat.loc[np.where(lab == sz.index[0])[0], "cell_type"].nunique()
    print(f"{t:>10.2f}{len(sz):>9}{int((sz == 1).sum()):>12}{int(sz.iloc[0]):>9}   "
          f"largest spans {big} cell types")

# THE WORKING THRESHOLD. 0.75 is where a cluster still spans most cell types without the largest
# one swallowing everything, and it is the conventional cut for PWM similarity.
T = 0.75
pat["motif"] = fcluster(Z, 1 - T, criterion="distance")
sz = pat.groupby("motif").agg(n_patterns=("key", "size"),
                              n_cell_types=("cell_type", "nunique"),
                              n_seqlets=("n_seqlets", "sum")).sort_values("n_cell_types",
                                                                          ascending=False)
pat.to_csv(f"{IN}/g2_pattern_to_motif.csv", index=False)
sz.to_csv(f"{IN}/g2_motifs.csv")
print(f"\nAT THRESHOLD {T}: {len(sz)} motifs from {n} patterns")
print(f"  found in all 22 cell types : {int((sz.n_cell_types == 22).sum())}")
print(f"  found in 1 cell type only  : {int((sz.n_cell_types == 1).sum())}")
print(f"  median cell types per motif: {sz.n_cell_types.median():.0f}")
print(f"\n  the ten most widely shared motifs")
print(f"  {'motif':>7}{'cell types':>12}{'patterns':>10}{'seqlets':>10}")
for m, r in sz.head(10).iterrows():
    print(f"  {m:>7}{int(r.n_cell_types):>12}{int(r.n_patterns):>10}{int(r.n_seqlets):>10,}")
print(f"\nwrote g2_pattern_to_motif.csv and g2_motifs.csv")
