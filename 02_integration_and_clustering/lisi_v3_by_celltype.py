#!/usr/bin/env python3
"""ILISI per cell type, on the CURRENT v3 atlas, against each cell type's own ceiling. Part of the SCARLET analysis code (02_integration_and_clustering). Paths are placeholders; see the repository README."""
import os, sys
import numpy as np, pandas as pd
from sklearn.neighbors import NearestNeighbors

ROOT  = os.environ.get("SCARLET_ROOT", "/path/to/project/scarlet")
EMB   = f"{ROOT}/reintegration/outputs/full_harmony_t2.csv"
ANN   = f"{ROOT}/build/annotation_rna/outputs/cell_annotations.csv"
SMETA = f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"
OUT   = f"{ROOT}/analysis/_shared/outputs"

K      = 90        # same neighbourhood size as compute_lisi.py, so the runs are comparable
NSUB   = 80_000    # dataset-stratified query subsample
SEED   = 0
DROP   = "Low_Quality_Doublet"


def lisi(query, ref, labels, k):
    """Inverse Simpson index of label frequencies among the k nearest neighbours."""
    nn = NearestNeighbors(n_neighbors=k, algorithm="auto", n_jobs=-1).fit(ref)
    _, idx = nn.kneighbors(query)
    codes, _ = pd.factorize(labels)
    nl = codes.max() + 1
    out = np.empty(len(idx))
    for i, row in enumerate(idx):
        counts = np.bincount(codes[row], minlength=nl).astype(float)
        p = counts / counts.sum()
        out[i] = 1.0 / np.sum(p ** 2)
    return out


def ceiling(labels):
    f = np.unique(labels, return_counts=True)[1] / len(labels)
    return 1.0 / np.sum(f ** 2)


print("loading the 511k embedding ...")
X = pd.read_csv(EMB, index_col=0)
print(f"  {X.shape[0]:,} cells x {X.shape[1]} dims")

ann = pd.read_csv(ANN, usecols=["cell", "celltype_v3"]).set_index("cell")
ct = ann["celltype_v3"].reindex(X.index)
missing = int(ct.isna().sum())
print(f"  labels joined; {missing:,} cells with no v3 label")
if missing:
    X, ct = X[~ct.isna()], ct[~ct.isna()]

smeta = pd.read_csv(SMETA)[["Sample", "Dataset"]].drop_duplicates().set_index("Sample")["Dataset"]
samp = pd.Index(X.index).str.split("#").str[0]
ds = pd.Series(samp.map(smeta).to_numpy(), index=X.index)
nod = int(ds.isna().sum())
if nod:
    print(f"  WARNING {nod:,} cells whose sample is not in per_sample_metadata; dropped")
    keep = ~ds.isna(); X, ct, ds = X[keep], ct[keep], ds[keep]

keep = ct != DROP
print(f"  dropping {int((~keep).sum()):,} {DROP} cells")
X, ct, ds = X[keep], ct[keep], ds[keep]
Xv, ctv, dsv = X.to_numpy(np.float32), ct.to_numpy(), ds.to_numpy()
print(f"  final: {len(Xv):,} cells, {len(np.unique(ctv))} cell types, {len(np.unique(dsv))} datasets")

rng = np.random.default_rng(SEED)
per = max(1, NSUB // len(np.unique(dsv)))
qi = np.concatenate([rng.choice(np.flatnonzero(dsv == d),
                                size=min(per, int((dsv == d).sum())), replace=False)
                     for d in np.unique(dsv)])
print(f"computing iLISI on {len(qi):,} dataset-stratified query cells (k={K}) ...")
il = lisi(Xv[qi], Xv, dsv, K)

glob = ceiling(dsv)
print(f"\nGLOBAL   median iLISI {np.median(il):.3f}   ceiling {glob:.3f}   "
      f"{100*np.median(il)/glob:.1f}% of ceiling")

rows = []
ctq = ctv[qi]
for c in np.unique(ctq):
    m = ctq == c
    if m.sum() < 50:
        continue
    dsc = dsv[ctv == c]
    cl = ceiling(dsc)
    obs = float(np.median(il[m]))
    rows.append(dict(celltype=c, n_cells=int((ctv == c).sum()), n_query=int(m.sum()),
                     n_datasets=int(len(np.unique(dsc))), ceiling=round(cl, 3),
                     median_iLISI=round(obs, 3), pct_of_ceiling=round(100 * obs / cl, 1)))
tab = pd.DataFrame(rows).sort_values("n_datasets", ascending=False)
p = f"{OUT}/integration_lisi_v3_by_celltype.csv"
tab.to_csv(p, index=False)

print("\nper cell type, sorted by how many datasets contribute:")
print(tab.to_string(index=False))
print(f"\nwrote {p}")

hi = tab[tab.n_datasets >= tab.n_datasets.max() - 1]
lo = tab[tab.n_datasets <= 4]
if len(hi) and len(lo):
    print(f"\nTHE DIAGNOSTIC")
    print(f"  many-dataset types (n>={tab.n_datasets.max()-1}): mean {hi.pct_of_ceiling.mean():.1f}% of ceiling")
    print(f"  few-dataset  types (n<=4):                mean {lo.pct_of_ceiling.mean():.1f}% of ceiling")
    print("  Composition explanation predicts the FIRST number is higher.")
    print("  If it is lower, the residual is under-correction, not composition.")
