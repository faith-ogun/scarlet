"""Decisive test: which Leiden resolution reproduces the shipped 29 clusters?. Part of the SCARLET analysis code (02_integration_and_clustering). Paths are placeholders; see the repository README."""
import numpy as np, pandas as pd, anndata as ad, snapatac2 as snap
from collections import Counter

print("snapatac2", snap.__version__, flush=True)

H = pd.read_csv("/path/to/scarlet/build/snapatac2_io/harmony_matrix.csv",
                index_col=0)
print("harmony matrix:", H.shape, "cols:", list(H.columns[:3]), "...", flush=True)

shipped = pd.read_csv("/path/to/scarlet/build/snapatac2_io/snapatac2_clusters.csv",
                      index_col=0)
print("shipped clusters file cols:", list(shipped.columns), flush=True)
scol = shipped.columns[0]
ship = shipped[scol].astype(str)
sc = Counter(ship)
print("shipped: n_clusters =", len(sc), "| top5 sizes =",
      [n for _, n in sc.most_common(5)], flush=True)

adata = ad.AnnData(X=np.zeros((H.shape[0], 1), dtype=np.float32),
                   obs=pd.DataFrame(index=H.index))
adata.obsm["X_harmony"] = np.ascontiguousarray(H.values, dtype=np.float64)

print("building kNN (n_neighbors=20)...", flush=True)
snap.pp.knn(adata, use_rep="X_harmony", n_neighbors=20)

for res in (0.4, 1.8):
    snap.tl.leiden(adata, resolution=res, key_added=f"leiden_{res}")
    lab = adata.obs[f"leiden_{res}"].astype(str)
    c = Counter(lab)
    sizes = sorted(c.values(), reverse=True)
    print(f"\n=== resolution {res} ===", flush=True)
    print("  n_clusters =", len(c), flush=True)
    print("  top5 sizes =", sizes[:5], "| min =", sizes[-1], flush=True)
    # agreement with the shipped labelling
    common = adata.obs.index.intersection(ship.index)
    if len(common):
        from sklearn.metrics import adjusted_rand_score
        a = lab.loc[common].values
        b = ship.loc[common].values
        print("  ARI vs shipped =", round(adjusted_rand_score(b, a), 4),
              f"(n={len(common)})", flush=True)
