#!/usr/bin/env python3
"""Fig. S1d recomputed on the final labels: same-cohort neighbour fraction per compartment. Part of the SCARLET analysis code (02_integration_and_clustering). Paths are placeholders; see the repository README."""
import os, sys
import numpy as np, pandas as pd
from sklearn.neighbors import NearestNeighbors

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
EMB = f"{ROOT}/reintegration/outputs/full_harmony_t2.csv"
ANN = f"{ROOT}/build/annotation_rna/outputs/cell_annotations.csv"
SMETA = f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"
OUT = f"{ROOT}/analysis/_shared/outputs/integration_mixing_by_compartment_v3.csv"

MALIG = {"Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR", "Basal_like_EMT",
         "HER2_Epithelial", "HER2_Luminal"}
NORMEPI = {"Normal_Myoepithelial", "Normal_Epithelium_Mixed", "Basal_Myoepithelial"}
STROMAL = {"Stromal_CAF", "Endothelial"}
IMMUNE = {"B_cell", "CD4_T", "CD8_T", "Cycling_T", "DC", "Macrophage", "Mast", "Monocyte", "NK",
          "Plasma", "Treg"}
EXPECT = {"malignant": 199452, "normal_epi": 119918, "stromal": 72170, "immune": 119963}
PAIRS = [("immune", "HTAN_WUSTL", "Regner2025"), ("stromal", "Regner2025", "HTAN_WUSTL"),
         ("normal_epi", "BhatNakshatri_2024", "Regner2025"), ("malignant", "HTAN_WUSTL", "Regner2025")]
N_SIDE, K, SEED = 4000, 60, 0


def compartment(c):
    return ("malignant" if c in MALIG else "normal_epi" if c in NORMEPI else
            "stromal" if c in STROMAL else "immune" if c in IMMUNE else None)


def ilisi(codes, idx, k):
    nc = codes.max() + 1
    return np.array([1 / np.sum((np.bincount(codes[row], minlength=nc) / k) ** 2) for row in idx])


X = pd.read_csv(EMB, index_col=0)
if X.shape != (511503, 30):
    sys.exit(f"  expected the 511,503 x 30 analysis-set embedding, got {X.shape}")
ct = pd.read_csv(ANN, usecols=["cell", "celltype_v3"]).set_index("cell")["celltype_v3"].reindex(X.index)
smeta = pd.read_csv(SMETA)[["Sample", "Dataset"]].drop_duplicates().set_index("Sample")["Dataset"]
ds = pd.Index(X.index).str.split("#").str[0].map(smeta).to_numpy()
cp = ct.map(compartment).to_numpy()
if pd.isna(ct).any() or pd.isna(ds).any() or pd.isna(cp).any():
    sys.exit(f"  unjoined nuclei: label {int(pd.isna(ct).sum())}, cohort {int(pd.isna(ds).sum())}, "
             f"compartment {int(pd.isna(cp).sum())}")
got = pd.Series(cp).value_counts().to_dict()
if got != EXPECT:
    sys.exit(f"  REFUSING TO WRITE: compartments {got} differ from Fig. 1e {EXPECT}")

E = X.to_numpy(dtype=np.float32)
rng = np.random.default_rng(SEED)
rows = []
for comp, d1, d2 in PAIRS:
    i1 = np.where((cp == comp) & (ds == d1))[0]
    i2 = np.where((cp == comp) & (ds == d2))[0]
    n = min(len(i1), len(i2), N_SIDE)
    sel = np.concatenate([rng.choice(i1, n, replace=False), rng.choice(i2, n, replace=False)])
    y = np.array([0] * n + [1] * n)
    j = NearestNeighbors(n_neighbors=K + 1).fit(E[sel]).kneighbors(E[sel], return_distance=False)[:, 1:]
    same = float(np.mean(y[j] == y[:, None]))
    rows.append({"compartment": comp, "d1": d1, "d2": d2, "iLISI": round(float(np.median(ilisi(y, j, K))), 2),
                 "same_frac": round(same, 3), "n_side": n, "n_d1": len(i1), "n_d2": len(i2)})
    print(f"  {comp:11s} {d1:18s} vs {d2:12s}  same-cohort fraction {same:.3f}  (n = {n:,} per side)")

pd.DataFrame(rows).to_csv(OUT, index=False)
print(f"  wrote {OUT}")
