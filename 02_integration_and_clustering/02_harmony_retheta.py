#!/usr/bin/env python3
"""Arm 1 of the re-integration test: re-run Harmony on the atlas IterativeLSI at STRONGER settings and see. Part of the SCARLET analysis code (02_integration_and_clustering). Paths are placeholders; see the repository README."""
import sys, numpy as np, pandas as pd
import harmonypy as hm

ROOT="/path/to/scarlet"; OUT=f"{ROOT}/reintegration/outputs"
which = sys.argv[1] if len(sys.argv)>1 else "full"
LSI=f"{OUT}/iterativeLSI_{which}.csv"
SMETA=f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"

L=pd.read_csv(LSI,index_col=0); bc=L.index.to_numpy(); X=L.values.astype(np.float64)
print(f"loaded {LSI}: {X.shape[0]:,} cells x {X.shape[1]} dims")
meta=pd.read_csv(SMETA).set_index("Sample")
sample=[b.split("#",1)[0] for b in bc]
md=pd.DataFrame({"Dataset":[meta["Dataset"].get(s,"NA") for s in sample],
                 "Platform":[meta["Platform"].get(s,"NA") for s in sample]}, index=bc)

for theta in [2,4,8]:
    print(f"\n=== Harmony theta={theta} (Dataset+Platform), max_iter=20 ===")
    ho=hm.run_harmony(X, md, ["Dataset","Platform"],
                      theta=[theta,theta], max_iter_harmony=20)
    Z=np.asarray(ho.Z_corr).T                       # -> cells x dims
    pd.DataFrame(Z, index=bc).to_csv(f"{OUT}/embed_harmony_theta{theta}.csv")
    print(f"  wrote embed_harmony_theta{theta}.csv  {Z.shape[0]:,} x {Z.shape[1]}")
print("\nDONE — now score each with: python reintegration/scripts/05_measure_integration.py <embed.csv> harmony_theta<N>")
