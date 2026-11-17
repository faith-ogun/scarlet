#!/usr/bin/env python3
"""Full-atlas rigorous re-integration verdict: freshly-regenerated IterativeLSI (511K, all 6 datasets) ->. Part of the SCARLET analysis code (02_integration_and_clustering). Paths are placeholders; see the repository README."""
import numpy as np, pandas as pd, harmonypy as hm
from sklearn.neighbors import NearestNeighbors
O="/path/to/scarlet/reintegration/outputs"
L=pd.read_csv(f"{O}/full_iterativeLSI.csv",index_col=0)
M=pd.read_csv(f"{O}/full_cellmeta.csv",index_col=0).reindex(L.index)
bc=L.index.to_numpy(); Xlsi=L.values.astype(np.float64)
ds=M["Dataset"].to_numpy(); ct=M["CellType"].astype(str).to_numpy()
print(f"{len(bc):,} cells; datasets: {dict(pd.Series(ds).value_counts())}")
MALIG={"Luminal","Luminal_Proliferating","Luminal_AR_high","Luminal_TamR","Basal_like_EMT","HER2_Epithelial","HER2_Luminal"}
NORMEPI={"Normal_Myoepithelial","Normal_Epithelium_Mixed","Basal_Myoepithelial"}
IMMUNE={"Immune_Mixed","Immune_Proliferating"}; STROMAL={"Stromal_CAF","Endothelial"}
def comp(c): return ("malignant" if c in MALIG else "normal_epi" if c in NORMEPI else
                     "immune" if c in IMMUNE else "stromal" if c in STROMAL else "other")
cp=np.array([comp(c) for c in ct]); rng=np.random.default_rng(0)
def ivals(codes,idx,k):
    nc=codes.max()+1; nb=codes[idx]
    return np.array([1/np.sum((np.bincount(nb[i],minlength=nc)/k)**2) for i in range(len(idx))])
def score(X,tag):
    q=rng.choice(len(X),min(40000,len(X)),replace=False); Xq=X[q]
    idx=NearestNeighbors(n_neighbors=91).fit(Xq).kneighbors(Xq,return_distance=False)[:,1:]
    gi=np.median(ivals(pd.factorize(ds[q])[0],idx,90))
    print(f"\n----- {tag} -----  global iLISI={gi:.2f} (max {len(np.unique(ds))})")
    def pair(cpn,d1,d2,cap=4000,k=60):
        i1=np.where((cp==cpn)&(ds==d1))[0]; i2=np.where((cp==cpn)&(ds==d2))[0]; n=min(len(i1),len(i2),cap)
        if n<200: print(f"    {cpn:11}{d1} vs {d2}: too few"); return
        sel=np.concatenate([rng.choice(i1,n,replace=False),rng.choice(i2,n,replace=False)])
        j=NearestNeighbors(n_neighbors=k+1).fit(X[sel]).kneighbors(X[sel],return_distance=False)[:,1:]
        y=np.array([0]*n+[1]*n)
        print(f"    {cpn:11}{d1} vs {d2}: pairwise iLISI={np.median(ivals(y,j,k)):.2f}  same-frac={np.mean(y[j]==y[:,None]):.3f} (n={n}/side)")
    pair("immune","HTAN_WUSTL","Regner2025"); pair("stromal","Regner2025","HTAN_WUSTL")
    pair("normal_epi","BhatNakshatri_2024","Regner2025"); pair("normal_epi","BhatNakshatri_2024","ENCODE_2021")
    pair("malignant","HTAN_WUSTL","Regner2025")
    return gi
res={"raw_freshLSI":score(Xlsi,"RAW fresh IterativeLSI (uncorrected floor)")}
for th in [2,4,8]:
    ho=hm.run_harmony(Xlsi, M[["Dataset","Platform"]], ["Dataset","Platform"], theta=[th,th], max_iter_harmony=20)
    Z=np.asarray(ho.Z_corr); Z=Z if Z.shape[0]==len(bc) else Z.T
    pd.DataFrame(Z,index=bc).to_csv(f"{O}/full_harmony_t{th}.csv")
    res[f"harmony_t{th}"]=score(Z,f"Harmony theta={th} (on fresh LSI)")
print("\n==== SUMMARY global iLISI (max 6) ===="); [print(f"  {k:16}{v:.2f}") for k,v in res.items()]
pd.DataFrame(list(res.items()),columns=["embedding","global_iLISI"]).to_csv(f"{O}/full_summary.csv",index=False)
