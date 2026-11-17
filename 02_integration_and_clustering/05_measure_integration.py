#!/usr/bin/env python3
"""Re-integration verdict tool — measures batch mixing on ANY embedding, so we can compare the current. Part of the SCARLET analysis code (02_integration_and_clustering). Paths are placeholders; see the repository README."""
import sys, gzip, os, numpy as np, pandas as pd
from sklearn.neighbors import NearestNeighbors

ROOT   = "/path/to/scarlet"
CACHE  = f"{ROOT}/reintegration/outputs/cell_labels.csv.gz"
SMETA  = f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"
SNAP   = f"{ROOT}/build/snapatac2_io/snapatac2_clusters.csv"
COORDS = f"{ROOT}/analysis/layer1_accessibility/figures/umap_coords_celltype.csv"

MALIG={"Luminal","Luminal_Proliferating","Luminal_AR_high","Luminal_TamR","Basal_like_EMT","HER2_Epithelial","HER2_Luminal"}
NORMEPI={"Normal_Myoepithelial","Normal_Epithelium_Mixed","Basal_Myoepithelial"}
IMMUNE={"Immune_Mixed","Immune_Proliferating"}; STROMAL={"Stromal_CAF","Endothelial"}
def compartment(c): return ("malignant" if c in MALIG else "normal_epi" if c in NORMEPI else
                            "immune" if c in IMMUNE else "stromal" if c in STROMAL else "other")

def build_cache():
    """Barcode -> dataset, celltype, compartment  (from current row-aligned exports; built once)."""
    snap=pd.read_csv(SNAP); coords=pd.read_csv(COORDS)
    assert len(snap)==len(coords), "row counts differ"
    assert (snap["cluster"].to_numpy()==coords["Cluster"].to_numpy()).all(), "clusters misaligned"
    s2d=pd.read_csv(SMETA).set_index("Sample")["Dataset"].to_dict()
    bc=snap["cell"].to_numpy(); ct=coords["CellType"].astype(str).to_numpy()
    df=pd.DataFrame({"barcode":bc,
                     "dataset":[s2d.get(b.split("#",1)[0],"NA") for b in bc],
                     "celltype":ct, "compartment":[compartment(c) for c in ct]})
    df.to_csv(CACHE,index=False); print(f"built label cache: {CACHE} ({len(df):,} cells)"); return df

def labels():
    return pd.read_csv(CACHE) if os.path.exists(CACHE) else build_cache()

def ilisi(codes, idx, k):
    nc=codes.max()+1; neigh=codes[idx]
    return np.array([1/np.sum((np.bincount(neigh[i],minlength=nc)/k)**2) for i in range(len(idx))])

def main(emb_path, tag):
    lab=labels().set_index("barcode")
    E=pd.read_csv(emb_path,index_col=0); E=E[[c for c in E.columns]]
    X=E.values.astype(np.float32); bc=E.index.to_numpy()
    L=lab.reindex(bc)                                    # join by barcode
    ds=L["dataset"].to_numpy(); ct=L["celltype"].astype(str).to_numpy(); cp=L["compartment"].to_numpy()
    keep=(ds!="NA")&(~pd.isna(ds)); X,bc,ds,ct,cp=X[keep],bc[keep],ds[keep],ct[keep],cp[keep]
    rng=np.random.default_rng(0); K=90
    print(f"\n===== {tag}  ({emb_path})  n={len(X):,} cells, {X.shape[1]} dims =====")

    # global (stratified subsample of queries; reference = all)
    def strat(n,g):
        per=max(1,n//len(np.unique(g)));out=[]
        for gg in np.unique(g):
            gi=np.where(g==gg)[0]; out.append(rng.choice(gi,min(per,len(gi)),replace=False))
        return np.concatenate(out)
    qi=strat(60000,ds)
    nn=NearestNeighbors(n_neighbors=K+1).fit(X); idx=nn.kneighbors(X[qi],return_distance=False)[:,1:]
    il=np.median(ilisi(pd.factorize(ds)[0], idx, K))
    bio=ct!="Low_Quality_Doublet"
    qb=qi[bio[qi]]; idxb=nn.kneighbors(X[qb],return_distance=False)[:,1:]
    cl=np.median(ilisi(pd.factorize(ct[bio])[0] if False else pd.factorize(ct)[0], idxb, K))
    print(f"  global iLISI (dataset, higher=better, max={len(np.unique(ds))}): {il:.2f}")
    print(f"  global cLISI (celltype, lower=better, min=1)               : {cl:.2f}")

    # decisive pairwise 50/50 within a benign compartment
    print("  pairwise 50/50 iLISI (2.00=perfect mix, 1.00=segregated):")
    def pair(mask,d1,d2,cap=4000,k=60):
        i1=np.where(mask&(ds==d1))[0]; i2=np.where(mask&(ds==d2))[0]; n=min(len(i1),len(i2),cap)
        if n<200: return None
        sel=np.concatenate([rng.choice(i1,n,replace=False),rng.choice(i2,n,replace=False)])
        Xs=X[sel]; y=np.array([0]*n+[1]*n)
        j=NearestNeighbors(n_neighbors=k+1).fit(Xs).kneighbors(Xs,return_distance=False)[:,1:]
        same=np.mean(y[j]==y[:,None]); il2=np.median(ilisi(y,j,k))
        return round(il2,2),round(same,3),n
    rows=[]
    for cpn,d1,d2 in [("immune","HTAN_WUSTL","Regner2025"),("stromal","Regner2025","HTAN_WUSTL"),
                      ("normal_epi","BhatNakshatri_2024","Regner2025"),("malignant","HTAN_WUSTL","Regner2025")]:
        r=pair(cp==cpn,d1,d2)
        if r: print(f"    {cpn:11} {d1:18} vs {d2:12}: iLISI={r[0]}  same-frac={r[1]}  (n={r[2]}/side)"); rows.append((tag,cpn,d1,d2,*r))
    out=f"{ROOT}/reintegration/outputs/measure_{tag}.csv"
    pd.DataFrame([{"tag":tag,"global_iLISI":round(il,3),"global_cLISI":round(cl,3)}]).to_csv(out,index=False)
    pd.DataFrame(rows,columns=["tag","compartment","d1","d2","iLISI","same_frac","n_side"]).to_csv(
        f"{ROOT}/reintegration/outputs/measure_{tag}_pairwise.csv",index=False)
    print(f"  wrote outputs/measure_{tag}.csv (+ _pairwise)")

if __name__=="__main__":
    if len(sys.argv)<3: print(__doc__); sys.exit(1)
    main(sys.argv[1], sys.argv[2])
