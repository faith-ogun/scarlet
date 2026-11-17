import numpy as np, pandas as pd, anndata as ad, scvi
from scipy.io import mmread
O="/path/to/home/scarlet_reintegration/outputs"
X=mmread(f"{O}/peakmat.mtx").T.tocsr()                 # peaks x cells -> cells x peaks
bc=[l.strip() for l in open(f"{O}/peakmat_barcodes.txt")]
meta=pd.read_csv(f"{O}/cellmeta_full.csv",index_col=0).reindex(bc)
adata=ad.AnnData(X=X); adata.obs_names=bc
adata.obs["Dataset"]=meta["Dataset"].astype(str).values
adata.obs["Platform"]=meta["Platform"].astype(str).values
print("adata",adata.shape,"batches",adata.obs.Dataset.value_counts().to_dict())
scvi.model.PEAKVI.setup_anndata(adata,batch_key="Dataset",categorical_covariate_keys=["Platform"])
m=scvi.model.PEAKVI(adata)
m.train(max_epochs=200,early_stopping=True)
lat=m.get_latent_representation()
pd.DataFrame(lat,index=bc).to_csv(f"{O}/peakvi_latent.csv")
print("wrote peakvi_latent.csv",lat.shape)
