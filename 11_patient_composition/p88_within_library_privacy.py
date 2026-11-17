#!/usr/bin/env python3
"""Is "malignant chromatin is patient-private" a statement about chromatin, or about libraries?. Part of the SCARLET analysis code (11_patient_composition). Paths are placeholders; see the repository README."""
import os, sys
import numpy as np
import pandas as pd

ROOT = "/path/to/scarlet"
RD = f"{ROOT}/analysis/composition/outputs/reduceddims_Harmony.csv"
CC = f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"
CNV = f"{ROOT}/analysis/cnv_malignancy/outputs/per_cell_cnv_score_v5.csv"
OUT = f"{ROOT}/analysis/composition/outputs/p88_within_library_privacy.csv"
K = 30
# THE RELEASED CALL, NOT A RE-DERIVED GATE. This script first hard-coded GATE = 4.905588 as "the v5
# malignancy gate, from GATE.md". That is wrong: GATE.md says 4.9062, the true value is 4.906201,
# and 4.905588 admits 18 extra nuclei. It cannot move a 32-of-32 result whose smallest compartment
# is 107 nuclei, and rerunning confirmed that, but the lesson is the general one: the malignancy
# CALL is already a column in the released file, so re-deriving it from a threshold was a way to be
# wrong about something that did not need computing. Read the column.
MINCELL = 100            # per compartment per library
IMMUNE = {"B_cell", "CD4_T", "CD8_T", "Cycling_T", "DC", "Macrophage", "Mast", "Monocyte",
          "NK", "Plasma", "Treg"}


def need(p):
    if not os.path.exists(p): sys.exit(f"missing input: {p}")
    return p


print("reading the Harmony embedding")
rd = pd.read_csv(need(RD))
cellcol = rd.columns[0]
dims = [c for c in rd.columns if c != cellcol]
cc = pd.read_csv(need(CC))
cnv = pd.read_csv(need(CNV))
ccell = [c for c in cnv.columns if c.lower() in ("cell", "barcode", "cellnames")][0]
cscore = [c for c in cnv.columns if "score" in c.lower()][0]
cmal = [c for c in cnv.columns if "malig" in c.lower()][0]

d = (rd.rename(columns={cellcol: "cell"})
       .merge(cc.rename(columns={cc.columns[-1]: "cell"})[["cell", "Sample", "celltype_v3", "Dataset"]],
              on="cell", how="inner")
       .merge(cnv.rename(columns={ccell: "cell", cscore: "cnv", cmal: "mal_call"})
                 [["cell", "cnv", "mal_call"]], on="cell", how="inner"))
d["malignant"] = d["mal_call"].astype(bool)
d["immune"] = d["celltype_v3"].isin(IMMUNE)
print(f"  {len(d):,} nuclei with an embedding, a sample, a label and a CNV score")

# libraries carrying both compartments in quantity
tab = d.groupby("Sample").agg(mal=("malignant", "sum"), imm=("immune", "sum"))
keep = tab[(tab.mal >= MINCELL) & (tab.imm >= MINCELL)]
print(f"  {len(keep)} libraries carry >= {MINCELL} of BOTH compartments")
print("  " + ", ".join(f"{s} ({int(r.mal)}/{int(r.imm)})" for s, r in keep.head(6).iterrows()) + " ...")

print(f"\ncomputing effective samples over k = {K} neighbours, once, globally")
from sklearn.neighbors import NearestNeighbors
X = d[dims].to_numpy(dtype=np.float32)
smp = pd.factorize(d["Sample"])[0]
nn = NearestNeighbors(n_neighbors=K + 1, algorithm="auto", n_jobs=-1).fit(X)
_, ind = nn.kneighbors(X)
nbr = smp[ind[:, 1:]]
eff = np.empty(len(d))
for i in range(len(d)):
    _, c = np.unique(nbr[i], return_counts=True)
    p = c / c.sum()
    eff[i] = 1.0 / np.sum(p * p)
d["eff_samples"] = eff

rows = []
for s in keep.index:
    g = d[d.Sample == s]
    m, i_ = g[g.malignant], g[g.immune]
    rows.append(dict(sample=s, dataset=g.Dataset.iloc[0], n_mal=len(m), n_imm=len(i_),
                     mal_median=m.eff_samples.median(), imm_median=i_.eff_samples.median(),
                     mal_pct_u2=100 * (m.eff_samples < 2).mean(),
                     imm_pct_u2=100 * (i_.eff_samples < 2).mean()))
r = pd.DataFrame(rows)
r["delta_median"] = r.imm_median - r.mal_median
r["delta_pct_u2"] = r.mal_pct_u2 - r.imm_pct_u2
r.to_csv(OUT, index=False)
# PER-NUCLEUS TOO, because Figure S7 draws the embedding coloured by this and the aggregate cannot
# be un-aggregated. Written once here rather than recomputed by the figure builder.
PN = OUT.replace(".csv", "_pernucleus.csv.gz")
d[["cell", "Sample", "Dataset", "celltype_v3", "malignant", "immune", "eff_samples"]].to_csv(
    PN, index=False, compression="gzip")
print(f"wrote {PN}")

from scipy.stats import wilcoxon, spearmanr
print("\n" + "=" * 92)
print("THE PAIRED CONTROL, within library, cohort and platform fixed by construction")
print("=" * 92)
print(f"\n  libraries paired: {len(r)}")
print(f"  malignant  median effective samples  {r.mal_median.median():.3f}   "
      f"% under 2  {r.mal_pct_u2.median():.1f}")
print(f"  immune     median effective samples  {r.imm_median.median():.3f}   "
      f"% under 2  {r.imm_pct_u2.median():.1f}")
st, p = wilcoxon(r.mal_median, r.imm_median)
rho, prho = spearmanr(r.mal_median, r.imm_median)
print(f"\n  paired Wilcoxon on the median:  W {st:.0f}  p {p:.3g}")
print(f"  libraries where malignant is MORE private: {int((r.delta_median > 0).sum())} of {len(r)}")
print(f"  across-library correlation of the two compartments: Spearman {rho:+.3f}  p {prho:.3g}")
print("\n  READ IT LIKE THIS")
print("  a per-library technical signature  -> the two compartments track each other, rho high,")
print("     paired difference near zero")
print("  patient-private malignant chromatin -> malignant private where its own library's immune")
print("     compartment is not, paired difference large and consistently signed")
print(f"\nwrote {OUT}")
