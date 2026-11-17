#!/usr/bin/env python3
"""Reproduce every number in the AMULET / Stromal_CAF resolution in Methods_manuscript_v1.md. Part of the SCARLET analysis code (01_cohorts_and_qc). Paths are placeholders; see the repository README."""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
GATE = 5.020          # frozen malignancy gate, 99th percentile of atlas immune nuclei

ap = argparse.ArgumentParser()
ap.add_argument("--dir", default=os.path.join(REPO, "analysis/_shared/outputs/amulet"),
                help="directory holding OverlapSummary.txt, MultipletBarcodes_01.txt and the proxy CSV")
A = ap.parse_args()

def need(p):
    if not os.path.exists(p): sys.exit(f"missing: {p}\n  pull it from MeluXina first")
    return p

def hdr(t): print(f"\n{'='*78}\n{t}\n{'='*78}")

# ---------------------------------------------------------------- inputs
ov = pd.read_csv(need(os.path.join(A.dir, "OverlapSummary.txt")), sep="\t").rename(columns={
        "Cell Id": "cell", "Number of Valid Reads": "valid",
        "Number of Overlaps": "overlaps", "Total Number of Reads": "total"})[
        ["cell", "valid", "overlaps", "total"]]
mult = set(pd.read_csv(need(os.path.join(A.dir, "MultipletBarcodes_01.txt")), header=None)[0].astype(str))
ann  = pd.read_csv(f"{REPO}/build/annotation_rna/outputs/cell_annotations.csv",
                   usecols=["cell", "Cluster", "celltype_v3"])
d = ov.merge(ann, on="cell", how="left")
d["amulet"] = d.cell.isin(mult)
d["orate"]  = d.overlaps / d.valid
d["q"]   = pd.qcut(d.valid, 5,  labels=[f"Q{i}" for i in range(1, 6)])
d["dec"] = pd.qcut(d.valid, 10, labels=[f"D{i}" for i in range(1, 11)])

hdr("0. the published headline numbers, recomputed")
print(f"AMULET flags {d.amulet.sum():,} of {len(d):,} barcodes ({100*d.amulet.mean():.2f}%)")
t = d.groupby("q", observed=True).agg(med_valid=("valid", "median"), n=("cell", "size"),
                                      flagged=("amulet", "sum"))
t["pct"] = (100*t.flagged/t.n).round(2); print(t.to_string())
print(f"median valid reads flagged {d[d.amulet].valid.median():.0f} vs unflagged {d[~d.amulet].valid.median():.0f} "
      f"({d[d.amulet].valid.median()/d[~d.amulet].valid.median():.1f}x)")
print(f"p25 flagged {d[d.amulet].valid.quantile(.25):.0f} > p75 unflagged {d[~d.amulet].valid.quantile(.75):.0f}")
ct = d.groupby("celltype_v3").agg(n=("cell","size"), mv=("valid","median"), pct=("amulet","mean"))
ct = ct[ct.n >= 20]
print(f"Spearman median depth vs AMULET rate across {len(ct)} cell types with n>=20: "
      f"{spearmanr(ct.mv, ct.pct).statistic:.3f}")
lq = d.celltype_v3 == "Low_Quality_Doublet"
print(f"Low_Quality_Doublet n={lq.sum()}, flagged {d[lq].amulet.sum()}, "
      f"median valid {d[lq].valid.median():.0f} vs {d[~lq].valid.median():.0f} elsewhere")

hdr("1. the Q5 comparison is NOT depth matched (this corrects the first write-up)")
q5 = d[d.q == "Q5"]
for c in ["Stromal_CAF", "HER2_Luminal"]:
    s = q5[q5.celltype_v3 == c]
    print(f"  Q5 {c:14s} n={len(s):5d} median valid {s.valid.median():8.0f} flagged {100*s.amulet.mean():.2f}%")
for c in ["Stromal_CAF", "HER2_Luminal"]:
    s = d[d.celltype_v3 == c]
    print(f"  whole sample {c:14s} n={len(s):5d} median valid {s.valid.median():8.0f}")
print("  Mann-Whitney, CAF deeper than HER2 inside Q5: p="
      f"{mannwhitneyu(q5[q5.celltype_v3=='Stromal_CAF'].valid, q5[q5.celltype_v3=='HER2_Luminal'].valid, alternative='greater').pvalue:.3g}")

print("\n  1:1 nearest-depth matched pairs inside Q5:")
a = q5[q5.celltype_v3 == "Stromal_CAF"]
b = q5[q5.celltype_v3 == "HER2_Luminal"].sort_values("valid").reset_index(drop=True)
used, pairs = set(), []
for _, r in a.sort_values("valid").iterrows():
    cand = b[~b.index.isin(used)]
    if not len(cand): break
    j = (cand.valid - r.valid).abs().idxmin(); used.add(j)
    pairs.append((r.amulet, b.loc[j, "amulet"], r.valid, b.loc[j, "valid"]))
p = pd.DataFrame(pairs, columns=["caf", "her2", "cv", "hv"])
print(f"    {len(p)} pairs, median |log2 depth ratio| {np.median(np.abs(np.log2(p.cv/p.hv))):.4f}")
print(f"    CAF {100*p.caf.mean():.2f}% vs matched HER2_Luminal {100*p.her2.mean():.2f}%")
orr, pv = fisher_exact([[p.caf.sum(), (~p.caf).sum()], [p.her2.sum(), (~p.her2).sum()]], alternative="greater")
print(f"    Fisher OR {orr:.2f}, one-sided p {pv:.3g}")

print("\n  decile-stratified:")
rows = []
for dec, g in d.groupby("dec", observed=True):
    x, y = g[g.celltype_v3 == "Stromal_CAF"], g[g.celltype_v3 == "HER2_Luminal"]
    rows.append([dec, len(x), round(100*x.amulet.mean(), 2) if len(x) else np.nan, x.valid.median() if len(x) else np.nan,
                 len(y), round(100*y.amulet.mean(), 2) if len(y) else np.nan, y.valid.median() if len(y) else np.nan])
print(pd.DataFrame(rows, columns=["dec","n_CAF","pct_CAF","mv_CAF","n_HER2","pct_HER2","mv_HER2"]).to_string(index=False))

try:
    import statsmodels.api as sm
    sub = d[d.celltype_v3.isin(["Stromal_CAF","HER2_Luminal"])].copy()
    sub["logv"] = np.log10(sub.valid.clip(lower=1)); sub["isCAF"] = (sub.celltype_v3 == "Stromal_CAF").astype(int)
    mfit = sm.Logit(sub.amulet.astype(int), sm.add_constant(sub[["logv","isCAF"]])).fit(disp=0)
    ci = mfit.conf_int().loc["isCAF"]
    print(f"\n  logistic, AMULET ~ log10(valid) + isCAF: adjusted OR {np.exp(mfit.params['isCAF']):.2f} "
          f"(95% CI {np.exp(ci[0]):.2f} to {np.exp(ci[1]):.2f}), p {mfit.pvalues['isCAF']:.3g}")
except ImportError:
    print("\n  (statsmodels not installed, skipping the logistic model)")

hdr("2. the enrichment is confined to one C0 subcluster, and C3-derived CAFs are clean")
sc = pd.read_csv(f"{REPO}/build/annotation_rna/outputs/c0_subC_percell.csv").rename(columns={"subC":"subC_res2"})
d = d.merge(sc, on="cell", how="left")
caf = d[d.celltype_v3 == "Stromal_CAF"]
print(caf.groupby("Cluster").agg(n=("cell","size"), flagged=("amulet","sum"),
      med_valid=("valid","median")).assign(pct=lambda x: (100*x.flagged/x.n).round(2)).to_string())
print("\n  by C0 res-2.0 subcluster:")
print(caf.groupby("subC_res2").agg(n=("cell","size"), flagged=("amulet","sum"),
      med_valid=("valid","median")).sort_values("n", ascending=False).to_string())
x = q5[(q5.celltype_v3=="Stromal_CAF") & (q5.Cluster=="C0")]; y = q5[(q5.celltype_v3=="Stromal_CAF") & (q5.Cluster=="C3")]
x = d[(d.q=="Q5") & (d.celltype_v3=="Stromal_CAF") & (d.Cluster=="C0")]
y = d[(d.q=="Q5") & (d.celltype_v3=="Stromal_CAF") & (d.Cluster=="C3")]
orr, pv = fisher_exact([[x.amulet.sum(), (~x.amulet).sum()], [y.amulet.sum(), (~y.amulet).sum()]], alternative="greater")
print(f"\n  Q5: C0-derived {x.amulet.sum()}/{len(x)} vs C3-derived {y.amulet.sum()}/{len(y)}, Fisher one-sided p {pv:.4f}")
sc2 = pd.read_csv(f"{REPO}/build/annotation_rna/outputs/c0_subC_percell.csv")
sc2["sample"] = sc2.cell.str.split("#").str[0]
c15 = sc2[sc2.subC == "C15"]
print(f"\n  subcluster C15 holds {len(c15)} nuclei atlas-wide; top contributors:")
print((100*c15["sample"].value_counts().head(4)/len(c15)).round(1).to_string())

hdr("3. the marker table the C0 labels were curated from")
mm = pd.read_csv(f"{REPO}/build/annotation_rna/outputs/c0_subC_marker_means.csv").set_index("subC")
qc = pd.read_csv(f"{REPO}/build/annotation_rna/outputs/c0_subcluster_qc.csv").set_index("subC")
LIN = {"Basal":["KRT5","KRT14","TP63"], "Epithelial":["EPCAM","KRT8","KRT18"],
       "Luminal":["FOXA1","ESR1","GATA3"], "Fibroblast":["COL1A1","PDGFRA","LUM","DCN"],
       "Endothelial":["PECAM1","VWF","CDH5"], "Immune":["PTPRC","CD3D","CD68"], "Cycling":["MKI67"]}
tt = pd.DataFrame({k: mm[[g for g in v if g in mm.columns]].mean(1) for k, v in LIN.items()})
z = (tt - tt.mean()) / tt.std()
tt["nLinHi_subC"] = (z > 1).sum(1)
tt["n"] = qc.n; tt["medTSS"] = qc.medTSS; tt["COL1A1"] = mm.COL1A1; tt["PDGFRA"] = mm.PDGFRA
tt["LUM"] = mm.LUM; tt["DCN"] = mm.DCN
print("  the four subclusters the v3 map sent to Stromal_CAF on 'COL1A1 / PDGFRA':")
print(tt.loc[["C11","C24","C15","C22"]].round(3).to_string())
print(f"\n  C0-wide means: COL1A1 {mm.COL1A1.mean():.3f}, PDGFRA {mm.PDGFRA.mean():.3f}")
print(f"  COL1A1 rank of C15 (1 = highest of 25): {int(mm.COL1A1.rank(ascending=False)['C15'])}")
print(f"  PDGFRA rank of C15 (1 = highest of 25): {int(mm.PDGFRA.rank(ascending=False)['C15'])}")
print(f"  subclusters with three or more lineages above z=1: {sorted(tt.index[tt.nLinHi_subC>=3])}")

hdr("4. copy number: are these nuclei tumour?")
cs = pd.read_csv(f"{REPO}/analysis/cnv_malignancy/outputs/per_cell_cnv_score_v4.csv")
cs["mal"] = cs.cnv_score > GATE
IMM = ["CD4_T","CD8_T","B_cell","NK","Monocyte","Macrophage","Treg","Plasma","DC","Mast","Cycling_T"]
ds = d.merge(cs[cs["sample"]=="I_HT374B1"][["cell","cnv_score","mal"]], on="cell", how="left")
hi = ds[ds.dec.isin(["D9","D10"])]
print("  I_HT374B1, two deepest deciles, pct above the frozen gate 5.020:")
for name, sel in [("Stromal_CAF AMULET-flagged", (hi.celltype_v3=="Stromal_CAF") & hi.amulet),
                  ("Stromal_CAF not flagged",    (hi.celltype_v3=="Stromal_CAF") & ~hi.amulet),
                  ("HER2_Luminal",               (hi.celltype_v3=="HER2_Luminal")),
                  ("immune",                     hi.celltype_v3.isin(IMM))]:
    s = hi[sel]
    if len(s): print(f"    {name:28s} n={len(s):5d} med_valid {s.valid.median():8.0f} pct malignant {100*s.mal.mean():5.1f}%")
j = cs.merge(ann, on="cell")
cafall = j[j.celltype_v3 == "Stromal_CAF"]
print("\n  atlas-wide Stromal_CAF by originating cluster:")
print(cafall.groupby("Cluster").agg(n=("cell","size"), pct_mal=("mal", lambda s: round(100*s.mean(),1)),
      med_cnv=("cnv_score","median")).round(3).to_string())
c0j = sc2.merge(cs[["cell","cnv_score","mal"]], on="cell")
print("\n  the four CAF-destination C0 subclusters:")
print(c0j[c0j.subC.isin(["C11","C15","C22","C24"])].groupby("subC").agg(
      n=("cell","size"), pct_mal=("mal", lambda s: round(100*s.mean(),1))).to_string())
print(f"\n  atlas immune baseline: {100*cs[cs.CellType.isin(IMM)].mal.mean():.1f}% of {cs.CellType.isin(IMM).sum():,}")

hdr("5. broad accessibility? no: the CAF overlap-rate distribution is a mixture, not a shift")
for c in ["Stromal_CAF","HER2_Luminal"]:
    s = d[(d.q=="Q5") & (d.celltype_v3==c)]
    qs = s.orate.quantile([.10,.25,.50,.75,.90])
    print(f"  Q5 {c:14s} n={len(s):5d}  p10 {qs[.10]:.5f}  p25 {qs[.25]:.5f}  med {qs[.50]:.5f}  p75 {qs[.75]:.5f}  p90 {qs[.90]:.5f}")

hdr("6. the multi-lineage proxy score, per nucleus, against AMULET directly")
pf = os.path.join(A.dir, "I_HT374B1_multilineage_percell.csv")
if not os.path.exists(pf):
    print(f"  no proxy score file at {pf}; run analysis/_shared/scripts/17_multilineage_proxy_score.sh first")
    sys.exit(0)
pr = pd.read_csv(pf)
m = pr.merge(d.drop(columns=["Cluster","celltype_v3"]), on="cell")
m["multi"] = m.nLineageHi >= 2
m["dec"] = pd.qcut(m.valid, 10, labels=[f"D{i}" for i in range(1,11)])
print(f"  {len(m):,} nuclei carry a proxy score, of the {len(d):,} AMULET scored "
      f"({len(d)-len(m)} are the Low_Quality_Doublet nuclei, absent from the ArchR object)")
print(f"  {100*m.multi.mean():.1f}% of the sample is multi-lineage at the published threshold\n")
tt2 = m.groupby("dec", observed=True).agg(n=("cell","size"), med_valid=("valid","median"),
      pct_proxy=("multi", lambda s: round(100*s.mean(),2)), pct_amulet=("amulet", lambda s: round(100*s.mean(),2)))
print(tt2.to_string())
print(f"\n  Spearman valid reads vs nLineageHi, per nucleus: {spearmanr(m.valid, m.nLineageHi).statistic:.3f} "
      f"(p {spearmanr(m.valid, m.nLineageHi).pvalue:.3g})")
mq5 = m[m.q == "Q5"]
print(f"  within Q5 (n={len(mq5)}): AMULET-flagged {100*mq5[mq5.amulet].multi.mean():.1f}% multi-lineage "
      f"vs unflagged {100*mq5[~mq5.amulet].multi.mean():.1f}%")
print("\n  are the Stromal_CAF nuclei fibroblasts at all? (z across this sample's nuclei)")
for lab, sel in [("Stromal_CAF C0-derived", (m.celltype_v3=="Stromal_CAF") & (m.Cluster=="C0")),
                 ("Stromal_CAF C3-derived", (m.celltype_v3=="Stromal_CAF") & (m.Cluster=="C3")),
                 ("HER2_Luminal",           (m.celltype_v3=="HER2_Luminal")),
                 ("B_cell",                 (m.celltype_v3=="B_cell"))]:
    s = m[sel]
    print(f"    {lab:24s} n={len(s):5d} raw fibroblast score {s.score_Fibroblast.median():.3f}  "
          f"z {s.z_Fibroblast.median():+.3f}")
s = m[(m.celltype_v3=="Stromal_CAF") & (m.Cluster=="C0")]
print("\n  every lineage median for the C0-derived Stromal_CAF nuclei:")
print(s[[c for c in m.columns if c.startswith("z_")]].median().round(3).sort_values(ascending=False).to_string())
cq5 = mq5[mq5.celltype_v3 == "Stromal_CAF"]
print(f"\n  Q5 Stromal_CAF: flagged {100*cq5[cq5.amulet].multi.mean():.1f}% multi-lineage (n={cq5.amulet.sum()}) "
      f"vs unflagged {100*cq5[~cq5.amulet].multi.mean():.1f}% (n={(~cq5.amulet).sum()})")
print("\nVERDICT: annotation sink. The nuclei are deep multiplets carrying tumour copy number, with no")
print("fibroblast identity and no multi-lineage co-activity, that were labelled Stromal_CAF by the v3")
print("C0 curation. Not fibroblast biology, and not fibroblast chromatin accessibility.")
