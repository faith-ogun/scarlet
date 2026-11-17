#!/usr/bin/env python3
"""Layer 3 contact-prior PILOT (FERR task #25): does an ABC-style score (Activity x Contact) predict. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import csv, os, gzip, re, bisect
import numpy as np
from collections import defaultdict
from sklearn.metrics import average_precision_score
B="/path/to/scarlet/analysis/layer3_peak2gene"; O=f"{B.replace('analysis/layer3_peak2gene','build/annotation_rna')}/outputs"
OUT="/path/to/scarlet/build/annotation_rna/outputs"; GAMMA=0.87

# our peaks with activity -> per-chrom sorted (mid, activity)
pmid=defaultdict(list); pact=defaultdict(list)
tmp=defaultdict(list)
for r in csv.DictReader(open(f"{OUT}/peak_activity.csv")):
    c,s,e=re.split("[:-]",r["peak"]); tmp[c].append(((int(s)+int(e))//2,float(r["activity"]),int(s),int(e)))
for c in tmp:
    tmp[c].sort(); pmid[c]=[t[0] for t in tmp[c]]; pact[c]=tmp[c]
# gene TSS
tss={}
for r in csv.DictReader(open(f"{OUT}/gene_tss.csv")): tss[r["symbol"]]=(r["chr"],int(r["tss"]))
# our correlation links: (peak) -> linked gene  (for the "our link" binary predictor)
#
# crispr_benchmark.py. `Layer3_peak2gene_links.csv` is correlation-descending within peak, so
# `linked[peak] = r["gene"]` in file order kept the WEAKEST candidate on all 12,956 multi-link
# peaks, which hold 51.56% of the links. LINK_PICK=released reproduces the published run.
PICK = os.environ.get("LINK_PICK", "best")
if PICK not in ("best", "released"):
    raise SystemExit("LINK_PICK must be 'best' or 'released'")
linked={}; _best={}
for r in csv.DictReader(open(f"{B}/outputs/Layer3_peak2gene_links.csv")):
    p_, rr = r["peak"], abs(float(r["Correlation"]))
    if PICK == "released": linked[p_] = r["gene"]
    elif p_ not in _best or rr > _best[p_]: _best[p_] = rr; linked[p_] = r["gene"]
print(f"link picked per peak: {PICK.upper()}")

def contact(d): return (abs(d)+5000)**(-GAMMA)     # power-law with 5kb pseudocount (ABC-style)
def denom(chrom,tss_pos,win=1_000_000):
    P=pmid.get(chrom)
    if not P: return 0.0
    lo=bisect.bisect_left(P,tss_pos-win); hi=bisect.bisect_right(P,tss_pos+win)
    return sum(a*contact(m-tss_pos) for (m,a,s,e) in pact[chrom][lo:hi]) or 1e-12
def peaks_overlapping(chrom,s,e):
    P=pmid.get(chrom);
    if not P: return []
    i=bisect.bisect_right(P,e); out=[]; j=i-1
    while j>=0 and pact[chrom][j][0]>=s-2000:
        m,a,ps,pe=pact[chrom][j]
        if ps<=e and pe>=s: out.append((a,m,ps,pe))
        j-=1
    return out

# CRISPR benchmark
rows=[]
for f in ["EPCrisprBenchmark_combined_data.heldout_5_cell_types.GRCh38.tsv.gz","EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz"]:
    rows+=list(csv.DictReader(gzip.open(f"{B}/benchmark/{f}","rt"),delimiter="\t"))
seen=set(); pairs=[]
for r in rows:
    k=(r["chrom"],r["chromStart"],r["chromEnd"],r["measuredGeneSymbol"],r["CellType"])
    if k in seen: continue
    seen.add(k); pairs.append(r)

# per-gene sum of benchmark-activity x contact (for the matched-activity ABC control, normalised over benchmark elements)
def bench_act(r):
    for col in ("H3K27ac.RPM","DHS.RPM"):
        try:
            v=float(r[col]);
            if v==v: return max(v,0.0)
        except: pass
    return 0.0
gden=defaultdict(float)
for r in pairs:
    try: gden[r["measuredGeneSymbol"]]+=bench_act(r)*contact(float(r["distanceToTSS"]))
    except: pass

def run(distal_only):
    y=[]; s_abc=[]; s_dist=[]; s_act=[]; s_link=[]; s_abcm=[]; dcache={}
    for r in pairs:
        g=r["measuredGeneSymbol"]
        if g not in tss: continue
        try: dTSS=abs(float(r["distanceToTSS"]))
        except: continue
        if distal_only and dTSS<=10000: continue
        c=r["chrom"]; es,ee=int(r["chromStart"]),int(r["chromEnd"]); emid=(es+ee)//2
        ols=peaks_overlapping(c,es,ee)
        if not ols: continue
        actE=max(a for (a,m,ps,pe) in ols)
        gc,gt=tss[g]
        if gc!=c: continue
        d=abs(emid-gt)
        abc=actE*contact(d)                 # ABC numerator (Activity x Contact) — the pooled-benchmark score
        abcm=bench_act(r)*contact(dTSS)     # matched-activity control (benchmark cell type's own H3K27ac)
        reg=1 if str(r["Regulated"]).lower() in ("true","1") else 0
        link=1 if any(linked.get(f"{c}:{ps}-{pe}")==g for (a,m,ps,pe) in ols) else 0
        y.append(reg); s_abc.append(abc); s_dist.append(contact(d)); s_act.append(actE); s_link.append(link); s_abcm.append(abcm)
    y=np.array(y)
    def ap(s): return average_precision_score(y,np.array(s)) if y.sum() and len(set(s))>1 else float('nan')
    base=y.mean()
    print(f"\n== {'DISTAL >10kb' if distal_only else 'ALL'} ==  pairs={len(y)}  positives={int(y.sum())} (base rate {base:.3f})")
    print(f"  AUPRC  distance-only            : {ap(s_dist):.3f}")
    print(f"  AUPRC  activity-only (our atlas): {ap(s_act):.3f}")
    print(f"  AUPRC  ABC, OUR atlas activity  : {ap(s_abc):.3f}")
    print(f"  AUPRC  ABC, MATCHED activity (benchmark H3K27ac) : {ap(s_abcm):.3f}   <- control")
    print(f"  AUPRC  our correlation link     : {ap(s_link):.3f}")
    return dict(pairs=len(y),pos=int(y.sum()),base=round(base,3),dist=round(ap(s_dist),3),act=round(ap(s_act),3),abc=round(ap(s_abc),3),abc_matched=round(ap(s_abcm),3),link=round(ap(s_link),3))

r1=run(False); r2=run(True)
with open(f"{B}/outputs/Layer3_abc_pilot.txt","w") as o:
    o.write("ABC pilot (power-law contact, gamma=0.87) — AUPRC for CRISPR Regulated\n")
    for tag,d in [("ALL",r1),("DISTAL>10kb",r2)]:
        o.write(f"{tag}\t{d}\n")
print("\nwrote Layer3_abc_pilot.txt  (higher AUPRC = better predictor; success = ABC > distance & > correlation)")
