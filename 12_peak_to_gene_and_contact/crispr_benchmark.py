#!/usr/bin/env python3
"""Layer 3 orthogonal validation, distal-fair test: does our peak-to-gene predictor recover CRISPR-validated. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import csv, gzip, re, bisect, os
from collections import defaultdict
B="/path/to/scarlet/analysis/layer3_peak2gene"; BM=f"{B}/benchmark"

# our links: peak -> linkedGene (+ nearestGene)
#
# `Layer3_peak2gene_links.csv` is correlation-DESCENDING within peak, verified: 12,956 of 45,556
# peaks carry more than one link (28.44%), they hold 34,701 of 67,301 links (51.56%), and in
# 100.0% of them the rows are descending and the LAST row is the minimum. So the original
# `linked[peak] = x["gene"]` in file order kept the peak's WEAKEST candidate every time, mean
# correlation 0.5178 against 0.6079 for the best. The CRISPRi numbers it produced were a floor.
#
# ONE LINK PER PEAK IS THE RIGHT UNIT and it is not a generosity: the nearest-gene baseline
# contributes exactly one gene per peak, so giving the links all of theirs is the same unmatched
# comparison that manufactured the ENdb positive and was retracted for it. The fix is to keep the
# BEST link per peak, by absolute correlation, which is what the corrected ENdb benchmark uses.
#
# LINK_PICK=released reproduces the published run exactly, for comparison. Do not make it default.
PICK = os.environ.get("LINK_PICK", "best")
if PICK not in ("best", "released"):
    raise SystemExit("LINK_PICK must be 'best' or 'released'")
linked={}; nearest={}
_bestr={}
for x in csv.DictReader(open(f"{B}/outputs/Layer3_peak2gene_links.csv")):
    pkk, r = x["peak"], abs(float(x["Correlation"]))
    if PICK == "released":
        linked[pkk] = x["gene"]                      # file order, so the last row wins: the minimum
    elif pkk not in _bestr or r > _bestr[pkk]:
        _bestr[pkk] = r; linked[pkk] = x["gene"]
print(f"link picked per peak: {PICK.upper()}"
      + ("  (file order, which is the MINIMUM correlation; the published behaviour)"
         if PICK == "released" else "  (maximum |correlation|)"))
for x in csv.DictReader(open(f"{B}/outputs/Layer3_link_vs_nearest.csv")): nearest[x["peak"]]=x["nearestGene"]
# per-chrom sorted peaks
pk=defaultdict(list)
for p in linked:
    c,s,e=re.split("[:-]",p); pk[c].append((int(s),int(e),linked[p],nearest.get(p,"")))
for c in pk: pk[c].sort()
starts={c:[t[0] for t in pk[c]] for c in pk}

def overlapping(c,s,e):
    P=pk.get(c);
    if not P: return []
    i=bisect.bisect_right(starts[c],e); out=[]
    j=i-1
    while j>=0 and P[j][0]>=s-2000:   # peaks 500bp; small back-scan window
        ps,pe,lg,ng=P[j]
        if ps<=e and pe>=s: out.append((lg,ng))
        j-=1
    return out

# CRISPR benchmark (combine both files, dedup)
rows=[]
for f in ["EPCrisprBenchmark_combined_data.heldout_5_cell_types.GRCh38.tsv.gz","EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz"]:
    rows+=list(csv.DictReader(gzip.open(f"{BM}/{f}","rt"),delimiter="\t"))
seen=set(); uniq=[]
for r in rows:
    k=(r["chrom"],r["chromStart"],r["chromEnd"],r["measuredGeneSymbol"],r["CellType"])
    if k in seen: continue
    seen.add(k); uniq.append(r)
print("CRISPR pairs (dedup):",len(uniq))

def analyse(pairs,label):
    # among pairs whose element overlaps >=1 of our peaks
    ov=0; tab={("pred","reg"):0,("pred","noreg"):0,("nopred","reg"):0,("nopred","noreg"):0}
    ntab={("pred","reg"):0,("pred","noreg"):0,("nopred","reg"):0,("nopred","noreg"):0}
    for r in pairs:
        try: ols=overlapping(r["chrom"],int(r["chromStart"]),int(r["chromEnd"]))
        except: continue
        if not ols: continue
        ov+=1
        reg = str(r["Regulated"]).lower() in ("true","1")
        g=r["measuredGeneSymbol"]
        pred = any(lg==g for lg,ng in ols)          # our link predicts this pair
        npred= any(ng==g for lg,ng in ols)          # nearest-gene baseline predicts it
        tab[("pred" if pred else "nopred","reg" if reg else "noreg")]+=1
        ntab[("pred" if npred else "nopred","reg" if reg else "noreg")]+=1
    def orat(t):
        a=t[("pred","reg")]; b=t[("pred","noreg")]; c=t[("nopred","reg")]; d=t[("nopred","noreg")]
        prec = a/(a+b) if (a+b) else float('nan'); bg = c/(c+d) if (c+d) else float('nan')
        OR = (a*d)/(b*c) if b*c else float('inf')
        return a,b,c,d,prec,bg,OR
    print(f"\n== {label} ==  elements overlapping our peaks: {ov}")
    for name,t in [("OUR peak-to-gene link",tab),("nearest-gene baseline",ntab)]:
        a,b,c,d,prec,bg,OR=orat(t)
        print(f"  {name:24}: predicted+ {a+b} (precision {prec:.2%}) | not-predicted {c+d} (bg {bg:.2%}) | OR {OR:.2f}  [2x2 reg/noreg: pred {a}/{b}, nopred {c}/{d}]")
    return ov

analyse(uniq,"ALL pairs")
analyse([r for r in uniq if r.get("distanceToTSS") and abs(float(r["distanceToTSS"]))>10000],"DISTAL only (>10kb) — the fair test")
os.makedirs(f"{B}/outputs",exist_ok=True)
print("\n(caveat: benchmark cell types are non-breast; cross-cell-type recall is expected to be limited.)")
