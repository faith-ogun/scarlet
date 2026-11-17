#!/usr/bin/env python3
"""Layer 3 orthogonal validation: do our peak-to-gene links agree with GTEx breast-mammary eQTLs?. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import csv, gzip, re, bisect, os
from collections import defaultdict
B="/path/to/scarlet/analysis/layer3_peak2gene"
BM=f"{B}/benchmark"

# 1) gene_id (Ensembl, versionless) -> symbol
id2sym={}
with gzip.open(f"{BM}/Breast_Mammary_Tissue.v8.egenes.txt.gz","rt") as f:
    r=csv.DictReader(f,delimiter="\t")
    for x in r: id2sym[x["gene_id"].split(".")[0]]=x["gene_name"]

# 2) eSNP position -> set of eGene symbols, per chromosome
snp_pos=defaultdict(list); snp_gene=defaultdict(list)
tmp=defaultdict(lambda: defaultdict(set))
with gzip.open(f"{BM}/Breast_Mammary_Tissue.v8.signif_variant_gene_pairs.txt.gz","rt") as f:
    r=csv.DictReader(f,delimiter="\t")
    for x in r:
        v=x["variant_id"].split("_"); chrom=v[0]; pos=int(v[1])
        sym=id2sym.get(x["gene_id"].split(".")[0])
        if sym: tmp[chrom][pos].add(sym)
for chrom in tmp:
    for pos in sorted(tmp[chrom]):
        snp_pos[chrom].append(pos); snp_gene[chrom].append(tmp[chrom][pos])
print("eSNP positions:",sum(len(v) for v in snp_pos.values()),"| genes mapped:",len(id2sym))

def egenes_in(chrom,s,e):
    P=snp_pos.get(chrom);
    if not P: return set()
    i=bisect.bisect_left(P,s); out=set()
    while i<len(P) and P[i]<=e: out|=snp_gene[chrom][i]; i+=1
    return out

# 3) links
links=list(csv.DictReader(open(f"{B}/outputs/Layer3_link_vs_nearest.csv")))
n_esnp=0; res={"all":[0,0,0],"reassigned":[0,0,0],"nearest":[0,0,0]}  # [n, linked_hit, nearest_hit]
head2head={"linked":0,"nearest":0,"both":0,"neither":0}
for x in links:
    c,s,e=re.split("[:-]",x["peak"]); s,e=int(s),int(e)
    G=egenes_in(c,s,e)
    if not G: continue
    n_esnp+=1
    lh=x["linkedGene"] in G; nh=x["nearestGene"] in G
    grp="reassigned" if x["reassigned"]=="TRUE" else "nearest"
    for k in ("all",grp):
        res[k][0]+=1; res[k][1]+=lh; res[k][2]+=nh
    # head-to-head on reassigned links only (linked != nearest)
    if x["reassigned"]=="TRUE":
        if lh and not nh: head2head["linked"]+=1
        elif nh and not lh: head2head["nearest"]+=1
        elif lh and nh: head2head["both"]+=1
        else: head2head["neither"]+=1

def pct(a,b): return f"{100*a/b:.1f}%" if b else "n/a"
print(f"\nlinks with >=1 breast eSNP in peak: {n_esnp} / {len(links)}")
print(f"\n{'group':12} {'n':>7} {'linkedGene=eGene':>18} {'nearestGene=eGene':>18}")
for k in ("all","reassigned","nearest"):
    n,l,nn=res[k]; print(f"{k:12} {n:>7} {pct(l,n):>18} {pct(nn,n):>18}")
print(f"\nHead-to-head on REASSIGNED links (peak has eSNP, linked != nearest):")
print(f"  our linked gene is the eGene, nearest is NOT : {head2head['linked']}")
print(f"  nearest is the eGene, our linked is NOT      : {head2head['nearest']}")
print(f"  both are eGenes                              : {head2head['both']}")
print(f"  neither                                      : {head2head['neither']}")
tot=head2head['linked']+head2head['nearest']
if tot: print(f"  -> when they disagree, our link wins {pct(head2head['linked'],tot)} of the time")
# write summary
os.makedirs(f"{B}/outputs",exist_ok=True)
with open(f"{B}/outputs/Layer3_eqtl_concordance.txt","w") as o:
    o.write(f"GTEx breast eQTL concordance for Layer 3 links\nlinks_with_eSNP\t{n_esnp}\ttotal\t{len(links)}\n")
    for k in ("all","reassigned","nearest"):
        n,l,nn=res[k]; o.write(f"{k}\tn={n}\tlinked={pct(l,n)}\tnearest={pct(nn,n)}\n")
    o.write(f"head2head_reassigned\tlinked_wins={head2head['linked']}\tnearest_wins={head2head['nearest']}\tboth={head2head['both']}\tneither={head2head['neither']}\n")
print("\nwrote Layer3_eqtl_concordance.txt")
