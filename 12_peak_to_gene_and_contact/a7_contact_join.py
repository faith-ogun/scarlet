#!/usr/bin/env python3
"""A7: attach measured HiChIP contact (KR-balanced and observed over expected, three lineage arms) to every released peak-to-gene link; writes A7_link_contact.csv and adds the columns to Table A7. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from abc_yost_stage3_dense import NPZ, TSS, Contact

ROOT = "/path/to/scarlet"
L3 = f"{ROOT}/analysis/layer3_peak2gene"
LINKS = f"{L3}/outputs/Layer3_peak2gene_links.csv"
A7 = f"{L3}/outputs/TableA7_enhancer_gene_confidence_tiers.csv"
ARMS = ["luminal", "basal", "HER2"]
RES = 10000

tss = {}
for r in csv.DictReader(open(TSS)):
    tss.setdefault(r["symbol"], (r["chr"], int(r["tss"])))
print(f"  TSS records: {len(tss):,}")

links = list(csv.DictReader(open(LINKS)))
print(f"  links: {len(links):,}")

rows = []
for r in links:
    chrom, se = r["peak"].split(":"); s, e = se.split("-")
    mid = (int(s) + int(e)) // 2
    g = tss.get(r["gene"])
    rows.append(dict(peak=r["peak"], gene=r["gene"], chrom=chrom, pbin=mid // RES,
                     gbin=(g[1] // RES if g and g[0] == chrom else None),
                     dist=(abs(mid - g[1]) if g and g[0] == chrom else None)))
nog = sum(1 for x in rows if x["gbin"] is None)
print(f"  no TSS or trans: {nog:,}  ({nog/len(rows)*100:.2f}%)")

for arm in ARMS:
    C = Contact(NPZ, arm)
    # expectation from the arm's own decay, measured on the links' own separations
    by_d = {}
    for x in rows:
        if x["gbin"] is None: continue
        k, _ = C.get(x["chrom"], x["pbin"], x["gbin"])
        x[f"kr_{arm}"] = k
        by_d.setdefault(abs(x["gbin"] - x["pbin"]), []).append(k)
    exp = {d: (np.mean(v) if np.mean(v) > 0 else np.nan) for d, v in by_d.items()}
    for x in rows:
        if x["gbin"] is None:
            x[f"kr_{arm}"] = ""; x[f"oe_{arm}"] = ""; continue
        d = abs(x["gbin"] - x["pbin"])
        e = exp.get(d, np.nan)
        x[f"oe_{arm}"] = round(x[f"kr_{arm}"] / e, 4) if e == e and e > 0 else ""
        x[f"kr_{arm}"] = round(x[f"kr_{arm}"], 5)
    nz = sum(1 for x in rows if x.get(f"kr_{arm}") not in ("", 0, 0.0))
    print(f"  {arm:8} non-zero contact on {nz:,} of {len(rows):,} links ({nz/len(rows)*100:.1f}%),"
          f" off-matrix/NaN fallbacks {C.n_nan:,}")

cols = ["peak", "gene", "dist"] + [f"{p}_{a}" for a in ARMS for p in ("kr", "oe")]
out = f"{L3}/outputs/A7_link_contact.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
print(f"\n  wrote {out}")

# join onto Table A7 so the released table carries it
idx = {(x["peak"], x["gene"]): x for x in rows}
a7 = list(csv.DictReader(open(A7)))
add = [f"{p}_{a}" for a in ARMS for p in ("kr", "oe")]
hit = 0
for r in a7:
    x = idx.get((r["peak"], r["linked_gene"]))
    if x: hit += 1
    for c in add:
        r[c] = x[c] if x else ""
print(f"  Table A7 rows matched: {hit:,} of {len(a7):,}")
with open(A7, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(a7[0].keys())); w.writeheader(); w.writerows(a7)
print(f"  Table A7 now carries {len(add)} contact columns")
