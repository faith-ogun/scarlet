#!/usr/bin/env python3
"""Flag every differentially opened region that sits in copy-gained territory for its own subtype. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv, collections, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
SHARED = f"{ROOT}/analysis/_shared/outputs"
CNV = f"{ROOT}/analysis/cnv_malignancy/outputs"
BIN = 1_000_000
SUBS = ["Luminal", "HER2", "Basal", "Luminal_TamR"]
OUT = f"{CNV}/dar_copygain_flag.tsv"


def need(p):
    if not os.path.exists(p): sys.exit(f"missing input: {p}")
    return p


# SAMPLE-TO-SUBTYPE, CORRECTED 27 NOV 2026. This used `setdefault` over cellcoldata, i.e. the
# label of the first nucleus listed per sample, which left 28 of the 53 samples in no subtype and
# the HER2 profile on two samples. The assignment now comes from firstpass_sample_subtype.py: the
# plurality SubtypeDerived label among each sample's subtype-labelled nuclei (37/10/3/3).
s2sub = {r["sample"]: r["subtype"]
         for r in csv.DictReader(open(need(f"{CNV}/firstpass_sample_subtype.csv")))}
prof = list(csv.DictReader(open(need(f"{CNV}/cnv_persample_pseudobulk_v4.csv"))))
cols = [c for c in prof[0] if c not in ("coordkey", "seq", "start")]

binval, gained, thr = {}, {}, {}
for g in SUBS:
    cs = [c for c in cols if s2sub.get(c) == g]
    vals, keys = [], []
    for r in prof:
        x = [float(r[c]) for c in cs if r[c] not in ("", "NA")]
        if x: vals.append(float(np.mean(x))); keys.append((r["seq"], int(r["start"]) // BIN))
    v = np.array(vals)
    med = float(np.median(v)); mad = float(np.median(np.abs(v - med)) * 1.4826)
    thr[g] = med + 3 * mad
    binval[g] = dict(zip(keys, vals))
    gained[g] = {k for k, val in zip(keys, vals) if val > thr[g]}
    print(f"  {g:16} {len(cs):>2} samples   median {med:+.4f}  MAD {mad:.4f}  "
          f"threshold {thr[g]:+.4f}   {len(gained[g]):>4} of {len(v)} bins gained")

rows, summ = [], collections.Counter()
for r in csv.DictReader(open(need(f"{SHARED}/SupplementaryTable_S_DAR_cCRE_annotation.csv"))):
    if r.get("layer") != "Layer1a" or r.get("direction") != "opened": continue
    g = r["group"]
    if g not in SUBS: continue
    k = (r["seqnames"], int(r["start"]) // BIN)
    val = binval[g].get(k)
    flag = k in gained[g]
    summ[g] += 1; summ[(g, "flag")] += flag
    rows.append((g, r["seqnames"], r["start"], r["end"], r.get("nearest_gene", ""),
                 "" if val is None else f"{val:.4f}", f"{thr[g]:.4f}", "TRUE" if flag else "FALSE"))

with open(OUT, "w") as fh:
    fh.write("# a DAR is flagged when its 1-Mb bin exceeds that subtype's own genome-wide "
             "median + 3 x MAD of the pseudobulk copy-number value\n")
    fh.write("subtype\tseqnames\tstart\tend\tnearest_gene\tcn_bin_value\tcn_threshold\tin_copy_gain\n")
    for x in rows: fh.write("\t".join(map(str, x)) + "\n")

print(f"\n{'subtype':16}{'opened':>9}{'flagged':>10}{'':>3}share")
for g in SUBS:
    n, f = summ[g], summ[(g, "flag")]
    print(f"{g:16}{n:>9,}{f:>10,}{'':>3}{100*f/n:5.1f}%")
tot, tf = sum(summ[g] for g in SUBS), sum(summ[(g, 'flag')] for g in SUBS)
print(f"{'all four':16}{tot:>9,}{tf:>10,}{'':>3}{100*tf/tot:5.1f}%")
print(f"\nwrote {OUT}  ({len(rows):,} rows)")
