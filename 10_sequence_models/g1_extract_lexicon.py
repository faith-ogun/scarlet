#!/usr/bin/env python3
"""Figure 5 step 1: pull every TF-MoDISco pattern out of all 22 models as a small table. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import glob, json, os, re
import h5py
import numpy as np

L2B = "/path/to/tier2/layer2b"
OUT = "/path/to/tier2/layer2b/grammar"
os.makedirs(OUT, exist_ok=True)
IC_MIN, PAD = 0.2, 2
BG = np.array([0.27, 0.23, 0.23, 0.27])          # hg38 mononucleotide background


def ic(pfm):
    p = np.clip(pfm, 1e-6, 1.0)
    p = p / p.sum(axis=1, keepdims=True)
    return (p * np.log2(p / BG)).sum(axis=1)


def trim(pfm):
    v = ic(pfm)
    keep = np.where(v > IC_MIN)[0]
    if len(keep) == 0:
        return 0, len(pfm)
    return max(0, keep[0] - PAD), min(len(pfm), keep[-1] + 1 + PAD)


rows, pfms = [], {}
for d in sorted(glob.glob(f"{L2B}/work/*/chrombpnet_own*")):
    h5p = f"{d}/auxiliary/interpret_subsample/modisco_results_profile_scores.h5"
    if not os.path.exists(h5p):
        continue
    ct = d.split("/work/")[1].split("/")[0]
    model = os.path.basename(d)
    with h5py.File(h5p, "r") as f:
        for sign in ("pos_patterns", "neg_patterns"):
            if sign not in f:
                continue
            for pname in f[sign]:
                p = f[sign][pname]
                pfm = np.array(p["sequence"])                 # (w, 4)
                n = int(np.array(p["seqlets"]["n_seqlets"])[0])
                a, b = trim(pfm)
                key = f"{ct}|{sign}|{pname}"
                pfms[key] = pfm[a:b]
                rows.append(dict(cell_type=ct, model=model, sign=sign, pattern=pname,
                                 n_seqlets=n, width_raw=pfm.shape[0], width_trim=b - a,
                                 ic_total=float(ic(pfm[a:b]).sum()), key=key))
    print(f"  {ct:26s} {model:18s} {sum(1 for r in rows if r['cell_type']==ct):>4d} patterns")

import csv
with open(f"{OUT}/g1_patterns.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
np.savez_compressed(f"{OUT}/g1_pfms.npz", **pfms)
print(f"\n{len(rows)} patterns across {len({r['cell_type'] for r in rows})} cell types")
print(f"  positive {sum(1 for r in rows if r['sign']=='pos_patterns')}, "
      f"negative {sum(1 for r in rows if r['sign']=='neg_patterns')}")
print(f"  seqlets total {sum(r['n_seqlets'] for r in rows):,}")
print(f"wrote {OUT}/g1_patterns.csv and g1_pfms.npz")
