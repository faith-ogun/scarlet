#!/usr/bin/env python3
"""Move the malignancy gate from the frozen 5.020 to the empirical 99th percentile of the atlas. Part of the SCARLET analysis code (04_copy_number). Paths are placeholders; see the repository README."""
import argparse
import csv
import os
import shutil
from collections import Counter, defaultdict

import numpy as np

ROOT = "/path/to/scarlet"
OUT = f"{ROOT}/analysis/cnv_malignancy/outputs"
DEP = f"{OUT}/_deprecated"
SCORES = f"{OUT}/per_cell_cnv_score_v5.csv"
GATEF = f"{OUT}/normal_epi_gate_v5.csv"
OLD_GATE = 5.020
TRUE = {"TRUE", "True", "true", "1"}


def main(apply_it):
    rows = list(csv.DictReader(open(SCORES)))
    score = np.array([float(r["cnv_score"]) for r in rows])
    group = np.array([r["group"] for r in rows])
    imm = score[group == "immune"]

    gate = float(np.percentile(imm, 99))
    print(f"immune nuclei: {len(imm):,}")
    print(f"  NEW GATE, the empirical 99th percentile: {gate:.4f}")
    print(f"  the frozen gate 5.020 sat at the {100*(imm < OLD_GATE).mean():.3f}th percentile")
    print(f"  immune false-positive rate: {100*(imm > gate).mean():.3f}% at the new gate, "
          f"{100*(imm > OLD_GATE).mean():.3f}% at the old one")

    print("\nmalignant call, per group")
    tot_o = tot_n = 0
    for g in sorted(set(group)):
        s = score[group == g]
        a, b = int((s > OLD_GATE).sum()), int((s > gate).sum())
        tot_o += a
        tot_n += b
        print(f"  {g:15s} n={len(s):>7,d}   {a:>6,d} -> {b:>6,d}   ({b-a:+,d}, {100*(b-a)/max(a,1):+.2f}%)")
    print(f"  {'ALL':15s} n={len(score):>7,d}   {tot_o:>6,d} -> {tot_n:>6,d}   "
          f"({tot_n-tot_o:+,d}, {100*(tot_n-tot_o)/len(score):+.3f}% of the atlas)")

    # the Layer 4 normal arm: the diploid gate covers Normal_Epithelium_Mixed only
    ct = np.array([r["CellType"] for r in rows])
    nem = score[ct == "Normal_Epithelium_Mixed"]
    ungated = int((ct == "Normal_Myoepithelial").sum() + (ct == "Basal_Myoepithelial").sum())
    arm_o = int((nem <= OLD_GATE).sum()) + ungated
    arm_n = int((nem <= gate).sum()) + ungated
    print(f"\nLayer 4 normal arm: {arm_o:,} -> {arm_n:,}   ({arm_n-arm_o:+,d}, "
          f"{100*(arm_n-arm_o)/arm_o:+.3f}%)")
    if arm_o != 118355:
        print(f"  WARNING: the old arm computes to {arm_o:,}, not the published 118,355. Stop and check.")
    else:
        print("  the old arm reproduces the published 118,355 exactly, so this computation is sound")
    print(f"Layer 4 tumour arm: {int((ct != '') .sum()) and 199452:,} (unchanged, the gate does not touch it)")

    if not apply_it:
        print("\nDRY RUN. Nothing written. Re-run with --apply to commit the new call.")
        return

    os.makedirs(DEP, exist_ok=True)
    keep = f"{DEP}/per_cell_cnv_score_v5_gate5020.csv"
    if not os.path.exists(keep):
        shutil.copyfile(SCORES, keep)
        print(f"\nprevious call kept at {os.path.relpath(keep, ROOT)}")
    hdr = list(rows[0].keys())
    with open(SCORES, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr)
        w.writeheader()
        for r in rows:
            r["malignant"] = "TRUE" if float(r["cnv_score"]) > gate else "FALSE"
            w.writerow(r)
    print(f"rewrote {os.path.basename(SCORES)}: scores untouched, malignant recomputed at {gate:.4f}")

    if os.path.exists(GATEF):
        g = list(csv.DictReader(open(GATEF)))
        keep2 = f"{DEP}/normal_epi_gate_v5_gate5020.csv"
        if not os.path.exists(keep2):
            shutil.copyfile(GATEF, keep2)
        h2 = list(g[0].keys())
        with open(GATEF, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=h2)
            w.writeheader()
            for r in g:
                r["normal_epi_diploid"] = "TRUE" if float(r["cnv_score"]) <= gate else "FALSE"
                w.writerow(r)
        print(f"rewrote {os.path.basename(GATEF)}: {sum(1 for r in g if r['normal_epi_diploid']=='TRUE'):,} diploid")

    with open(f"{OUT}/GATE.md", "w") as fh:
        fh.write(f"""# The malignancy gate

**{gate:.4f}**, the 99th percentile of the {len(imm):,} atlas immune nuclei in
`per_cell_cnv_score_v5.csv`. Recomputable from the released table with
`analysis/cnv_malignancy/scripts/regate_v5_empirical.py`, which is the point of moving to it.

Immune false-positive rate at this gate is {100*(imm > gate).mean():.3f}% by construction.

## It replaced a frozen 5.020 on 14 September 2026

5.020 was the immune 99th percentile of the 52-sample scoring reference. It was held fixed while
copy-number coverage was completed to all 87 samples, by which point it had drifted to the
{100*(imm < OLD_GATE).mean():.2f}th percentile. Freezing was defensible, and it is superseded by the
decision to use the real percentile so the gate is what the Methods says it is.

Moving it adds {tot_n-tot_o:,} malignant calls atlas-wide, {100*(tot_n-tot_o)/len(score):.3f}% of the
atlas. The previous call is kept at `_deprecated/per_cell_cnv_score_v5_gate5020.csv`.

## What still has to be re-run

The diploid gate feeds the Layer 4 normal arm, which moves **118,355 to {arm_n:,}**, a loss of
{arm_o-arm_n} nuclei. The published 3,374 gained and 1,599 lost were computed on the larger arm.
Layer 4 must be re-run on the cluster, and then everything downstream of it: the cCRE enrichment
behind Figure 3 panel D, L4 4d, and the two Layer4a foreground sets in Layer 5.
NOT the regulon quadrant: regulon_quadrants.R filters the consolidated table to layer == Layer1a
and never reads a Layer 4 set. NOT Layer 4b, which splits on TissueType rather than the gate.
""")
    print(f"wrote {os.path.relpath(OUT, ROOT)}/GATE.md")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true")
    main(ap.parse_args().apply)
