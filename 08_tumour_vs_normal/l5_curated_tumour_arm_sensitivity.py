#!/usr/bin/env python3
"""Does the luminal risk enrichment hold when the tumour arm is curated tumour only? (27 Nov 2026)

    python3 analysis/layer5_gwas/scripts/l5_curated_tumour_arm_sensitivity.py <curated_dir>

<curated_dir> holds the DAR files of job 5503276 (layer4b_percelltype_v627812_curated.R), copied from
MeluXina: Layer4b_<state>_(Tumour|Normal)_DARs.csv. The released sets are the annotated files the
copy-clean rerun reads.

WHAT IS COMPARED. The released per-state contrasts counted the five HTAN WUSTL samples of unrecorded
tissue in the tumour arm. The curated rerun drops them. For Luminal and Normal_Myoepithelial, gained
and lost, this reports:
  - the size of each set and its overlap with the released set;
  - the breadth-matched enrichment for the three Fachal et al. sets (strong-signal, ER-positive, all
    credible), over all peaks and over the copy-clean universe.

THE METHOD IS THE PROJECT'S, UNCHANGED. Strata, seed, draws and the stratified exact null are those of
l5_measured_breadth_screen.py; the copy-gain flag is the one in l5_copyclean_rerun.py (built from
curated tumour samples, so it is the same for both runs). Before reading the curated sets, the script
reproduces the released numbers (12 against 2.471 strong-signal; 9 against 2.02 copy-clean) and stops
if it cannot. p values here are nominal: one sensitivity check, not part of the 528-test family.
"""
import collections
import csv
import os
import sys

import numpy as np
import pandas as pd

ROOT = "/path/to/scarlet"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
VDIR = f"{ROOT}/analysis/layer5_gwas/data"
CNV = f"{ROOT}/analysis/cnv_malignancy/outputs"
ANN = f"{ROOT}/analysis/layer4_tumour_normal/outputs/annotated"
OUT = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812/l5_curated_tumour_arm_sensitivity.csv"
BIN = 1_000_000
NPERM, SEED = 20000, 1
CUR = "TissueType_curated__SEE_README_whitelist_is_source_of_truth"
TRAITS = {"fachal_strong": "fachal_strong.bed", "fachal_ERpos": "fachal_ERpos.bed",
          "fachal_overall": "fachal_overall.bed"}
ARMS = {"Luminal": ("Luminal", "Tumour"), "Normal_Myoepithelial": ("Normal_Myoepithelial", "Tumour")}


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def main():
    cur_dir = sys.argv[1] if len(sys.argv) > 1 else sys.exit("give the folder of curated DAR files")
    rng = np.random.default_rng(SEED)
    keys, breadth = [], []
    for r in csv.DictReader(open(need(BREADTH))):
        keys.append((r["seqnames"], int(r["start"]), int(r["end"])))
        breadth.append(int(r["breadth"]))
    pos = {k: i for i, k in enumerate(keys)}
    npk = len(keys)
    strat = np.digitize(np.array(breadth), [1, 2, 3, 5, 9, 17])

    # copy-gain flag per arm, exactly as l5_copyclean_rerun.py
    cc = pd.read_csv(need(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"))
    meta = pd.read_csv(need(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"))
    meta["tissue"] = (meta[CUR].fillna("").str.strip().replace("", pd.NA).fillna(meta["TissueType"].str.strip()))
    cc["tissue"] = cc["Sample"].map(dict(zip(meta.Sample, meta.tissue)))
    prof = list(csv.DictReader(open(need(f"{CNV}/cnv_persample_pseudobulk_v4.csv"))))
    cols = [c for c in prof[0] if c not in ("coordkey", "seq", "start")]
    clean = {}
    for arm, (ct, ti) in ARMS.items():
        smp = set(cc.loc[(cc.celltype_v3 == ct) & (cc.tissue == ti), "Sample"])
        cs = [c for c in cols if c in smp]
        kk, vv = [], []
        for r in prof:
            x = [float(r[c]) for c in cs if r[c] not in ("", "NA")]
            if x:
                vv.append(float(np.mean(x)))
                kk.append((r["seq"], int(r["start"]) // BIN))
        v = np.array(vv)
        med = float(np.median(v))
        thr = med + 3 * float(np.median(np.abs(v - med)) * 1.4826)
        gained = {k for k, val in zip(kk, vv) if val > thr}
        clean[arm] = ~np.array([(c, s // BIN) in gained for c, s, _ in keys])

    bystart = collections.defaultdict(list)
    for (c, s, e), i in pos.items():
        bystart[c].append((s, e, i))
    for c in bystart:
        bystart[c].sort()
    carry = {}
    for tr, fn in TRAITS.items():
        m = np.zeros(npk, dtype=bool)
        for line in open(need(f"{VDIR}/{fn}")):
            p = line.split()
            if len(p) < 3:
                continue
            c, ve = p[0], int(p[2])
            for s, e, i in bystart.get(c, []):
                if s <= ve <= e:
                    m[i] = True
        carry[tr] = m

    def screen(idx, hm, universe):
        sm = np.zeros(npk, dtype=bool)
        sm[idx] = True
        sm &= universe
        obs, exp = int((sm & hm).sum()), 0.0
        draws = np.zeros(NPERM, dtype=np.int64)
        for s in np.unique(strat):
            st = (strat == s) & universe
            ns = int((st & sm).sum())
            if ns == 0:
                continue
            good, tot = int((st & hm).sum()), int(st.sum())
            if good == 0:
                continue
            exp += ns * good / tot
            draws += rng.hypergeometric(good, tot - good, min(ns, tot), size=NPERM)
        p = (1 + int((draws >= obs).sum())) / (NPERM + 1)
        return int(sm.sum()), obs, exp, (obs / exp if exp > 0 else float("nan")), p

    def load(path):
        d = pd.read_csv(need(path))
        idx = [pos.get((c, int(s), int(e))) for c, s, e in zip(d.seqnames, d.start, d.end)]
        miss = sum(i is None for i in idx)
        if miss:
            sys.exit(f"{os.path.basename(path)}: {miss} regions not in the peak table")
        return np.array(idx)

    rel = {(a, d): load(f"{ANN}/Layer4b_{a}_{f}_DARs_annotated.csv")
           for a in ARMS for d, f in (("gained", "Tumour"), ("lost", "Normal"))}
    cur = {(a, d): load(f"{cur_dir}/Layer4b_{a}_{f}_DARs.csv")
           for a in ARMS for d, f in (("gained", "Tumour"), ("lost", "Normal"))}

    allp = np.ones(npk, dtype=bool)
    chk = screen(rel[("Luminal", "gained")], carry["fachal_strong"], allp)
    chk2 = screen(rel[("Luminal", "gained")], carry["fachal_strong"], clean["Luminal"])
    if (chk[0], chk[1], round(chk[2], 3)) != (1832, 12, 2.471) or (chk2[0], chk2[1], round(chk2[2], 2)) != (1550, 9, 2.02):
        sys.exit(f"cannot reproduce the released numbers: {chk[:3]} {chk2[:3]}")
    print("released numbers reproduced: 12 of 1,832 against 2.471; copy-clean 9 of 1,550 against 2.02\n")

    rows = []
    for (a, d) in sorted(rel):
        r_, c_ = set(rel[(a, d)].tolist()), set(cur[(a, d)].tolist())
        print(f"{a} {d}: released {len(r_):,}, curated {len(c_):,}, shared {len(r_ & c_):,} "
              f"({100 * len(r_ & c_) / max(len(r_), 1):.1f}% of released kept; Jaccard "
              f"{len(r_ & c_) / max(len(r_ | c_), 1):.3f})")
        for tr in TRAITS:
            for run, idx in (("released", rel[(a, d)]), ("curated", cur[(a, d)])):
                for lab, uni in (("all peaks", allp), ("copy-clean", clean[a])):
                    n, obs, exp, fold, p = screen(idx, carry[tr], uni)
                    rows.append(dict(state=a, direction=d, trait=tr, run=run, universe=lab, n=n,
                                     observed=obs, expected=round(exp, 3), fold=round(fold, 3),
                                     p_nominal=p, shared_with_released=len(r_ & c_)))
                    print(f"   {tr:<15}{run:<10}{lab:<11}{n:>7,}{obs:>5}{exp:>8.2f}{fold:>7.2f}  p {p:.4f}")
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
