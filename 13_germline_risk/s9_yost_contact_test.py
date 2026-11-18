#!/usr/bin/env python3
"""Section 9: does inherited risk reach its targets by lineage, in PRIMARY breast tumours?. Part of the SCARLET analysis code (13_germline_risk). Paths are placeholders; see the repository README."""
import collections
import csv
import gzip
import math
import os
import sys

import numpy as np
from scipy import stats

ROOT = "/path/to/scarlet"
LOOPS = f"{ROOT}/hpc/FERR/yost_local/TCGA_HiChIP_FitHiChIP_interactions_CNV_corrected_norm_counts.txt.gz"
COLMAP = f"{ROOT}/hpc/FERR/data_meta/yost_column_map.csv"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
VDIR = f"{ROOT}/analysis/layer5_gwas/data"
OUTD = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812"
BIN, SEED = 10_000, 1


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def main():
    rng = np.random.default_rng(SEED)
    cmap = list(csv.DictReader(open(need(COLMAP))))
    lum = [r["matrix_column"] for r in cmap if r["lineage"] == "luminal"]
    bas = [r["matrix_column"] for r in cmap if r["lineage"] == "basal"]
    print("=" * 100)
    print("SECTION 9: LINEAGE-MATCHED CONTACT AT RISK ELEMENTS, PRIMARY BREAST TUMOURS")
    print("=" * 100)
    print(f"\n  {len(lum)} luminal tumours, {len(bas)} basal. HER2 excluded at n = 1.")

    keys, breadth = [], []
    for r in csv.DictReader(open(need(BREADTH))):
        keys.append((r["seqnames"], int(r["start"]), int(r["end"])))
        breadth.append(int(r["breadth"]))
    pos = {k: i for i, k in enumerate(keys)}
    breadth = np.array(breadth)
    npk = len(keys)

    bystart = collections.defaultdict(list)
    for (c, s, e), i in pos.items():
        bystart[c].append((s, e, i))
    for c in bystart:
        bystart[c].sort()
    carry = {}
    for tr, fn in (("ERpos", "fachal_ERpos.bed"), ("ERneg", "fachal_ERneg.bed")):
        m = np.zeros(npk, dtype=bool)
        for line in open(need(f"{VDIR}/{fn}")):
            p = line.split()
            if len(p) < 3:
                continue
            c, vs, ve = p[0], int(p[1]), int(p[2])
            for s, e, i in bystart.get(c, []):
                if s <= ve <= e:  # peaks are 1-based closed, variant at BED end
                    m[i] = True
        carry[tr] = m
        print(f"  {tr} credible causal variants land in {int(m.sum())} peaks")
    anyccv = carry["ERpos"] | carry["ERneg"]

    # peak -> 10 kb anchor bin
    peakbin = {}
    for (c, s, e), i in pos.items():
        peakbin.setdefault((c, s // BIN), []).append(i)

    print(f"\n  reading {os.path.basename(LOOPS)} ...")
    hdr = None
    lum_i = bas_i = None
    strength_l = np.zeros(npk)
    strength_b = np.zeros(npk)
    nloop = np.zeros(npk, dtype=int)
    n = 0
    with gzip.open(need(LOOPS), "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = p
                idx = {c: j for j, c in enumerate(hdr)}
                lum_i = [idx[c] for c in lum]
                bas_i = [idx[c] for c in bas]
                continue
            n += 1
            try:
                vl = sum(float(p[j]) for j in lum_i) / len(lum_i)
                vb = sum(float(p[j]) for j in bas_i) / len(bas_i)
            except ValueError:
                continue
            for c, s in ((p[0], int(p[1])), (p[3], int(p[4]))):
                for i in peakbin.get((c, s // BIN), ()):
                    strength_l[i] += vl
                    strength_b[i] += vb
                    nloop[i] += 1
    print(f"  {n:,} loops read; {int((nloop > 0).sum()):,} of {npk:,} peaks sit at >= 1 anchor")

    testable = nloop > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.log2((strength_l + 1.0) / (strength_b + 1.0))

    def describe(name, mask):
        m = mask & testable
        return name, int(m.sum()), float(np.median(ratio[m])) if m.sum() else float("nan"), m

    print("\n" + "=" * 100)
    print("THE TEST: luminal-to-basal contact ratio, ER-positive risk elements against ER-negative")
    print("=" * 100)
    _, n_pos, med_pos, m_pos = describe("ERpos", carry["ERpos"] & ~carry["ERneg"])
    _, n_neg, med_neg, m_neg = describe("ERneg", carry["ERneg"] & ~carry["ERpos"])
    _, n_ctl, med_ctl, m_ctl = describe("control", ~anyccv)
    print(f"  ER-positive-only risk elements at an anchor: {n_pos}")
    print(f"  ER-negative-only risk elements at an anchor: {n_neg}")
    print(f"  control peaks carrying no CCV at an anchor:  {n_ctl:,}")
    if n_pos < 5 or n_neg < 5:
        print("\n  TOO FEW TESTABLE ELEMENTS. Stopping rather than reporting a statistic on this.")
        return
    print(f"\n  median log2(luminal / basal) contact:")
    print(f"    ER-positive elements  {med_pos:+.4f}")
    print(f"    ER-negative elements  {med_neg:+.4f}")
    print(f"    all non-CCV peaks     {med_ctl:+.4f}   (the technical baseline)")
    u = stats.mannwhitneyu(ratio[m_pos], ratio[m_neg], alternative="greater")
    print(f"\n  ER-positive vs ER-negative, one-sided Mann-Whitney (ERpos higher):")
    print(f"    U = {u.statistic:.0f}, p = {u.pvalue:.4g}")
    print(f"    difference in medians = {med_pos - med_neg:+.4f}")

    # breadth-matched controls, so each class is placed against a background too
    print("\n  against breadth-matched non-CCV controls, 2,000 resamples each:")
    strat = np.digitize(breadth, [1, 2, 3, 5, 9, 17])
    for nm, m in (("ER-positive", m_pos), ("ER-negative", m_neg)):
        obs = float(np.median(ratio[m]))
        draws = []
        for _ in range(2000):
            picks = []
            for s in np.unique(strat[m]):
                k = int((strat[m] == s).sum())
                pool = np.where((strat == s) & m_ctl)[0]
                if len(pool) and k:
                    picks.append(rng.choice(pool, size=k, replace=True))
            if picks:
                draws.append(np.median(ratio[np.concatenate(picks)]))
        draws = np.array(draws)
        pv = (1 + int((np.abs(draws - draws.mean()) >= abs(obs - draws.mean())).sum())) / (len(draws) + 1)
        print(f"    {nm:<12} observed {obs:+.4f}  matched-control mean {draws.mean():+.4f}  "
              f"two-sided p = {pv:.4f}")

    out = f"{OUTD}/s9_yost_contact.csv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["class", "n_elements", "median_log2_lum_over_basal"])
        w.writerow(["ERpos", n_pos, round(med_pos, 5)])
        w.writerow(["ERneg", n_neg, round(med_neg, 5)])
        w.writerow(["control_noCCV", n_ctl, round(med_ctl, 5)])
    print(f"\nwrote {os.path.relpath(out, ROOT)}")

    # PER-ELEMENT VALUES, added 30 September 2026 so a figure can draw the distribution rather
    # than three medians. The script already computes every number below; it only ever printed
    # them. The two risk classes are written in full because they are 183 and 79 rows. The
    # control arm is 564,519 rows, so it is written as the histogram the panel needs rather than
    # as a subsample: a seeded subsample would put a sampling artefact into a published figure.
    elem = f"{OUTD}/s9_yost_contact_elements.csv"
    with open(elem, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["peak", "class", "log2_lum_over_basal"])
        for nm, m in (("ERpos", m_pos), ("ERneg", m_neg)):
            for i in np.where(m)[0]:
                c, s, e = keys[i]
                w.writerow([f"{c}:{s}-{e}", nm, round(float(ratio[i]), 6)])
    print(f"wrote {os.path.relpath(elem, ROOT)}   {n_pos + n_neg} risk elements")

    edges = np.linspace(-4.0, 4.0, 161)
    counts, _ = np.histogram(ratio[m_ctl], bins=edges)
    hist = f"{OUTD}/s9_yost_contact_control_hist.csv"
    with open(hist, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["bin_lo", "bin_hi", "count"])
        for lo, hi, ct in zip(edges[:-1], edges[1:], counts):
            w.writerow([round(float(lo), 4), round(float(hi), 4), int(ct)])
    print(f"wrote {os.path.relpath(hist, ROOT)}   {int(counts.sum()):,} of {n_ctl:,} control "
          f"elements inside [-4, 4]")
    print("=" * 100)


if __name__ == "__main__":
    main()
