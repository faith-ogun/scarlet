#!/usr/bin/env python3
"""Rebuild the 528-row variant-enrichment screen on MEASURED accessibility breadth. Part of the SCARLET analysis code (05_peaks_and_differential_accessibility). Paths are placeholders; see the repository README."""
import collections
import csv
import os
import sys

import numpy as np

ROOT = "/path/to/scarlet"
CONS = f"{ROOT}/analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
VDIR = f"{ROOT}/analysis/layer5_gwas/data"
RELEASED = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812/layer5_exact_v627812.csv"
OUT = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812/l5_measured_breadth_screen.csv"
NPERM, SEED = 20000, 1

TRAITS = {"fachal_overall": "fachal_overall.bed", "fachal_strong": "fachal_strong.bed",
          "fachal_ERpos": "fachal_ERpos.bed", "fachal_ERneg": "fachal_ERneg.bed",
          "fachal_ERneutral": "fachal_ERneutral.bed",
          "gwascat_overall": "gwas_breast_overall.bed",
          "gwascat_ERpos": "gwas_breast_ERpos.bed", "gwascat_ERneg": "gwas_breast_ERneg.bed"}


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def bh(pv):
    n = len(pv)
    o = sorted(range(n), key=lambda i: pv[i])
    q = [0.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(o), start=1):
        prev = min(prev, pv[i] * n / (n - rank + 1))
        q[i] = prev
    return q


def main():
    rng = np.random.default_rng(SEED)
    keys, breadth = [], []
    for r in csv.DictReader(open(need(BREADTH))):
        keys.append((r["seqnames"], int(r["start"]), int(r["end"])))
        breadth.append(int(r["breadth"]))
    pos = {k: i for i, k in enumerate(keys)}
    npk = len(keys)
    breadth = np.array(breadth)
    strat = np.digitize(breadth, [1, 2, 3, 5, 9, 17])
    pre = {s: (strat == s) for s in np.unique(strat)}
    sn = {s: int(m.sum()) for s, m in pre.items()}
    print(f"{npk:,} peaks, measured breadth median {int(np.median(breadth))} of 23, "
          f"{len(pre)} strata")

    fg = collections.defaultdict(set)
    for r in csv.DictReader(open(need(CONS))):
        i = pos.get((r["seqnames"], int(r["start"]), int(r["end"])))
        if i is not None:
            fg[(r["layer"], r["group"], r["direction"])].add(i)
    released = {r["set"]: r for r in csv.DictReader(open(need(RELEASED)))}
    want = sorted({s for s in {k.rsplit(" | ", 0)[0] for k in released}})
    name_of = {}
    for s in released:
        p = [x.strip() for x in s.split("|")]
        if len(p) == 3:
            name_of[(p[0], p[1], p[2])] = s
    fgs = [k for k in fg if k in name_of]
    print(f"{len(fgs)} foregrounds reconstructed and matched to released names")

    bystart = collections.defaultdict(list)
    for (c, s, e), i in pos.items():
        bystart[c].append((s, e, i))
    for c in bystart:
        bystart[c].sort()
    carry = {}
    for tr, fn in TRAITS.items():
        m = np.zeros(npk, dtype=bool)
        nv = 0
        for line in open(need(f"{VDIR}/{fn}")):
            p = line.split()
            if len(p) < 3:
                continue
            nv += 1
            c, vs, ve = p[0], int(p[1]), int(p[2])
            for s, e, i in bystart.get(c, []):
                if s <= ve <= e:  # peaks are 1-based closed, variant at BED end
                    m[i] = True
        carry[tr] = m
        print(f"  {tr:<18} {nv:>6,} variants -> {int(m.sum()):>5,} peaks")

    rows, ps = [], []
    for k in sorted(fgs):
        sm = np.zeros(npk, dtype=bool)
        sm[list(fg[k])] = True
        n = int(sm.sum())
        for tr in TRAITS:
            hm = carry[tr]
            obs = int((sm & hm).sum())
            exp = 0.0
            draws = np.zeros(NPERM, dtype=np.int64)
            for s in pre:
                ns = int((pre[s] & sm).sum())
                if ns == 0:
                    continue
                good = int((pre[s] & hm).sum())
                if good == 0:
                    continue
                exp += ns * good / sn[s]
                draws += rng.hypergeometric(good, sn[s] - good, min(ns, sn[s]), size=NPERM)
            p = (1 + int((draws >= obs).sum())) / (NPERM + 1)
            rows.append(dict(set=name_of[k], trait=tr, n_regions=n, observed=obs,
                             exp_measured=round(exp, 3),
                             fold_measured=round(obs / exp, 3) if exp > 0 else float("nan"),
                             p_measured=p))
            ps.append(p)
    for r, q in zip(rows, bh(ps)):
        r["padj_measured"] = q

    nclear = sum(1 for r in rows if r["padj_measured"] <= 0.05)
    print("\n" + "=" * 96)
    print("P20 RESULT: the 528-row screen under MEASURED accessibility breadth")
    print("=" * 96)
    print(f"\n  {len(rows)} tests; {nclear} clear BH 0.05.")
    print(f"  For comparison, the released screen: 30 clear the uniform null and 4 clear the")
    print(f"  DAR-set-membership breadth null.\n")
    hits = sorted([r for r in rows if r["padj_measured"] <= 0.05], key=lambda r: r["padj_measured"])
    print(f"  {'foreground':<48}{'trait':<17}{'n':>7}{'obs':>5}{'exp':>8}{'fold':>7}{'padj':>9}")
    for r in hits:
        print(f"  {r['set'][:47]:<48}{r['trait']:<17}{r['n_regions']:>7,}{r['observed']:>5}"
              f"{r['exp_measured']:>8.1f}{r['fold_measured']:>7.2f}{r['padj_measured']:>9.4f}")

    rel4 = {(r["set"], r["trait"]) for r in released.values()
            if r["padj_breadth"] and float(r["padj_breadth"]) <= 0.05}
    # released is keyed by set only, so re-read properly for the pairwise comparison
    rel4 = set()
    for r in csv.DictReader(open(RELEASED)):
        if r["padj_breadth"] and float(r["padj_breadth"]) <= 0.05:
            rel4.add((r["set"], r["trait"]))
    new = {(r["set"], r["trait"]) for r in hits}
    print(f"\n  released breadth-null survivors: {len(rel4)}")
    for s, t in sorted(rel4):
        print(f"    {'KEPT  ' if (s,t) in new else 'LOST  '}{s} x {t}")
    gained = new - rel4
    print(f"  newly clearing under measured breadth: {len(gained)}")
    for s, t in sorted(gained):
        print(f"    NEW   {s} x {t}")

    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in sorted(rows, key=lambda r: r["p_measured"]):
            w.writerow(r)
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
