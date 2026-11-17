#!/usr/bin/env python3
"""Retest the third Layer 3 negative: does measured contact tell a stable link from a flipping one?. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import collections
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from abc_yost_stage3_dense import ARM, NPZ, OUT, Contact, need

ROOT = "/path/to/scarlet"
A8 = f"{ROOT}/analysis/layer3_peak2gene/outputs/a8_circularity"
PAIRED = f"{A8}/a8_paired_r_Luminal.csv"
IDXP = f"{A8}/a8_idxATAC_to_peak.csv"
IDXG = f"{A8}/a8_idxRNA_to_gene.csv"
STRATA = [(10_000, 50_000), (50_000, 100_000), (100_000, 200_000),
          (200_000, 350_000), (350_000, 500_000)]


def mwu_z(a, b):
    """Mann-Whitney U as a normal z. Ties get mid-ranks, which matters: contact has many zeros."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    n1, n2 = len(a), len(b)
    if n1 < 10 or n2 < 10:
        return float("nan")
    allv = np.concatenate([a, b])
    order = np.argsort(allv, kind="mergesort")
    ranks = np.empty(len(allv), float)
    sv = allv[order]
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    r1 = ranks[:n1].sum()
    u1 = r1 - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2
    _, tc = np.unique(allv, return_counts=True)
    tie = (tc ** 3 - tc).sum()
    n = n1 + n2
    sd = np.sqrt(n1 * n2 / 12 * ((n + 1) - tie / (n * (n - 1))))
    return float((u1 - mu) / sd) if sd else float("nan")


def main():
    print("=" * 96)
    print("Layer 3 retest: is a sign-stable link a more contacted one?")
    print("=" * 96)

    peak = {}
    for r in csv.DictReader(open(need(IDXP))):
        peak[int(r["idxATAC"])] = (r["seqnames"], int(r["start"]), int(r["end"]))
    gene = {}
    for r in csv.DictReader(open(need(IDXG))):
        gene[int(r["idxRNA"])] = (r["chr"], int(r["tss"]), r["gene"])
    print(f"\nindex maps: {len(peak):,} peaks, {len(gene):,} genes")
    if len(peak) != 627_812:
        sys.exit(f"peak map has {len(peak):,} rows, expected 627,812; refusing to join")

    ct = Contact(NPZ, ARM)
    BIN = ct.res

    stable, flipped = [], []
    nrow = unres = offchr = 0
    for r in csv.DictReader(open(need(PAIRED))):
        nrow += 1
        try:
            ia, ig = (int(x) for x in r["key"].split("_"))
            rc = float(r["r_ct"])
        except ValueError:
            unres += 1
            continue
        p, g = peak.get(ia), gene.get(ig)
        if p is None or g is None:
            unres += 1
            continue
        c, s, e = p
        gc, t, _ = g
        if gc != c:
            offchr += 1
            continue
        d = abs((s + e) // 2 - t)
        if d < 10_000 or d > 500_000:
            continue
        k, _ = ct.get(c, s // BIN, t // BIN)
        (flipped if rc < 0 else stable).append((d, k))
    print(f"{nrow:,} paired rows; {unres:,} unresolvable, {offchr:,} cross-chromosome")
    print(f"in the 10-250 kb window: {len(stable):,} keep their sign within Luminal, "
          f"{len(flipped):,} flip negative "
          f"({100 * len(flipped) / max(len(stable) + len(flipped), 1):.1f}%)")

    print("\n" + "=" * 96)
    print("Measured contact, sign-stable against sign-flipping, at matched distance")
    print("=" * 96)
    print(f"  {'distance':<14}{'stable n':>10}{'median':>10}{'flip n':>9}{'median':>10}"
          f"{'ratio':>8}{'MWU z':>9}")
    rows = []
    for a, b in STRATA:
        S = np.array([k for d, k in stable if a <= d < b])
        F = np.array([k for d, k in flipped if a <= d < b])
        if len(S) < 50 or len(F) < 50:
            continue
        ms, mf = float(np.median(S)), float(np.median(F))
        z = mwu_z(S, F)
        ratio = ms / mf if mf else float("nan")
        print(f"  {a//1000}-{b//1000} kb{'':<5}{len(S):>10,}{ms:>10.3f}{len(F):>9,}"
              f"{mf:>10.3f}{ratio:>8.2f}{z:>9.1f}")
        rows.append((f"{a//1000}-{b//1000} kb", len(S), ms, len(F), mf, ratio, z))

    sig = [r for r in rows if abs(r[6]) > 3]
    up = [r for r in sig if r[6] > 0]
    print(f"\n  strata with |z| > 3: {len(sig)} of {len(rows)}; "
          f"{len(up)} favour the sign-stable links")
    if len(up) == len(rows) and rows:
        print("\n  POSITIVE. Sign-stable links are the more contacted ones at every distance, so")
        print("  the 19.8% that flip are a separable subpopulation and the link set can be")
        print("  filtered on contact rather than on correlation strength alone.")
    elif not sig:
        print("\n  NEGATIVE. At matched distance a link that keeps its sign within Luminal is no")
        print("  more in physical contact than one that flips. Contact does not separate them, so")
        print("  the recorded finding stands and the flipping 19.8% cannot be filtered out this")
        print("  way. Sign stability is about which cells were pooled, not about the chromatin.")
    else:
        print("\n  MIXED. Report per stratum rather than as one number.")

    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/l3_retest_signflip_contact.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["stratum", "n_stable", "median_contact_stable", "n_flipped",
                    "median_contact_flipped", "ratio", "mwu_z"])
        for r_ in rows:
            w.writerow([r_[0], r_[1], round(r_[2], 4), r_[3], round(r_[4], 4),
                        round(r_[5], 4), round(r_[6], 3)])
    print(f"\nwrote {OUT}/l3_retest_signflip_contact.csv")


if __name__ == "__main__":
    main()
