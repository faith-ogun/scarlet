#!/usr/bin/env python3
"""Does measured contact carry ANYTHING beyond its own distance profile?. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import bisect
import collections
import csv
import gzip
import os
import sys

import numpy as np
from sklearn.metrics import average_precision_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from abc_yost_stage3_dense import ACT, OUT, need, pl

ROOT = "/path/to/scarlet"
N_PERM = 200
SEED = 20260917
DIST_BIN = 25_000          # width of the stratum within which contact values are exchanged


def build():
    """Rebuild P24 stage 3's candidate table, keeping distance, activity and contact per pair.

    Deliberately re-derived here rather than importing a helper, because stage 3 does its loading
    inline in main(). The loaders below are copied from it unchanged so the candidate set, the
    positives and the distal rule are identical and the AUPRCs are directly comparable.
    """
    import abc_yost_stage3_dense as S

    peaks, A_h3k = [], []
    for r in csv.DictReader(open(need(ACT))):
        peaks.append((r["seqnames"], int(r["start"]), int(r["end"])))
        A_h3k.append(float(r["h3k27ac_luminal"]))
    A_h3k = np.array(A_h3k)
    bychr = collections.defaultdict(list)
    for i, (c, s_, e_) in enumerate(peaks):
        bychr[c].append((s_, e_, i))
    for c in bychr:
        bychr[c].sort()
    pstart = {c: [x[0] for x in v] for c, v in bychr.items()}

    ct = S.Contact(S.NPZ, S.ARM)
    BINSZ = ct.res

    tss = {r["symbol"]: (r["chr"], int(r["tss"])) for r in csv.DictReader(open(need(S.TSS)))}
    gname, eg = {}, set()
    with gzip.open(need(S.EGENES), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gname[r["gene_id"]] = r["gene_name"]
            try:
                if float(r["qval"]) <= 0.05:
                    eg.add(r["gene_name"])
            except (ValueError, KeyError):
                pass
    genes = sorted(eg & set(tss))

    pos = collections.defaultdict(set)
    with gzip.open(need(S.EQTL), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = gname.get(r["gene_id"])
            if g is None or g not in tss:
                continue
            v = r["variant_id"].split("_")
            if len(v) < 2:
                continue
            c, bp = v[0], int(v[1])
            St = pstart.get(c)
            if not St:
                continue
            j = bisect.bisect_right(St, bp) - 1
            while j >= 0 and bychr[c][j][0] >= bp - 2000:
                s_, e_, i = bychr[c][j]
                if s_ <= bp < e_:
                    pos[g].add(i)
                    break
                j -= 1

    y, dist, kr, act, gene_of = [], [], [], [], []
    for g in genes:
        c, t = tss[g]
        St = pstart.get(c)
        if not St:
            continue
        lo, hi = bisect.bisect_left(St, t - S.WIN), bisect.bisect_right(St, t + S.WIN)
        cand = bychr[c][lo:hi]
        if not cand:
            continue
        tb = t // BINSZ
        P = pos.get(g, set())
        for s_, e_, i in cand:
            d = (s_ + e_) // 2 - t
            if abs(d) < 10_000:
                continue
            k, _rw = ct.get(c, s_ // BINSZ, tb)
            y.append(1 if i in P else 0)
            dist.append(abs(d))
            kr.append(k)
            act.append(A_h3k[i])
            gene_of.append(g)
    return (np.array(y), np.array(dist, float), np.array(kr, float),
            np.array(act, float), np.array(gene_of))


def abc_auprc(y, act, contact, gene_of):
    """ABC = activity x contact, normalised within each gene's neighbourhood, then scored."""
    num = act * contact
    denom = {}
    for g, v in zip(gene_of, num):
        denom[g] = denom.get(g, 0.0) + v
    s = np.array([num[i] / (denom[gene_of[i]] or 1e-12) for i in range(len(num))])
    return average_precision_score(y, s) if len(np.unique(s)) > 1 else float("nan")


def main():
    print("=" * 96)
    print("P37: is measured contact anything more than its own distance profile?")
    print("=" * 96)
    y, dist, kr, act, gene_of = build()
    print(f"\n{len(y):,} distal candidate pairs, {int(y.sum()):,} positive "
          f"({100*y.mean():.2f}%)")

    real = abc_auprc(y, act, kr, gene_of)
    dist_only = average_precision_score(y, np.array([pl(d) for d in dist]))
    print(f"  distance only (power law)          {dist_only:.4f}")
    print(f"  ABC with REAL measured contact     {real:.4f}")

    # ---- the permutation: exchange contact values only within a distance stratum ----
    strata = (dist // DIST_BIN).astype(int)
    groups = {}
    for i, sname in enumerate(strata):
        groups.setdefault(sname, []).append(i)
    sizes = sorted((len(v) for v in groups.values()), reverse=True)
    print(f"\n  {len(groups)} distance strata of width {DIST_BIN//1000} kb; "
          f"largest {sizes[0]:,}, smallest {sizes[-1]:,} pairs")
    print(f"  shuffling contact WITHIN each stratum, {N_PERM} permutations\n")

    rng = np.random.default_rng(SEED)
    null = np.empty(N_PERM)
    for p in range(N_PERM):
        sh = kr.copy()
        for idxs in groups.values():
            a = np.array(idxs)
            sh[a] = kr[rng.permutation(a)]
        null[p] = abc_auprc(y, act, sh, gene_of)
        if (p + 1) % 50 == 0:
            print(f"    {p+1}/{N_PERM}  running mean {null[:p+1].mean():.4f}", flush=True)

    lo, hi = np.percentile(null, [2.5, 97.5])
    n_ge = int((null >= real).sum())
    p_emp = (n_ge + 1) / (N_PERM + 1)
    print("\n" + "=" * 96)
    print(f"  real contact        {real:.4f}")
    print(f"  shuffled contact    {null.mean():.4f}   95% of permutations in [{lo:.4f}, {hi:.4f}]")
    print(f"  permutations scoring at least as high as real: {n_ge}/{N_PERM}, empirical p = {p_emp:.4f}")
    print("=" * 96)
    if p_emp > 0.05:
        print("""
  CONTACT CARRIES NOTHING BEYOND ITS DISTANCE PROFILE. Shuffling which pair got which contact
  value, while holding the distance relationship fixed, does not degrade ABC. The P24 explanation
  is now demonstrated rather than asserted: measured contact lost to distance because, at this
  depth and for this ranking task, the map is a distance map.""")
    else:
        print("""
  CONTACT CARRIES PAIR-SPECIFIC INFORMATION THAT ABC DOES NOT USE. Real contact beats a
  distance-matched shuffle, so the map is NOT merely a distance map. The negative then belongs to
  ABC's functional form rather than to the contact data, and the claim must be restated: it is not
  that measured contact is uninformative, it is that activity-times-contact fails to convert that
  information into a better ranking. Report it that way.""")
    print(f"""
  EITHER WAY, the headline needs the distance stratification. Gschwind 2026 beats distance with
  deep cell-type-specific Hi-C, so "distance beats ABC" is refutable in general; the same paper
  reports the benefit concentrated beyond 100 kb, which is the boundary P24b found. Say the
  stratified version.""")

    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/p37_distance_preserving_shuffle.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["quantity", "value"])
        w.writerow(["n_pairs", len(y)])
        w.writerow(["n_positive", int(y.sum())])
        w.writerow(["auprc_distance_only", f"{dist_only:.6f}"])
        w.writerow(["auprc_abc_real_contact", f"{real:.6f}"])
        w.writerow(["auprc_abc_shuffled_mean", f"{null.mean():.6f}"])
        w.writerow(["shuffled_ci_lo", f"{lo:.6f}"])
        w.writerow(["shuffled_ci_hi", f"{hi:.6f}"])
        w.writerow(["n_permutations", N_PERM])
        w.writerow(["distance_stratum_bp", DIST_BIN])
        w.writerow(["n_perm_ge_real", n_ge])
        w.writerow(["p_empirical", f"{p_emp:.6f}"])
    print(f"\nwrote {OUT}/p37_distance_preserving_shuffle.csv")


if __name__ == "__main__":
    main()
