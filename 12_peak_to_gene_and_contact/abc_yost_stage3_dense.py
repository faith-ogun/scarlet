#!/usr/bin/env python3
"""Stage 3: ABC with real activity AND a real DENSE contact matrix. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import bisect
import collections
import csv
import gzip
import os
import sys

import numpy as np
from sklearn.metrics import average_precision_score

ROOT = "/path/to/scarlet"
L3 = f"{ROOT}/analysis/layer3_peak2gene"
ACT = f"{L3}/outputs/abc_yost/peak_activity_yost.csv"
NPZ = f"{L3}/data/yost_contact/yost_contact_10kb_bylineage.npz"
TSS = f"{ROOT}/build/annotation_rna/outputs/gene_tss.csv"
LINKS = f"{L3}/outputs/Layer3_peak2gene_links.csv"
EQTL = f"{L3}/benchmark/Breast_Mammary_Tissue.v8.signif_variant_gene_pairs.txt.gz"
EGENES = f"{L3}/benchmark/Breast_Mammary_Tissue.v8.egenes.txt.gz"
OUT = f"{L3}/outputs/abc_yost"
ARM = "luminal"
WIN, GAMMA = 500_000, 0.87


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def pl(d):
    return (abs(d) + 5000) ** (-GAMMA)


class Contact:
    """Dense cis contact for one lineage arm, addressed by chromosome and 10 kb bin.

    The .hic files name chromosomes Ensembl-style (`1`, not `chr1`) and SCARLET peaks are
    `chr1`-style, so the prefix is stripped here, in one place. Doing it at each call site is how
    a silent all-zero contact term happens: an unknown chromosome returns nothing rather than
    erroring, which is the failure mode the extraction notes warn about.
    """

    def __init__(self, path, arm):
        self.z = np.load(need(path), allow_pickle=False)
        self.arm = arm
        self.res = int(self.z["_resolution"][0])
        self.maxd = int(self.z["_window"][0]) // self.res
        self.chroms = {str(c) for c in self.z["_chroms"]}
        self._kr, self._raw = {}, {}
        self.n_nan = 0
        self.n_hit = 0

    def _arrs(self, c):
        if c not in self._kr:
            self._kr[c] = self.z[f"kr_{self.arm}_{c}"]
            self._raw[c] = self.z[f"raw_{self.arm}_{c}"]
        return self._kr[c], self._raw[c]

    def get(self, chrom, b1, b2):
        """Returns (kr_with_raw_fallback, raw). Both 0.0 when the pair is off-matrix."""
        c = chrom[3:] if chrom.startswith("chr") else chrom
        if c not in self.chroms:
            return 0.0, 0.0
        i, j = (b1, b2) if b1 <= b2 else (b2, b1)
        d = j - i
        kr, raw = self._arrs(c)
        if d > self.maxd or i >= kr.shape[0]:
            return 0.0, 0.0
        self.n_hit += 1
        k, r = float(kr[i, d]), float(raw[i, d])
        if k != k:                      # KR could not weight one of the two bins
            self.n_nan += 1
            return r, r
        return k, r


def main():
    print("=" * 96)
    print("P24 stage 3: ABC with real activity and a DENSE measured contact matrix")
    print("=" * 96)

    peaks, A_atlas, A_h3k = [], [], []
    for r in csv.DictReader(open(need(ACT))):
        peaks.append((r["seqnames"], int(r["start"]), int(r["end"])))
        A_atlas.append(float(r["atlas_accessibility"]))
        A_h3k.append(float(r["h3k27ac_luminal"]))
    A_atlas, A_h3k = np.array(A_atlas), np.array(A_h3k)
    pidx = {k: i for i, k in enumerate(peaks)}
    bychr = collections.defaultdict(list)
    for i, (c, s, e) in enumerate(peaks):
        bychr[c].append((s, e, i))
    for c in bychr:
        bychr[c].sort()
    pstart = {c: [x[0] for x in v] for c, v in bychr.items()}
    print(f"\n{len(peaks):,} peaks; {int((A_h3k > 0).sum()):,} carry H3K27ac "
          f"({100 * (A_h3k > 0).mean():.1f}%)")

    ct = Contact(NPZ, ARM)
    BIN = ct.res
    print(f"dense contact: {ARM} arm, {BIN:,} bp bins, window {ct.maxd * BIN:,} bp, "
          f"{len(ct.chroms)} chromosomes")

    tss = {r["symbol"]: (r["chr"], int(r["tss"])) for r in csv.DictReader(open(need(TSS)))}
    gname, eg = {}, set()
    with gzip.open(need(EGENES), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gname[r["gene_id"]] = r["gene_name"]
            try:
                if float(r["qval"]) <= 0.05:
                    eg.add(r["gene_name"])
            except (ValueError, KeyError):
                pass
    genes = sorted(eg & set(tss))
    print(f"{len(eg):,} GTEx breast eGenes at q<=0.05; {len(genes):,} have a TSS in the atlas map")

    pos, nq = collections.defaultdict(set), 0
    with gzip.open(need(EQTL), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = gname.get(r["gene_id"])
            if g is None or g not in tss:
                continue
            v = r["variant_id"].split("_")
            if len(v) < 2:
                continue
            c, bp = v[0], int(v[1])
            S = pstart.get(c)
            if not S:
                continue
            nq += 1
            j = bisect.bisect_right(S, bp) - 1
            while j >= 0 and bychr[c][j][0] >= bp - 2000:
                s, e, i = bychr[c][j]
                if s <= bp < e:
                    pos[g].add(i)
                    break
                j -= 1
    print(f"{nq:,} eQTL variant-gene pairs on mapped chromosomes; "
          f"{sum(len(v) for v in pos.values()):,} peak-gene positives over {len(pos):,} genes")

    corr = {}
    for r in csv.DictReader(open(need(LINKS))):
        c, se = r["peak"].split(":")
        s, e = se.split("-")
        i = pidx.get((c, int(s), int(e)))
        if i is not None:
            corr[(i, r["gene"])] = abs(float(r["Correlation"]))

    y, s_dist, s_ypl, s_kr, s_raw, s_corr = [], [], [], [], [], []
    ncand = n_zero_kr = 0
    for g in genes:
        c, t = tss[g]
        S = pstart.get(c)
        if not S:
            continue
        lo, hi = bisect.bisect_left(S, t - WIN), bisect.bisect_right(S, t + WIN)
        cand = bychr[c][lo:hi]
        if not cand:
            continue
        tb = t // BIN
        n_pl, n_kr, n_raw = [], [], []
        for s, e, i in cand:
            d = (s + e) // 2 - t
            k, rw = ct.get(c, s // BIN, tb)
            n_pl.append(A_h3k[i] * pl(d))
            n_kr.append(A_h3k[i] * k)
            n_raw.append(A_h3k[i] * rw)
        dp, dk, dr = sum(n_pl) or 1e-12, sum(n_kr) or 1e-12, sum(n_raw) or 1e-12
        P = pos.get(g, set())
        for k_, (s, e, i) in enumerate(cand):
            d = (s + e) // 2 - t
            if abs(d) < 10_000:
                continue
            ncand += 1
            n_zero_kr += int(n_kr[k_] == 0)
            y.append(1 if i in P else 0)
            s_dist.append(pl(d))
            s_ypl.append(n_pl[k_] / dp)
            s_kr.append(n_kr[k_] / dk)
            s_raw.append(n_raw[k_] / dr)
            s_corr.append(corr.get((i, g), 0.0))
    y = np.array(y)
    print(f"\n{ncand:,} distal candidate peak-gene pairs, {int(y.sum()):,} positive "
          f"({y.mean() * 100:.2f}%)")
    print(f"contact lookups on-matrix: {ct.n_hit:,}; KR unweighted and fallen back to raw: "
          f"{ct.n_nan:,} ({100 * ct.n_nan / max(ct.n_hit, 1):.2f}%)")
    print(f"candidate pairs with zero ABC numerator under KR: {n_zero_kr:,} "
          f"({100 * n_zero_kr / max(ncand, 1):.1f}%)  <- stage 2's equivalent was 88.6%")

    def ap(s):
        s = np.array(s)
        return average_precision_score(y, s) if y.sum() and len(np.unique(s)) > 1 else float("nan")

    res = [("distance only (power law)", ap(s_dist)),
           ("Layer 3 correlation", ap(s_corr)),
           ("ABC, H3K27ac activity + power-law contact", ap(s_ypl)),
           ("ABC, H3K27ac activity + DENSE contact, KR", ap(s_kr)),
           ("ABC, H3K27ac activity + DENSE contact, raw", ap(s_raw))]
    print("\n" + "=" * 96)
    print("AUPRC for predicting a GTEx breast eQTL peak-gene pair, distal (>10 kb) only")
    print("=" * 96)
    for nm, v in res:
        print(f"  {nm:<58} {v:.4f}")
    base = dict(res)["distance only (power law)"]
    print(f"\n  baseline to beat is distance at {base:.4f}")
    for nm, v in res[2:]:
        print(f"    {nm:<58} {'BEATS' if v > base else 'loses to'} distance")
    print("\n  stage 2, same evaluator, loop calls as contact: 0.0351 against distance 0.1154.")
    print("  GTEx breast is NORMAL tissue and Yost is TUMOUR; that mismatch stays in the caption.")

    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/abc_yost_dense_auprc.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["predictor", "auprc", "n_candidates", "n_positive", "arm", "resolution"])
        for nm, v in res:
            w.writerow([nm, round(v, 5), ncand, int(y.sum()), ARM, BIN])
    print(f"\nwrote {OUT}/abc_yost_dense_auprc.csv")


if __name__ == "__main__":
    main()
