#!/usr/bin/env python3
"""P24 stage 2: rescore enhancer-gene links with H3K27ac activity and measured HiChIP contact, and evaluate them on GTEx breast eQTLs; writes abc_yost_auprc.csv. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import bisect
import collections
import csv
import gzip
import math
import os
import sys

import numpy as np
from sklearn.metrics import average_precision_score

ROOT = "/path/to/scarlet"
L3 = f"{ROOT}/analysis/layer3_peak2gene"
ACT = f"{L3}/outputs/abc_yost/peak_activity_yost.csv"
LOOPS = f"{ROOT}/hpc/FERR/yost_local/TCGA_HiChIP_FitHiChIP_interactions_CNV_corrected_norm_counts.txt.gz"
COLMAP = f"{ROOT}/hpc/FERR/data_meta/yost_column_map.csv"
TSS = f"{ROOT}/build/annotation_rna/outputs/gene_tss.csv"
LINKS = f"{L3}/outputs/Layer3_peak2gene_links.csv"
EQTL = f"{L3}/benchmark/Breast_Mammary_Tissue.v8.signif_variant_gene_pairs.txt.gz"
EGENES = f"{L3}/benchmark/Breast_Mammary_Tissue.v8.egenes.txt.gz"
OUT = f"{L3}/outputs/abc_yost"
BIN, WIN, GAMMA = 10_000, 500_000, 0.87


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def pl(d):
    return (abs(d) + 5000) ** (-GAMMA)


def main():
    print("=" * 96)
    print("P24: ABC RESCORED WITH REAL ACTIVITY AND REAL CONTACT, EVALUATED ON BREAST eQTLs")
    print("=" * 96)

    # ---- peaks with both activity definitions ----
    peaks, A_atlas, A_h3k = [], [], []
    for r in csv.DictReader(open(need(ACT))):
        peaks.append((r["seqnames"], int(r["start"]), int(r["end"])))
        A_atlas.append(float(r["atlas_accessibility"]))
        A_h3k.append(float(r["h3k27ac_luminal"]))
    npk = len(peaks)
    A_atlas = np.array(A_atlas); A_h3k = np.array(A_h3k)
    pidx = {k: i for i, k in enumerate(peaks)}
    bychr = collections.defaultdict(list)
    for i, (c, s, e) in enumerate(peaks):
        bychr[c].append((s, e, i))
    for c in bychr:
        bychr[c].sort()
    pstart = {c: [x[0] for x in v] for c, v in bychr.items()}
    print(f"\n{npk:,} peaks; {int((A_h3k > 0).sum()):,} carry H3K27ac")

    # ---- measured contact, luminal arm ----
    cm = list(csv.DictReader(open(need(COLMAP))))
    lum = [r["matrix_column"] for r in cm if r["lineage"] == "luminal"]
    contact = {}
    with gzip.open(need(LOOPS), "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        idx = {c: j for j, c in enumerate(hdr)}
        li = [idx[c] for c in lum]
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[0] != p[3]:
                continue
            vals = []
            for j in li:
                v = p[j]
                if v and v != "NA":
                    try:
                        vals.append(float(v))
                    except ValueError:
                        pass
            if not vals:
                continue
            m = sum(vals) / len(vals)
            b1, b2 = int(p[1]) // BIN, int(p[4]) // BIN
            contact[(p[0], min(b1, b2), max(b1, b2))] = m
    print(f"{len(contact):,} distinct cis loop bin-pairs, luminal arm ({len(lum)} tumours)")

    # ---- gene TSS, restricted to GTEx breast eGenes ----
    tss = {}
    for r in csv.DictReader(open(need(TSS))):
        tss[r["symbol"]] = (r["chr"], int(r["tss"]))
    eg = set()
    with gzip.open(need(EGENES), "rt") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
            try:
                if float(r["qval"]) <= 0.05:
                    eg.add(r["gene_name"])
            except (ValueError, KeyError):
                pass
    genes = sorted(eg & set(tss))
    print(f"{len(eg):,} GTEx breast eGenes at q<=0.05; {len(genes):,} have a TSS in the atlas map")

    # ---- positives: a GTEx-significant variant for gene G inside peak P ----
    gname = {}
    with gzip.open(need(EGENES), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gname[r["gene_id"]] = r["gene_name"]
    pos = collections.defaultdict(set)
    nq = 0
    with gzip.open(need(EQTL), "rt") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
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

    # ---- candidate universe and scoring ----
    y, s_dist, s_atlas, s_ypl, s_yhic, s_corr = [], [], [], [], [], []
    ncand = 0
    for g in genes:
        c, t = tss[g]
        S = pstart.get(c)
        if not S:
            continue
        lo = bisect.bisect_left(S, t - WIN)
        hi = bisect.bisect_right(S, t + WIN)
        cand = bychr[c][lo:hi]
        if not cand:
            continue
        tb = t // BIN
        num_atlas, num_ypl, num_yhic = [], [], []
        for s, e, i in cand:
            d = (s + e) // 2 - t
            pb = s // BIN
            cm_ = contact.get((c, min(pb, tb), max(pb, tb)), 0.0)
            num_atlas.append(A_atlas[i] * pl(d))
            num_ypl.append(A_h3k[i] * pl(d))
            num_yhic.append(A_h3k[i] * cm_)
        da = sum(num_atlas) or 1e-12
        dp = sum(num_ypl) or 1e-12
        dh = sum(num_yhic) or 1e-12
        P = pos.get(g, set())
        for k, (s, e, i) in enumerate(cand):
            d = (s + e) // 2 - t
            if abs(d) < 10_000:      # distal only, as the pilot did
                continue
            ncand += 1
            y.append(1 if i in P else 0)
            s_dist.append(pl(d))
            s_atlas.append(num_atlas[k] / da)
            s_ypl.append(num_ypl[k] / dp)
            s_yhic.append(num_yhic[k] / dh)
            s_corr.append(corr.get((i, g), 0.0))
    y = np.array(y)
    print(f"\n{ncand:,} distal candidate peak-gene pairs, {int(y.sum()):,} positive "
          f"({y.mean()*100:.2f}%)")

    def ap(s):
        s = np.array(s)
        return average_precision_score(y, s) if y.sum() and len(np.unique(s)) > 1 else float("nan")

    print("\n" + "=" * 96)
    print("AUPRC for predicting a GTEx breast eQTL peak-gene pair, distal (>10 kb) only")
    print("=" * 96)
    res = [("distance only (power law)", ap(s_dist)),
           ("Layer 3 correlation", ap(s_corr)),
           ("ABC, ATLAS accessibility as activity + power-law contact  [the pilot]", ap(s_atlas)),
           ("ABC, REAL H3K27ac activity + power-law contact", ap(s_ypl)),
           ("ABC, REAL H3K27ac activity + MEASURED contact             [P24]", ap(s_yhic))]
    for nm, v in res:
        print(f"  {nm:<66} {v:.4f}")
    base = dict(res)["distance only (power law)"]
    print(f"\n  baseline to beat is distance at {base:.4f}. "
          f"The pilot's equivalent was 0.191 on the CRISPR benchmark.")
    for nm, v in res[2:]:
        print(f"    {nm.split('[')[0].strip():<58} {'BEATS' if v > base else 'loses to'} distance")

    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/abc_yost_auprc.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["predictor", "auprc", "n_candidates", "n_positive"])
        for nm, v in res:
            w.writerow([nm, round(v, 5), ncand, int(y.sum())])
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}/abc_yost_auprc.csv")


if __name__ == "__main__":
    main()
