#!/usr/bin/env python3
"""P24 stage 1: attach H3K27ac activity from the Yost TCGA HiChIP 1D signal to every SCARLET peak, by lineage; writes peak_activity_yost.csv. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import bisect
import collections
import csv
import gzip
import os
import sys

ROOT = "/path/to/scarlet"
SIG = f"{ROOT}/hpc/FERR/yost_local/TCGA_HiChIP_1D_signal_CNV_corrected_norm_counts.txt.gz"
COLMAP = f"{ROOT}/hpc/FERR/data_meta/yost_column_map.csv"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
OUT = f"{ROOT}/analysis/layer3_peak2gene/outputs/abc_yost/peak_activity_yost.csv"


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def main():
    cm = list(csv.DictReader(open(need(COLMAP))))
    arms = {"luminal": [r["matrix_column"] for r in cm if r["lineage"] == "luminal"],
            "basal": [r["matrix_column"] for r in cm if r["lineage"] == "basal"],
            "HER2": [r["matrix_column"] for r in cm if r["lineage"] == "HER2"]}
    print(f"arms: " + ", ".join(f"{k} n={len(v)}" for k, v in arms.items()))
    print("HER2 is carried at n=1 as an exploratory track, never in a statistic.")

    peaks = []
    acc = {}
    for r in csv.DictReader(open(need(BREADTH))):
        k = (r["seqnames"], int(r["start"]), int(r["end"]))
        peaks.append(k)
        acc[k] = float(r["mean_acc"])
    print(f"{len(peaks):,} SCARLET peaks")
    bychr = collections.defaultdict(list)
    for c, s, e in peaks:
        bychr[c].append((s, e))
    for c in bychr:
        bychr[c].sort()
    starts = {c: [x[0] for x in v] for c, v in bychr.items()}

    tot = collections.defaultdict(lambda: collections.defaultdict(float))  # peak -> arm -> sum
    wsum = collections.defaultdict(float)
    nrow = 0
    with gzip.open(need(SIG), "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        idx = {c: j for j, c in enumerate(hdr)}
        missing = [c for v in arms.values() for c in v if c not in idx]
        if missing:
            sys.exit(f"columns absent from the 1D signal file: {missing[:3]}")
        armidx = {a: [idx[c] for c in v] for a, v in arms.items()}
        for line in f:
            p = line.rstrip("\n").split("\t")
            nrow += 1
            c, s, e = p[0], int(p[1]), int(p[2])
            S = starts.get(c)
            if not S:
                continue
            i = bisect.bisect_right(S, e)
            j = i - 1
            while j >= 0:
                ps, pe = bychr[c][j]
                if pe <= s:
                    if ps < s - 2000:
                        break
                    j -= 1
                    continue
                ov = min(pe, e) - max(ps, s)
                if ov > 0:
                    key = (c, ps, pe)
                    wsum[key] += ov
                    for a, cols in armidx.items():
                        vals = []
                        for k in cols:
                            v = p[k]
                            if v and v != "NA":
                                try:
                                    vals.append(float(v))
                                except ValueError:
                                    pass
                        if vals:
                            tot[key][a] += (sum(vals) / len(vals)) * ov
                j -= 1
    print(f"{nrow:,} H3K27ac signal regions read")

    nhit = sum(1 for k in peaks if wsum.get(k, 0) > 0)
    print(f"{nhit:,} of {len(peaks):,} peaks ({nhit/len(peaks)*100:.1f}%) overlap at least one "
          f"signal region")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["seqnames", "start", "end", "atlas_accessibility",
                    "h3k27ac_luminal", "h3k27ac_basal", "h3k27ac_HER2", "covered"])
        for k in peaks:
            wt = wsum.get(k, 0.0)
            row = [k[0], k[1], k[2], f"{acc[k]:.6g}"]
            for a in ("luminal", "basal", "HER2"):
                row.append(f"{(tot[k][a] / wt if wt else 0.0):.6g}")
            row.append(int(wt > 0))
            w.writerow(row)
    print(f"wrote {os.path.relpath(OUT, ROOT)}")

    import statistics as st
    for a in ("luminal", "basal", "HER2"):
        v = [tot[k][a] / wsum[k] for k in peaks if wsum.get(k, 0) > 0]
        print(f"  h3k27ac_{a:<8} median {st.median(v):.4g}  mean {st.mean(v):.4g}")
    va = [acc[k] for k in peaks if wsum.get(k, 0) > 0]
    print(f"  atlas_accessibility median {st.median(va):.4g}")


if __name__ == "__main__":
    main()
