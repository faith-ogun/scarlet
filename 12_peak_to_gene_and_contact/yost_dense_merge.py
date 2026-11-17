#!/usr/bin/env python3
"""Average the per-tumour dense contact matrices into per-lineage means. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import csv
import os
import sys

import numpy as np


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    indir, colmap, out = sys.argv[1:4]

    lineage = {}
    for r in csv.DictReader(open(colmap)):
        lineage[r["matrix_column"]] = r["lineage"]
    arms = sorted(set(lineage.values()))
    print(f"{len(lineage)} tumours in the column map: " +
          ", ".join(f"{a} n={sum(v == a for v in lineage.values())}" for a in arms))

    # The .hic basenames use hyphens, the column map uses underscores. Match on the underscored
    # stem rather than on position, so a reordered directory listing cannot mislabel a tumour.
    found = {}
    for f in sorted(os.listdir(indir)):
        if not f.endswith(".npz"):
            continue
        stem = f[:-4].replace("-", "_")
        hit = [c for c in lineage if stem.startswith(c) or c.startswith(stem)]
        if len(hit) != 1:
            sys.exit(f"cannot match {f} to exactly one column-map entry, got {hit}")
        found[hit[0]] = os.path.join(indir, f)
    missing = [c for c in lineage if c not in found]
    if missing:
        sys.exit(f"{len(missing)} tumours have no npz: {missing}")
    print(f"matched all {len(found)} tumours to their lineage")

    first = np.load(found[next(iter(found))], allow_pickle=False)
    chroms = [str(c) for c in first["_chroms"]]
    nbins = {c: int(n) for c, n in zip(chroms, first["_nbins"])}
    res, win = int(first["_resolution"][0]), int(first["_window"][0])
    print(f"{len(chroms)} chromosomes, resolution {res:,}, window {win:,}")

    out_arrays = {"_chroms": np.array(chroms),
                  "_nbins": np.array([nbins[c] for c in chroms], dtype=np.int64),
                  "_resolution": np.array([res]), "_window": np.array([win])}

    for chrom in chroms:
        shape = (nbins[chrom], win // res + 1)
        for arm in arms:
            cols = [c for c, v in lineage.items() if v == arm]
            kr_sum = np.zeros(shape, dtype=np.float64)
            kr_n = np.zeros(shape, dtype=np.int16)
            raw_sum = np.zeros(shape, dtype=np.float64)
            for c in cols:
                z = np.load(found[c], allow_pickle=False)
                kr = z[f"kr_{chrom}"]
                ok = ~np.isnan(kr)
                kr_sum[ok] += kr[ok]
                kr_n += ok
                raw_sum += z[f"raw_{chrom}"]
            with np.errstate(invalid="ignore", divide="ignore"):
                kr_mean = np.where(kr_n > 0, kr_sum / np.maximum(kr_n, 1), np.nan)
            out_arrays[f"kr_{arm}_{chrom}"] = kr_mean.astype(np.float32)
            out_arrays[f"n_{arm}_{chrom}"] = kr_n
            out_arrays[f"raw_{arm}_{chrom}"] = (raw_sum / len(cols)).astype(np.float32)
        print(f"  chr{chrom} done, {shape[0]:,} bins")

    np.savez_compressed(out, **out_arrays)
    print(f"wrote {out}  ({os.path.getsize(out) / 1e6:.1f} MB)")

    # One honest summary number per arm: what fraction of within-window cis pairs has any measured
    # contact. This is the quantity the loop-call file scored 7.4% on.
    for arm in arms:
        tot = meas = 0
        for chrom in chroms:
            kr = out_arrays[f"kr_{arm}_{chrom}"]
            tot += kr.size
            meas += int(np.nansum(kr > 0))
        print(f"{arm:<8} {meas:,} of {tot:,} within-window cis pairs carry contact > 0 "
              f"({100 * meas / tot:.1f}%)")
    print("Compare the loop-call file at 7.4%. That gap is the whole reason for staging 43 GB.")


if __name__ == "__main__":
    main()
