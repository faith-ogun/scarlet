#!/usr/bin/env python3
"""Extract a DENSE cis contact matrix from one Yost TCGA-HiChIP .hic, for ABC. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import argparse
import os
import subprocess
import sys
import time

import numpy as np

FERR = "/path/to/project/FERR"
SIF = f"{FERR}/work/hictk_2.2.0.sif"
APPT = ["apptainer", "exec", "-B", "/path/to/project", SIF, "hictk"]
CHROMS = [str(i) for i in range(1, 23)] + ["X"]


def hictk(args):
    return subprocess.Popen(APPT + args, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, bufsize=1 << 20)


def read_bins(hic, res):
    """First bin id and bin count per chromosome, read from hictk rather than recomputed.

    Deriving the offsets as a cumulative sum of ceil(length / resolution) would usually agree, but
    it is an assumption about how the file was binned and this costs one cheap pass to know."""
    p = hictk(["dump", hic, "--resolution", str(res), "--table", "bins"])
    first, count = {}, {}
    for i, line in enumerate(p.stdout):
        f = line.split("\t")
        if len(f) < 3:
            continue
        c = f[0]
        if c not in first:
            first[c] = i
            count[c] = 0
        count[c] += 1
    err = p.stderr.read()
    if p.wait() != 0:
        sys.exit(f"bins table failed: {err.strip()}")
    if not first:
        sys.exit("bins table returned nothing")
    return first, count


def dump_chrom(hic, res, chrom, balance, first, nbins, maxd, arr):
    """Stream one chromosome into arr[i, d]. Returns rows parsed and rows kept."""
    args = ["dump", hic, "--resolution", str(res), "--range", chrom]
    if balance:
        args += ["--balance", balance]
    p = hictk(args)
    off = first[chrom]
    seen = kept = 0
    for line in p.stdout:
        seen += 1
        a, b, v = line.split("\t", 2)
        i = int(a) - off
        d = int(b) - off - i
        if d < 0 or d > maxd:
            continue                      # lower triangle, or beyond the ABC window
        if i < 0 or i >= nbins:
            continue                      # defensive: a bin id outside this chromosome
        try:
            x = float(v)
        except ValueError:
            continue
        if x != x:                        # hictk can emit nan for an unbalanced bin
            continue
        arr[i, d] = x
        kept += 1
    err = p.stderr.read()
    if p.wait() != 0:
        sys.exit(f"dump failed for {chrom} (balance={balance}): {err.strip()}")
    return seen, kept


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("hic")
    ap.add_argument("out")
    ap.add_argument("--resolution", type=int, default=10_000)
    ap.add_argument("--window", type=int, default=500_000)
    a = ap.parse_args()

    if not os.path.exists(a.hic):
        sys.exit(f"missing input: {a.hic}")
    res, maxd = a.resolution, a.window // a.resolution
    print(f"{os.path.basename(a.hic)}")
    print(f"resolution {res:,} bp, window {a.window:,} bp, so offsets 0..{maxd}")

    t0 = time.time()
    first, count = read_bins(a.hic, res)
    print(f"bins table: {len(first)} chromosomes, {sum(count.values()):,} bins, "
          f"{time.time() - t0:.0f}s")
    missing = [c for c in CHROMS if c not in first]
    if missing:
        print(f"  NOT PRESENT in this file and skipped: {', '.join(missing)}")

    out, totals = {}, {"raw_rows": 0, "raw_kept": 0, "kr_rows": 0, "kr_kept": 0}
    for chrom in CHROMS:
        if chrom not in first:
            continue
        n = count[chrom]
        t1 = time.time()

        raw = np.zeros((n, maxd + 1), dtype=np.float32)
        s, k = dump_chrom(a.hic, res, chrom, None, first, n, maxd, raw)
        totals["raw_rows"] += s
        totals["raw_kept"] += k

        kr = np.zeros((n, maxd + 1), dtype=np.float32)
        s2, k2 = dump_chrom(a.hic, res, chrom, "KR", first, n, maxd, kr)
        totals["kr_rows"] += s2
        totals["kr_kept"] += k2

        # A pair the raw matrix measured but KR did not is a bin KR could not weight, which is not
        # the same as zero contact. Mark it, so the merge averages only over tumours that measured
        # it rather than averaging a zero in.
        kr[(raw > 0) & (kr == 0)] = np.nan
        nan = int(np.isnan(kr).sum())

        out[f"raw_{chrom}"] = raw
        out[f"kr_{chrom}"] = kr
        print(f"  chr{chrom:<2} {n:>7,} bins | raw {k:>10,} of {s:>10,} rows | "
              f"KR {k2:>10,} | KR-unweighted {nan:>9,} | {time.time() - t1:.0f}s")

    out["_chroms"] = np.array([c for c in CHROMS if c in first])
    out["_nbins"] = np.array([count[c] for c in CHROMS if c in first], dtype=np.int64)
    out["_resolution"] = np.array([res])
    out["_window"] = np.array([a.window])

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    np.savez_compressed(a.out, **out)
    mb = os.path.getsize(a.out) / 1e6
    print(f"wrote {a.out}  ({mb:.1f} MB)  total {time.time() - t0:.0f}s")
    print(f"raw kept {totals['raw_kept']:,} of {totals['raw_rows']:,} rows streamed; "
          f"KR kept {totals['kr_kept']:,} of {totals['kr_rows']:,}")
    print("rows dropped are the lower triangle and pairs beyond the window, both expected")


if __name__ == "__main__":
    main()
