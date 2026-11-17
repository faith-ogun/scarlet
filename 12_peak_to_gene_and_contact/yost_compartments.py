#!/usr/bin/env python3
"""A/B compartment eigenvector per lineage arm, from the Yost TCGA-HiChIP maps. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import argparse
import collections
import csv
import os
import subprocess
import sys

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

    The bins table is emitted in file order, one line per bin, so a bin's id is its line index.
    Deriving offsets as a cumulative sum of ceil(length / resolution) would usually agree, but it
    is an assumption about how the file was binned and this costs one cheap pass to know.
    """
    p = hictk(["dump", hic, "--resolution", str(res), "--table", "bins"])
    first, count, idx = {}, collections.Counter(), 0
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        if len(f) < 3:
            continue
        c = f[0]
        if c not in first:
            first[c] = idx
        count[c] += 1
        idx += 1
    if p.wait() != 0:
        sys.exit("bins dump failed: " + p.stderr.read().strip())
    return first, dict(count)


def dump_full(hic, res, chrom, first, nbins, mat):
    """Accumulate one chromosome's full cis KR matrix, symmetrised, into mat."""
    p = hictk(["dump", hic, "--resolution", str(res), "--range", chrom, "--balance", "KR"])
    off = first[chrom]
    kept = 0
    for line in p.stdout:
        a, b, v = line.split("\t", 2)
        i, j = int(a) - off, int(b) - off
        if i < 0 or j < 0 or i >= nbins or j >= nbins:
            continue
        try:
            x = float(v)
        except ValueError:
            continue
        if x != x:
            continue
        mat[i, j] += x
        if i != j:
            mat[j, i] += x
        kept += 1
    if p.wait() != 0:
        sys.exit(f"dump failed for {chrom}: {p.stderr.read().strip()}")
    return kept


def compartment(mat):
    """PC1 of the observed/expected correlation matrix. The standard call.

    Returns (eigenvector, fraction of variance explained). Bins with no coverage are NaN and are
    excluded from the decomposition rather than zero-filled, because a zero row would read as a
    strong B-compartment bin and invent structure at exactly the centromere and the blacklist.
    """
    n = mat.shape[0]
    good = np.isfinite(mat).all(axis=1) & (np.nansum(mat, axis=1) > 0)
    if good.sum() < 50:
        return np.full(n, np.nan), np.nan
    m = mat[np.ix_(good, good)].astype(np.float64)

    # observed / expected, by distance
    k = m.shape[0]
    idx = np.arange(k)
    d = np.abs(idx[:, None] - idx[None, :])
    exp = np.array([m[d == dd].mean() if (d == dd).any() else 0.0 for dd in range(k)])
    exp[exp == 0] = np.nan
    oe = m / exp[d]
    oe[~np.isfinite(oe)] = 1.0

    c = np.corrcoef(oe)
    c[~np.isfinite(c)] = 0.0
    w, v = np.linalg.eigh(c)
    order = np.argsort(w)[::-1]
    pc1 = v[:, order[0]]
    frac = float(w[order[0]] / np.sum(np.abs(w)))

    out = np.full(n, np.nan)
    out[good] = pc1
    return out, frac


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("hicdir")
    ap.add_argument("colmap")
    ap.add_argument("out")
    ap.add_argument("--resolution", type=int, default=100_000)
    ap.add_argument("--tss", default=f"{FERR}/config/gene_tss.csv")
    a = ap.parse_args()

    lineage = {}
    for r in csv.DictReader(open(a.colmap)):
        lineage[r["matrix_column"]] = r["lineage"]

    # The directory holds 14 .hic against 13 rows in the column map, so an unmatched file is
    # EXPECTED and is skipped with a note rather than killing the job. An AMBIGUOUS match is not
    # expected and still stops, because silently averaging the wrong tumour into an arm is the
    # failure that would not be visible in any output.
    files = sorted(f for f in os.listdir(a.hicdir) if f.endswith(".hic"))
    assign, skipped = {}, []
    for f in files:
        stem = f[:-4].replace("-", "_")
        hit = [c for c in lineage if c.replace("-", "_") in stem or stem in c.replace("-", "_")]
        if len(hit) > 1:
            sys.exit(f"AMBIGUOUS: {f} matches {len(hit)} column-map entries: {hit}")
        if not hit:
            skipped.append(f)
            continue
        assign[f] = lineage[hit[0]]
    if skipped:
        print(f"not in the column map, skipped: {skipped}", flush=True)
    files = [f for f in files if f in assign]
    counts = collections.Counter(assign.values())
    print("tumours per arm:", dict(counts), flush=True)

    first, nbins = read_bins(os.path.join(a.hicdir, files[0]), a.resolution)
    chroms = [c for c in CHROMS if c in nbins]
    print(f"{len(chroms)} chromosomes at {a.resolution/1000:.0f} kb", flush=True)

    # gene density per bin, for orientation. Independent of the atlas and of the contact maps.
    dens = {c: np.zeros(nbins[c]) for c in chroms}
    if os.path.exists(a.tss):
        for r in csv.DictReader(open(a.tss)):
            c = str(r.get("chr", r.get("chrom", ""))).replace("chr", "")
            if c not in dens:
                continue
            try:
                b = int(float(r["tss"])) // a.resolution
            except (KeyError, ValueError):
                continue
            if 0 <= b < nbins[c]:
                dens[c][b] += 1
        print(f"gene density loaded from {a.tss}", flush=True)
    else:
        sys.exit(f"no TSS file at {a.tss}; orientation would have to use accessibility, which is "
                 f"the one signal this control may not use")

    out = {"_chroms": np.array(chroms), "_resolution": np.array([a.resolution])}
    for arm in ("luminal", "basal"):
        mine = [f for f in files if assign[f] == arm]
        print(f"\n==== {arm}: {len(mine)} tumours ====", flush=True)
        for c in chroms:
            mat = np.zeros((nbins[c], nbins[c]), dtype=np.float32)
            for f in mine:
                dump_full(os.path.join(a.hicdir, f), a.resolution, c, first, nbins[c], mat)
            mat /= max(len(mine), 1)
            ev, frac = compartment(mat)

            # orient so that POSITIVE is the gene-rich compartment, i.e. A
            ok = np.isfinite(ev)
            if ok.sum() > 10 and dens[c][ok].std() > 0:
                if np.corrcoef(ev[ok], dens[c][ok])[0, 1] < 0:
                    ev = -ev
            out[f"ev_{arm}_{c}"] = ev.astype(np.float32)
            out[f"frac_{arm}_{c}"] = np.array([frac], dtype=np.float32)
            print(f"  chr{c:<3s} bins {nbins[c]:>6d}  PC1 {100*frac:5.1f}% of |eigenvalue| mass  "
                  f"A bins {int(np.nansum(ev > 0)):>5d}  B bins {int(np.nansum(ev < 0)):>5d}",
                  flush=True)
    out["_nbins"] = np.array([nbins[c] for c in chroms])
    np.savez_compressed(a.out, **out)
    print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
