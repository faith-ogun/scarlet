#!/usr/bin/env python3
"""Do the cell lines actually resemble the patient subtypes they stand in for?. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import bisect, csv, glob, os, random, sys
import numpy as np

W = "/path/to/project/FERR/work/celllinecheck"
G = "/path/to/project/FERR/data/gse85158"
ALLPEAKS = "/path/to/project/FERR/work/phastcons_test/s5_peak_breadth_measured.csv"
SUBTYPES = ("Luminal", "Basal", "HER2", "Luminal_TamR")
# which subtype each line is used as, in the project as it stands
CLAIM = {"MCF7": "Luminal", "MB231": "Basal", "SKBR3": "HER2"}


def load_bed(p):
    out = []
    for ln in open(p):
        f = ln.split("\t")
        if len(f) >= 3:
            out.append((f[0], int(f[1]), int(f[2])))
    return out


def main():
    dars = {s: load_bed(f"{W}/{s}_opened.bed") for s in SUBTYPES
            if os.path.exists(f"{W}/{s}_opened.bed")}
    for s, v in dars.items():
        print(f"  {s:14s} {len(v):>7,} regions")

    allp = []
    with open(ALLPEAKS) as f:
        for r in csv.DictReader(f):
            try:
                allp.append((r["seqnames"], int(r["start"]) - 1, int(r["end"])))
            except (ValueError, KeyError):
                continue
    print(f"  background pool: {len(allp):,} peaks")

    tracks = {}
    for p in sorted(glob.glob(f"{G}/*H3K27ac*.bw")):
        b = os.path.basename(p)
        line = b.split("_")[0]
        rep = "rep1" if "rep1" in b else "rep2"
        tracks.setdefault(line, {})[rep] = p
    if not tracks:
        sys.exit("  no H3K27ac tracks found")
    print(f"  H3K27ac tracks: " + ", ".join(f"{k}({','.join(sorted(v))})" for k, v in tracks.items()))

    import pyBigWig
    rng = random.Random(1)

    def mean_signal(bw, regs):
        v = []
        for c, s, e in regs:
            try:
                x = bw.stats(c, s, e, type="mean")[0]
            except (RuntimeError, TypeError):
                x = None
            if x is not None:
                v.append(x)
        return float(np.mean(v)) if v else float("nan")

    print("\n================ TEST 1: mean H3K27ac, as fold over a size-matched random draw ================")
    print(f"  {'line':8s} " + "".join(f"{s:>16s}" for s in SUBTYPES) + "   verdict")
    t1 = {}
    for line in sorted(tracks):
        p = tracks[line].get("rep1") or list(tracks[line].values())[0]
        bw = pyBigWig.open(p)
        bgset = [allp[rng.randrange(len(allp))] for _ in range(4000)]
        bg = mean_signal(bw, bgset)
        row = {}
        for s in SUBTYPES:
            regs = dars[s]
            if len(regs) > 4000:
                regs = rng.sample(regs, 4000)
            row[s] = mean_signal(bw, regs) / bg if bg else float("nan")
        t1[line] = row
        best = max(row, key=lambda k: row[k])
        claim = CLAIM.get(line, "?")
        ok = "MATCHES" if best == claim else f"best is {best}, used as {claim}"
        print(f"  {line:8s} " + "".join(f"{row[s]:16.2f}" for s in SUBTYPES) + f"   {ok}")
        bw.close()

    print("\n================ TEST 2: overlap of the line's own H3K27ac peaks ================")
    print("  ChIP-Atlas bed05 peak calls, Q < 1e-05, hg38")
    beds = {}
    for line in sorted(tracks):
        for p in glob.glob(f"{G}/{line}_H3K27ac_rep1_*.bed"):
            beds[line] = p
    if not beds:
        print("  no peak BEDs on disk; test 2 skipped, see the fetch step")
        return
    idx = {}
    for s in SUBTYPES:
        d = {}
        for c, st, e in dars[s]:
            d.setdefault(c, []).append((st, e))
        for c in d: d[c].sort()
        idx[s] = d
    for line, p in sorted(beds.items()):
        pk = load_bed(p)
        row = {}
        for s in SUBTYPES:
            hit = 0
            for c, st, e in pk:
                a = idx[s].get(c, [])
                i = bisect.bisect_right(a, (st, float("inf")))
                if any(0 <= j < len(a) and a[j][0] < e and st < a[j][1] for j in (i - 1, i)):
                    hit += 1
            row[s] = 100 * hit / max(len(pk), 1)
        best = max(row, key=lambda k: row[k])
        print(f"  {line:8s} {len(pk):>7,} peaks  " +
              "".join(f"{row[s]:14.2f}%" for s in SUBTYPES) +
              f"   best {best}")
    print("\nDONE_CELLLINE_CHECK")


if __name__ == "__main__":
    main()
