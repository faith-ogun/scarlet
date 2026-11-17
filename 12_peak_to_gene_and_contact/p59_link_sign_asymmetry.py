#!/usr/bin/env python3
"""Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import collections
import csv
import math
import os
import statistics
import sys

ROOT = "/path/to/scarlet"
LINKS = f"{ROOT}/analysis/layer3_peak2gene/outputs/Layer3_peak2gene_links_bothsigns.csv"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
OUT = f"{ROOT}/analysis/layer3_peak2gene/outputs/p59_link_sign_asymmetry.csv"
# the released counts, asserted so this fails rather than drifting
N_POS, N_NEG = 67301, 2239


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def main():
    br, acc = {}, {}
    for r in csv.DictReader(open(need(BREADTH))):
        k = f'{r["seqnames"]}:{r["start"]}-{r["end"]}'
        br[k] = int(r["breadth"]); acc[k] = float(r["mean_acc"])
    print(f"{len(br):,} peaks with measured breadth and accessibility")

    rows = list(csv.DictReader(open(need(LINKS))))
    pos = [r for r in rows if float(r["Correlation"]) > 0]
    neg = [r for r in rows if float(r["Correlation"]) < 0]
    if (len(pos), len(neg)) != (N_POS, N_NEG):
        sys.exit(f"{len(pos):,} positive and {len(neg):,} negative links; the record says "
                 f"{N_POS:,} and {N_NEG:,}")
    print(f"{len(rows):,} links: {len(pos):,} positive, {len(neg):,} negative, "
          f"ratio {len(pos)/len(neg):.1f} to 1\n")

    miss = sum(1 for r in rows if r["peak"] not in br)
    if miss:
        print(f"  NOTE: {miss:,} links whose peak is not in the breadth file, dropped")

    # ---- the (c) test: does the ratio depend on how cell-type-specific the peak is? -------------
    bins = [(1, 1), (2, 3), (4, 7), (8, 15), (16, 22), (23, 23)]
    lab = lambda lo, hi: f"{lo}" if lo == hi else f"{lo}-{hi}"
    print("  (c) IDENTITY. Positive-to-negative ratio by peak breadth, the number of cell types")
    print("      a peak is accessible in. If shared identity drives the asymmetry the ratio must")
    print("      FALL as breadth rises, because a broadly open peak carries little identity.\n")
    print(f"      {'breadth':<10}{'peaks':>9}{'pos':>9}{'neg':>7}{'ratio':>9}")
    out = []
    for lo, hi in bins:
        p = sum(1 for r in pos if lo <= br.get(r["peak"], -1) <= hi)
        n = sum(1 for r in neg if lo <= br.get(r["peak"], -1) <= hi)
        npk = sum(1 for k, v in br.items() if lo <= v <= hi)
        rat = p / n if n else float("inf")
        shown = f"{rat:>9.1f}" if n else f"{'no neg':>9}"
        print(f"      {lab(lo,hi):<10}{npk:>9,}{p:>9,}{n:>7,}{shown}")
        out.append(dict(stratum=f"breadth {lab(lo,hi)}", n_peaks=npk, n_pos=p, n_neg=n,
                        ratio=round(rat, 3) if n else ""))

    r_lo = next(o for o in out if o["stratum"] == "breadth 1")
    r_hi = next(o for o in out if o["stratum"] == "breadth 23")
    if r_lo["n_neg"] and r_hi["n_neg"]:
        print(f"\n      most specific {r_lo['ratio']:.1f} to 1   against   "
              f"most broad {r_hi['ratio']:.1f} to 1")
        verdict = ("(c) IS A DRIVER: the ratio falls as the peak gets broader, which is what "
                   "shared identity predicts" if r_lo["ratio"] > 2 * r_hi["ratio"] else
                   "(c) IS RULED OUT as the main driver: the ratio does NOT collapse on broadly "
                   "accessible peaks, where there is little identity signal to inflate it")
        print(f"      {verdict}")

    # ---- the (b) test: are negative links at less accessible peaks? -----------------------------
    ap = [acc[r["peak"]] for r in pos if r["peak"] in acc]
    an = [acc[r["peak"]] for r in neg if r["peak"] in acc]
    mp, mn = statistics.median(ap), statistics.median(an)
    print(f"\n  (b) MEASUREMENT. Mean accessibility of the peak carrying the link.")
    print(f"      positive links  median {mp:.3e}   n {len(ap):,}")
    print(f"      negative links  median {mn:.3e}   n {len(an):,}")
    print(f"      negative / positive = {mn/mp:.3f}")
    # THREE OUTCOMES, NOT TWO. The first version of this had an if/else that printed "within 5%"
    # whenever the negatives were not less accessible, which was wrong by a factor of 2.7 the first
    # time it ran: they are MORE accessible, which refutes (b) in the opposite direction rather
    # than finding no effect.
    print("      If the assay cannot see repression at closed elements, negative links should sit")
    if mn < mp * 0.95:
        print(f"      at LESS accessible peaks. THEY DO, at {mn/mp:.2f} of the positive median, "
              f"which supports (b).")
    elif mn > mp * 1.05:
        print(f"      at LESS accessible peaks. THEY DO THE OPPOSITE: negative links sit at peaks "
              f"{mn/mp:.2f} TIMES\n      MORE accessible than positive ones. (b) is refuted, and "
              f"refuted in the opposite\n      direction rather than merely unsupported.")
    else:
        print("      at LESS accessible peaks. The two are within 5%, so (b) is unsupported.")
    out.append(dict(stratum="median mean_acc, positive", n_peaks=len(ap), n_pos=len(ap), n_neg="",
                    ratio="", median_acc=f"{mp:.6e}"))
    out.append(dict(stratum="median mean_acc, negative", n_peaks=len(an), n_pos="", n_neg=len(an),
                    ratio="", median_acc=f"{mn:.6e}"))

    # ---- and the correlation strength, which bears on (a) ----------------------------------------
    rp = [abs(float(r["Correlation"])) for r in pos]
    rn = [abs(float(r["Correlation"])) for r in neg]
    print(f"\n  |r| of the links themselves: positive median {statistics.median(rp):.4f}, "
          f"negative {statistics.median(rn):.4f}")

    with open(OUT, "w", newline="") as f:
        keys = ["stratum", "n_peaks", "n_pos", "n_neg", "ratio", "median_acc"]
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for o in out:
            w.writerow({k: o.get(k, "") for k in keys})
    print(f"\n  wrote {OUT}")


if __name__ == "__main__":
    sys.exit(main())
