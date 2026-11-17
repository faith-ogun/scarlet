#!/usr/bin/env python3
"""Recompute ONLY the ABC pilot's `link` AUPRC, both ways, without touching activity. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import csv, gzip, re, bisect, sys
from collections import defaultdict
import numpy as np
from sklearn.metrics import average_precision_score

ROOT = "/path/to/scarlet"
B = f"{ROOT}/analysis/layer3_peak2gene"
CPM = f"{ROOT}/analysis/alphagenome/outputs/peak_activity_by_celltype_v3_CPM.tsv.gz"
TSSF = f"{ROOT}/build/annotation_rna/outputs/gene_tss.csv"
GAMMA = 0.87


def contact(d):
    return (abs(d) + 5000) ** (-GAMMA)


def main():
    # peak coordinates only, from the CPM matrix's peak column. No activity is read.
    pmid, prec = defaultdict(list), defaultdict(list)
    with gzip.open(CPM, "rt") as fh:
        next(fh)
        for line in fh:
            p = line.split("\t", 1)[0]
            c, s, e = re.split("[:-]", p)
            s, e = int(s), int(e)
            prec[c].append(((s + e) // 2, s, e))
    n = sum(len(v) for v in prec.values())
    if n != 627812:
        sys.exit(f"expected 627,812 peaks, read {n:,}")
    for c in prec:
        prec[c].sort(); pmid[c] = [t[0] for t in prec[c]]
    print(f"{n:,} peak coordinates read from the CPM matrix (coordinates only)")

    tss = {r["symbol"]: (r["chr"], int(r["tss"])) for r in csv.DictReader(open(TSSF))}

    rows = []
    for f in ("EPCrisprBenchmark_combined_data.heldout_5_cell_types.GRCh38.tsv.gz",
              "EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz"):
        rows += list(csv.DictReader(gzip.open(f"{B}/benchmark/{f}", "rt"), delimiter="\t"))
    seen, pairs = set(), []
    for r in rows:
        k = (r["chrom"], r["chromStart"], r["chromEnd"], r["measuredGeneSymbol"], r["CellType"])
        if k not in seen:
            seen.add(k); pairs.append(r)

    def links(pick):
        out, best = {}, {}
        for x in csv.DictReader(open(f"{B}/outputs/Layer3_peak2gene_links.csv")):
            p, rr = x["peak"], abs(float(x["Correlation"]))
            if pick == "released":
                out[p] = x["gene"]
            elif p not in best or rr > best[p]:
                best[p] = rr; out[p] = x["gene"]
        return out

    def overlapping(c, s, e):
        P = pmid.get(c)
        if not P:
            return []
        j = bisect.bisect_right(P, e) - 1; out = []
        while j >= 0 and prec[c][j][0] >= s - 2000:
            m, ps, pe = prec[c][j]
            if ps <= e and pe >= s:
                out.append((ps, pe))
            j -= 1
        return out

    print(f"\n{'pick':<10}{'arm':<14}{'pairs':>7}{'pos':>6}{'base':>8}{'dist':>8}{'link':>8}")
    res = {}
    for pick in ("released", "best"):
        L = links(pick)
        for distal in (False, True):
            y, s_dist, s_link = [], [], []
            for r in pairs:
                g = r["measuredGeneSymbol"]
                if g not in tss:
                    continue
                try:
                    dT = abs(float(r["distanceToTSS"]))
                except (TypeError, ValueError):
                    continue
                if distal and dT <= 10000:
                    continue
                c = r["chrom"]; es, ee = int(r["chromStart"]), int(r["chromEnd"])
                ols = overlapping(c, es, ee)
                if not ols:
                    continue
                gc, gt = tss[g]
                if gc != c:
                    continue
                d = abs((es + ee) // 2 - gt)
                y.append(1 if str(r["Regulated"]).lower() in ("true", "1") else 0)
                s_dist.append(contact(d))
                s_link.append(1 if any(L.get(f"{c}:{ps}-{pe}") == g for ps, pe in ols) else 0)
            y = np.array(y)
            ap = lambda s: average_precision_score(y, np.array(s))
            arm = "DISTAL >10kb" if distal else "ALL"
            res[(pick, arm)] = (len(y), int(y.sum()), y.mean(), ap(s_dist), ap(s_link))
            print(f"{pick:<10}{arm:<14}{len(y):>7,}{int(y.sum()):>6}{y.mean():>8.3f}"
                  f"{ap(s_dist):>8.3f}{ap(s_link):>8.3f}")

    print("\nCONTROL: `dist` must reproduce the published 0.365 (ALL) and 0.191 (DISTAL) if the")
    print("pair set is the same one the pilot built.")
    for arm, want in (("ALL", 0.365), ("DISTAL >10kb", 0.191)):
        got = res[("released", arm)][3]
        print(f"  {arm:<14} published {want}   recomputed {got:.3f}   "
              f"{'MATCH' if abs(got - want) < 0.002 else 'DOES NOT MATCH, do not use this run'}")


if __name__ == "__main__":
    sys.exit(main())
