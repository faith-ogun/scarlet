#!/usr/bin/env python3
"""The gene-density stratification that retracted "contact backs the links". Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import bisect
import collections
import csv
import os

import numpy as np
import pandas as pd
from scipy import stats

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.abspath(os.path.join(B, "..", ".."))
TSS = f"{ROOT}/build/annotation_rna/outputs/gene_tss.csv"
A7 = f"{B}/outputs/TableA7_enhancer_gene_confidence_tiers.csv"
CONTACT = f"{B}/outputs/A7_link_contact.csv"
OUT = f"{B}/outputs/A7b_gene_density_stratified.csv"
HALF = 500_000          # TSS within 500 kb either side. See the reproduction note below.
STAT = "median"


def main():
    by_chr = collections.defaultdict(list)
    for r in csv.DictReader(open(TSS)):
        by_chr[r["chr"]].append(int(r["tss"]))
    for c in by_chr:
        by_chr[c].sort()
    print(f"TSS loaded: {sum(len(v) for v in by_chr.values()):,} on {len(by_chr)} chromosomes")

    # TableA7 already carries the measured contact per arm, written by a7_contact_join.py, so
    # there is nothing to join. A first version merged A7_link_contact.csv onto it and collided
    # every oe column into _x/_y.
    m = pd.read_csv(A7)
    print(f"links {len(m):,}; carrying measured contact "
          f"{int(m.oe_luminal.notna().sum()):,}")

    # the o/e the retracted headline used: the mean of the arms that measured the pair. HER2 is
    # one tumour and exploratory, so it is excluded here exactly as it is from every statistic.
    m["oe"] = m[["oe_luminal", "oe_basal"]].mean(axis=1)

    def density(peak):
        c, rest = peak.split(":")
        s, e = rest.split("-")
        mid = (int(s) + int(e)) // 2
        a = by_chr.get(c)
        if not a:
            return np.nan
        return bisect.bisect_right(a, mid + HALF) - bisect.bisect_left(a, mid - HALF)

    dens = {p: density(p) for p in m.peak.unique()}
    m["gene_density"] = m.peak.map(dens)
    m = m[m.oe.notna() & m.gene_density.notna()].copy()
    m["group"] = np.where(m.reassigned_from_nearest.astype(str).str.upper() == "TRUE",
                          "reassigned", "nearest-concordant")
    print(f"testable links: {len(m):,}  "
          f"({int((m.group == 'reassigned').sum()):,} reassigned, "
          f"{int((m.group == 'nearest-concordant').sum()):,} nearest-concordant)")

    rows = []
    a = m.oe[m.group == "reassigned"]
    b = m.oe[m.group == "nearest-concordant"]
    rows.append(dict(stratum="POOLED", median_density=int(m.gene_density.median()),
                     n_reassigned=len(a), n_nearest=len(b),
                     oe_reassigned=round(a.median(), 4), oe_nearest=round(b.median(), 4),
                     oe_reassigned_mean=round(a.mean(), 4), oe_nearest_mean=round(b.mean(), 4),
                     p=stats.mannwhitneyu(a, b).pvalue,
                     favours="links" if a.median() > b.median() else "nearest",
                     favours_on_mean="links" if a.mean() > b.mean() else "nearest"))
    m["q"] = pd.qcut(m.gene_density, 4, labels=["Q1 gene-poorest", "Q2", "Q3", "Q4 gene-richest"])
    for lab, g in m.groupby("q", observed=True):
        a = g.oe[g.group == "reassigned"]
        b = g.oe[g.group == "nearest-concordant"]
        rows.append(dict(stratum=str(lab), median_density=int(g.gene_density.median()),
                         n_reassigned=len(a), n_nearest=len(b),
                         oe_reassigned=round(a.median(), 4), oe_nearest=round(b.median(), 4),
                         oe_reassigned_mean=round(a.mean(), 4), oe_nearest_mean=round(b.mean(), 4),
                         p=stats.mannwhitneyu(a, b).pvalue,
                         favours="links" if a.median() > b.median() else "nearest",
                         favours_on_mean="links" if a.mean() > b.mean() else "nearest"))
    R = pd.DataFrame(rows)
    R.to_csv(OUT, index=False)
    print()
    print(R.to_string(index=False))
    rho = stats.spearmanr(m.gene_density, m.oe)
    reass = m.groupby("q", observed=True).apply(
        lambda g: (g.group == "reassigned").mean(), include_groups=False)
    print(f"\n  the mechanism: Spearman gene density against o/e = {rho.statistic:+.3f} "
          f"(p {rho.pvalue:.3g})")
    print("  reassigned rate by quartile: " +
          ", ".join(f"{k} {100*v:.1f}%" for k, v in reass.items()))
    q = R[R.stratum != "POOLED"]
    print(f"\n  on the MEDIAN: pooled favours {R.favours.iloc[0]}; conditioned it favours nearest "
          f"in {int((q.favours == 'nearest').sum())} of 4 quartiles")
    print(f"  on the MEAN:   pooled favours {R.favours_on_mean.iloc[0]}; conditioned it favours "
          f"nearest in {int((q.favours_on_mean == 'nearest').sum())} of 4 quartiles")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
