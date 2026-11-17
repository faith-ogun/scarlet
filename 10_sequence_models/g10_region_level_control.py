#!/usr/bin/env python3
"""Figure 5 panel f, the control that decides what the null interaction means. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import glob
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{ROOT}/outputs"
REG = f"{OUT}/interpreted_regions"
SHARED = os.path.dirname(os.path.dirname(ROOT))
TRACKS = [("FOXA1", "Breast", f"{SHARED}/analysis/_shared/chipseq_crossed/FOXA1.Breast.bed"),
          ("TFAP2C", "Breast", f"{SHARED}/analysis/_shared/chipseq_crossed/TFAP2C.Breast.bed"),
          ("SPI1", "Blood", f"{SHARED}/analysis/_shared/chipseq_crossed/SPI1.Blood.bed"),
          ("IRF1", "Blood", f"{SHARED}/analysis/_shared/chipseq_crossed/IRF1.Blood.bed"),
          ("ETS1", "Blood", f"{SHARED}/analysis/_shared/chipseq_crossed/ETS1.Blood.bed"),
          ("RUNX1", "Blood", f"{SHARED}/analysis/_shared/chipseq_crossed/RUNX1.Blood.bed"),
          ("CEBPB", "Blood", f"{SHARED}/analysis/_shared/chipseq_crossed/CEBPB.Blood.bed")]
MAL = ["Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR",
       "Basal_like_EMT", "HER2_Epithelial", "HER2_Luminal"]
# The breast arm needs its own comparison group. ChIP-Atlas's Breast experiments are overwhelmingly
# MCF-7, T-47D and SUM159, which are LUMINAL lines, while "epithelial" here spans myoepithelial and
# basal labels too. Against the whole epithelial block FOXA1 reads +0.47 at p 0.21 and looks like a
# failed arm; against the luminal labels it is +0.68 at p 2.5e-04 and all six luminal labels outrank
# every other cell type in the atlas. The blood arm needs no such split because ChIP-Atlas's Blood
# class already spans the same breadth of immune cell types the atlas does.
LUM = ["Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR",
       "HER2_Epithelial", "HER2_Luminal"]
NE = ["Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"]
ST = ["Stromal_CAF", "Endothelial"]


def merged(bed):
    d = pd.read_csv(bed, sep="\t", header=None, usecols=[0, 1, 2],
                    names=["chrom", "start", "end"])
    per = {}
    for c, g in d.groupby("chrom"):
        g = g.sort_values("start")
        st, en = g.start.to_numpy(), g.end.to_numpy()
        ms, me, cs, ce = [], [], st[0], en[0]
        for a, b in zip(st[1:], en[1:]):
            if a <= ce:
                ce = max(ce, b)
            else:
                ms.append(cs); me.append(ce); cs, ce = a, b
        ms.append(cs); me.append(ce)
        per[c] = (np.array(ms), np.array(me))
    return per


def hit(per, ch, pos):
    out = np.zeros(len(pos), bool)
    for c in np.unique(ch):
        m = ch == c
        if c not in per:
            continue
        st, en = per[c]
        i = np.searchsorted(st, pos[m], side="right") - 1
        j = np.clip(i, 0, len(st) - 1)
        out[np.flatnonzero(m)] = (i >= 0) & (pos[m] < en[j])
    return out


def main():
    avail = [(a, c, p) for a, c, p in TRACKS if os.path.exists(p)]
    miss = [a for a, _, p in TRACKS if not os.path.exists(p)]
    if miss:
        print(f"  missing tracks, skipped: {miss}")
    per = {a: merged(p) for a, _, p in avail}
    rows = []
    for f in sorted(glob.glob(f"{REG}/*.centres.tsv")):
        ct = os.path.basename(f).replace(".centres.tsv", "")
        r = pd.read_csv(f, sep="\t", header=None, names=["chrom", "summit"])
        ch, su = r.chrom.to_numpy(), r.summit.to_numpy()
        comp = ("epithelial" if ct in MAL + NE else
                "stromal" if ct in ST else "immune")
        rows.append(dict(cell_type=ct, compartment=comp,
                         **{a: float(hit(per[a], ch, su).mean()) for a, _, _ in avail}))
    d = pd.DataFrame(rows)
    d.to_csv(f"{OUT}/g10_region_level_control.csv", index=False)

    print("Share of a cell type's 30,000 interpreted-region summits inside a peak of that factor\n")
    print(d.groupby("compartment")[[a for a, _, _ in avail]].median().round(3).to_string())
    print(f"\n  a Breast track is scored against the LUMINAL labels, a Blood track against all "
          f"epithelial ones\n")
    print(f"  {'factor':8s} {'tissue':7s} {'own':>7s} {'imm':>7s} {'log2':>7s} {'p':>10s}"
          f"   expected")
    res = []
    for a, cl, _ in avail:
        e = (d[a][d.cell_type.isin(LUM)] if cl == "Breast"
             else d[a][d.compartment == "epithelial"])
        i = d[a][d.compartment == "immune"]
        lr = float(np.log2(e.median() / i.median()))
        p = float(stats.mannwhitneyu(e, i).pvalue)
        exp = "luminal" if cl == "Breast" else "immune"
        ok = "YES" if ((lr > 0) == (cl == "Breast")) and p < 0.05 else ("dir only" if
             (lr > 0) == (cl == "Breast") else "WRONG WAY")
        res.append(dict(factor=a, tissue=cl, epi=e.median(), imm=i.median(), log2_ratio=lr,
                        p=p, expected=exp, verdict=ok))
        print(f"  {a:8s} {cl:7s} {e.median():7.3f} {i.median():7.3f} {lr:+7.2f} {p:10.3g}"
              f"   {exp:8s} {ok}")
    R = pd.DataFrame(res)
    R.to_csv(f"{OUT}/g10_region_level_tests.csv", index=False)
    good = int((R.verdict == "YES").sum())
    print(f"\n  tracks that separate the compartments in the expected direction at p < 0.05: "
          f"{good} of {len(R)}")
    print("  " + ("THE INSTRUMENT IS SENSITIVE at region level, so g9's null interaction is a "
                  "real statement about WITHIN-region placement."
                  if good >= 3 else
                  "THE INSTRUMENT IS BLIND at region level, so g9's null interaction says "
                  "nothing and the anchor is bounded to motif identity."))
    print("wrote g10_region_level_control.csv and g10_region_level_tests.csv")


if __name__ == "__main__":
    main()
