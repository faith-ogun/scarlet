#!/usr/bin/env python3
"""Figure 5 panel f: does the external anchor see cell-type occupancy, or only motif identity?. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import glob
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{ROOT}/outputs"
CHIP = f"{os.path.dirname(os.path.dirname(ROOT))}/analysis/_shared/chipseq_crossed"
REG = f"{OUT}/interpreted_regions"
FLOOR, WIN, NDRAW, MINSEQ = 100.0, 500, 20, 200
RNG = np.random.default_rng(20260927)

MAP = {
    "CEBPA": ["CEBPB"],
    "CTCF": ["CTCF"],
    "AP-1 family": ["FOS", "JUN", "JUNB"],
    "JUN": ["FOS", "JUN", "JUNB"],
    "GATA family": ["GATA3"],
    "NFKB1": ["NFKB1", "RELA", "RELB"],
    "RUNX family": ["RUNX1"],
}
MAL = ["Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR",
       "Basal_like_EMT", "HER2_Epithelial", "HER2_Luminal"]
NE = ["Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"]
ST = ["Stromal_CAF", "Endothelial"]


def load_chip():
    out = {}
    for f in sorted(glob.glob(f"{CHIP}/*.bed")):
        ag, cl = os.path.basename(f)[:-4].split(".")
        d = pd.read_csv(f, sep="\t", header=None, names=["chrom", "start", "end"])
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
        out[(ag, cl)] = per
    return out


def inside(per, chrom, pos):
    hit = np.zeros(len(pos), bool)
    for c in np.unique(chrom):
        m = chrom == c
        if c not in per:
            continue
        st, en = per[c]
        i = np.searchsorted(st, pos[m], side="right") - 1
        j = np.clip(i, 0, len(st) - 1)
        hit[np.flatnonzero(m)] = (i >= 0) & (pos[m] < en[j])
    return hit


def main():
    s = pd.read_csv(f"{OUT}/g4_motifs_named.csv")
    p = pd.read_csv(f"{OUT}/g4_motif_named.csv")
    med = p.groupby("motif").n_seqlets.median()
    keep = s[(s.n_patterns > 1) & (s.motif.map(med) >= FLOOR)]
    names = keep.set_index("motif").motif_name.to_dict()
    d = pd.read_csv(f"{OUT}/g5_seqlets.csv.gz")
    d = d[d.sign == "pos_patterns"].merge(p[["key", "motif"]], on="key", how="inner")
    d = d[d.motif.isin(set(keep.motif))].copy()
    chip = load_chip()
    ags = sorted({a for a, _ in chip})
    print(f"{len(ags)} antigens x 2 classes, motifs mapped: {sorted(MAP)}")

    rows = []
    for ct, x in d.groupby("cell_type"):
        f = f"{REG}/{ct}.centres.tsv"
        if not os.path.exists(f):
            continue
        reg = pd.read_csv(f, sep="\t", header=None, names=["chrom", "summit"])
        ch, su = reg.chrom.to_numpy(), reg.summit.to_numpy()
        for mo, g in x.groupby("motif"):
            nm = names[mo]
            if nm not in MAP or len(g) < MINSEQ:
                continue
            idx = g.example_idx.to_numpy()
            pos = su[idx] - WIN // 2 + ((g.start + g.end) // 2).to_numpy()
            chrom = ch[idx]
            null = [su[idx] - WIN // 2 + RNG.integers(0, WIN, len(idx)) for _ in range(NDRAW)]
            for ag in MAP[nm]:
                for cl in ("Breast", "Blood"):
                    per = chip.get((ag, cl))
                    if per is None:
                        continue
                    o = float(inside(per, chrom, pos).mean())
                    nn = np.array([inside(per, chrom, q).mean() for q in null])
                    mu, sd = float(nn.mean()), float(nn.std())
                    rows.append(dict(cell_type=ct, motif=mo, motif_name=nm, antigen=ag,
                                     tissue=cl, n_seqlets=len(idx), obs=o, null=mu,
                                     fold=o / mu if mu > 0 else np.nan,
                                     z=(o - mu) / sd if sd > 0 else np.nan))
        print(f"  {ct:26s} done")
    t = pd.DataFrame(rows)
    t.to_csv(f"{OUT}/g9_chipatlas_crossed.csv", index=False)

    w = t.pivot_table(index=["cell_type", "motif_name", "antigen"], columns="tissue",
                      values="fold").dropna().reset_index()
    w["d"] = np.log2(w.Breast / w.Blood)
    w["compartment"] = np.where(w.cell_type.isin(MAL + NE), "epithelial",
                        np.where(w.cell_type.isin(ST), "stromal", "immune"))
    w.to_csv(f"{OUT}/g9_interaction.csv", index=False)

    print(f"\n{len(w)} paired cells (same cistrome, same null, breast track against blood track)")
    print("\n  d = log2(breast fold / blood fold). Positive means the breast track fits better.")
    print(f"  {'antigen':8s} {'motif':16s} {'epi':>7s} {'imm':>7s} {'diff':>7s} {'p':>10s}  n")
    res = []
    for (ag, nm), g in w.groupby(["antigen", "motif_name"]):
        e = g.d[g.compartment == "epithelial"]
        i = g.d[g.compartment == "immune"]
        if len(e) < 4 or len(i) < 4:
            continue
        u = stats.mannwhitneyu(e, i, alternative="two-sided")
        res.append(dict(antigen=ag, motif=nm, epi=e.median(), imm=i.median(),
                        diff=e.median() - i.median(), p=u.pvalue, n_epi=len(e), n_imm=len(i)))
        print(f"  {ag:8s} {nm:16s} {e.median():+7.3f} {i.median():+7.3f} "
              f"{e.median() - i.median():+7.3f} {u.pvalue:10.3g}  {len(e)}/{len(i)}")
    R = pd.DataFrame(res)
    pv = R.p.to_numpy(); o = np.argsort(pv); n = len(pv)
    q = np.empty(n); q[o] = np.clip(np.minimum.accumulate(
        (pv[o] * n / np.arange(1, n + 1))[::-1])[::-1], 0, 1)
    R["q"] = q
    R.to_csv(f"{OUT}/g9_interaction_tests.csv", index=False)
    print(f"\n  INTERACTION significant at q < 0.05: {int((R.q < 0.05).sum())} of {len(R)} tests")
    print(f"  antigens with diff > 0 (the predicted direction): "
          f"{int((R['diff'] > 0).sum())} of {len(R)}; sign test p "
          f"{stats.binomtest(int((R['diff'] > 0).sum()), len(R), 0.5).pvalue:.3g}")
    for lab in ("CTCF", "GATA3"):
        g = R[R.antigen == lab]
        if len(g):
            print(f"  {lab:6s} ({'negative control' if lab == 'CTCF' else 'positive control'}): "
                  f"diff {g['diff'].iloc[0]:+.3f}, q {g.q.iloc[0]:.3g}")
    print("wrote g9_chipatlas_crossed.csv, g9_interaction.csv, g9_interaction_tests.csv")


if __name__ == "__main__":
    main()
