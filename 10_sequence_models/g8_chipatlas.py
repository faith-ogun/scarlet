#!/usr/bin/env python3
"""Figure 5 step 8: the external anchor. Do the predicted cistromes coincide with measured binding?. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import glob
import os

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{ROOT}/outputs"
CHIP = f"{os.path.dirname(os.path.dirname(ROOT))}/analysis/_shared/chipseq"
REG = f"{OUT}/interpreted_regions"
FLOOR, WIN, NPERM, MINSEQ = 100.0, 500, 200, 200
RNG = np.random.default_rng(20260927)

# Which antigen belongs to which motif. A family motif owns every antigen in that family, because
# a 20 bp matrix cannot separate paralogues and pretending it can would build a false diagonal.
MAP = {
    "CEBPA": ["CEBPA", "CEBPB"],
    "AP-1 family": ["FOS", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND"],
    "JUN": ["FOS", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND"],
    "forkhead family": ["FOXA1"],
    "forkhead or SOX": ["FOXA1", "SOX4", "SOX9"],
    "GATA family": ["GATA3"],
    "NFIC": ["NFIB"],
    "NFKB1": ["NFKB1", "RELA", "RELB"],
    "AP2A": ["TFAP2C"],
}


def load_chip():
    """Merged intervals per antigen, as sorted start/end arrays per chromosome."""
    out = {}
    for f in sorted(glob.glob(f"{CHIP}/*.chip.bed")):
        ag = os.path.basename(f).split(".")[0]
        d = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2],
                        names=["chrom", "start", "end"])
        per = {}
        for c, g in d.groupby("chrom"):
            s = np.sort(g[["start", "end"]].to_numpy(), axis=0)
            g = g.sort_values("start")
            st, en = g.start.to_numpy(), g.end.to_numpy()
            # merge, because the tracks are concatenated and deduplicated but NOT interval-merged,
            # so an unmerged "inside a peak" test would double count nothing but could still be
            # slowed to a crawl by 859,296 overlapping intervals
            ms, me = [], []
            cs, ce = st[0], en[0]
            for a, b in zip(st[1:], en[1:]):
                if a <= ce:
                    ce = max(ce, b)
                else:
                    ms.append(cs); me.append(ce); cs, ce = a, b
            ms.append(cs); me.append(ce)
            per[c] = (np.array(ms), np.array(me))
        out[ag] = per
    return out


def inside(per, chrom, pos):
    """boolean: is each position inside a merged interval of this antigen?"""
    hit = np.zeros(len(pos), bool)
    for c in np.unique(chrom):
        m = chrom == c
        if c not in per:
            continue
        st, en = per[c]
        i = np.searchsorted(st, pos[m], side="right") - 1
        ok = i >= 0
        j = np.clip(i, 0, len(st) - 1)
        hit[np.flatnonzero(m)] = ok & (pos[m] < en[j])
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
    antigens = sorted(chip)
    print(f"{len(antigens)} antigens, {len(keep)} motifs, {d.cell_type.nunique()} cell types")

    rows = []
    for ct, x in d.groupby("cell_type"):
        f = f"{REG}/{ct}.centres.tsv"
        if not os.path.exists(f):
            print(f"  {ct}: no interpreted regions, skipped"); continue
        reg = pd.read_csv(f, sep="\t", header=None, names=["chrom", "summit"])
        ch = reg.chrom.to_numpy(); su = reg.summit.to_numpy()
        for mo, g in x.groupby("motif"):
            if len(g) < MINSEQ:
                continue
            idx = g.example_idx.to_numpy()
            pos = su[idx] - WIN // 2 + ((g.start + g.end) // 2).to_numpy()
            chrom = ch[idx]
            # the null: a uniform position in the same window of the same region
            null = np.empty((NPERM, len(idx)), np.int64)
            for k in range(NPERM):
                null[k] = su[idx] - WIN // 2 + RNG.integers(0, WIN, len(idx))
            for ag in antigens:
                per = chip[ag]
                o = float(inside(per, chrom, pos).mean())
                nn = np.array([inside(per, chrom, null[k]).mean() for k in range(0, NPERM, 10)])
                mu, sd = float(nn.mean()), float(nn.std())
                rows.append(dict(cell_type=ct, motif=mo, motif_name=names[mo], antigen=ag,
                                 n_seqlets=len(idx), obs=o, null=mu, null_sd=sd,
                                 fold=o / mu if mu > 0 else np.nan,
                                 z=(o - mu) / sd if sd > 0 else np.nan,
                                 matching=ag in MAP.get(names[mo], [])))
        print(f"  {ct:26s} done")
    t = pd.DataFrame(rows)
    t.to_csv(f"{OUT}/g8_chipatlas.csv", index=False)

    print(f"\n{len(t)} motif-by-antigen-by-cell-type cells")
    m = t[t.matching]
    print(f"  matching cells: {len(m)}; median fold {m.fold.median():.2f} against "
          f"{t[~t.matching].fold.median():.2f} for non-matching")
    # the specificity test: within a cell type and antigen, where does the matching motif rank?
    ranks = []
    for (ct, ag), g in t.groupby(["cell_type", "antigen"]):
        if not g.matching.any() or len(g) < 5:
            continue
        g = g.sort_values("fold", ascending=False).reset_index(drop=True)
        r = int(g.index[g.matching][0]) + 1
        ranks.append(dict(cell_type=ct, antigen=ag, rank=r, of=len(g),
                          pct=(r - 0.5) / len(g), fold=float(g.fold[g.matching].max())))
    R = pd.DataFrame(ranks)
    R.to_csv(f"{OUT}/g8_chipatlas_ranks.csv", index=False)
    print(f"  specificity: matching motif is top ranked in {int((R['rank'] == 1).sum())} of "
          f"{len(R)} cell-type-by-antigen tests; median percentile {R.pct.median():.3f} "
          f"(0.5 is chance)")
    from scipy import stats
    print(f"  Wilcoxon of percentile against 0.5: p "
          f"{stats.wilcoxon(R.pct - 0.5).pvalue:.3g}")
    print("\n  by compartment, the built-in negative control")
    MAL = ["Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR",
           "Basal_like_EMT", "HER2_Epithelial", "HER2_Luminal"]
    NE = ["Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"]
    ST = ["Stromal_CAF", "Endothelial"]
    for lab, cs in (("malignant epithelial", MAL), ("normal epithelial", NE),
                    ("stromal", ST), ("immune", None)):
        q = R[R.cell_type.isin(cs)] if cs else R[~R.cell_type.isin(MAL + NE + ST)]
        mm = m[m.cell_type.isin(cs)] if cs else m[~m.cell_type.isin(MAL + NE + ST)]
        print(f"    {lab:22s} median percentile {q.pct.median():.3f}  "
              f"top-ranked {int((q['rank'] == 1).sum()):3d}/{len(q):3d}  "
              f"median matching fold {mm.fold.median():.2f}")
    print("wrote g8_chipatlas.csv and g8_chipatlas_ranks.csv")


if __name__ == "__main__":
    main()
