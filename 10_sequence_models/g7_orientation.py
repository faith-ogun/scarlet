#!/usr/bin/env python3
"""Figure 5 step 7: is "no orientation preference anywhere" a result, or a test with no power?. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{ROOT}/outputs"
FLOOR, MINREG, NEAR = 100.0, 30, (20, 100)
NPERM = 200
PAL = 0.80
RNG = np.random.default_rng(20260927)


def palindromicity(pfm):
    q = pfm / pfm.sum(axis=1, keepdims=True)
    return float(1 - np.abs(q - q[::-1, ::-1]).sum() / (2 * len(q)))


def load():
    s = pd.read_csv(f"{OUT}/g4_motifs_named.csv")
    p = pd.read_csv(f"{OUT}/g4_motif_named.csv")
    med = p.groupby("motif").n_seqlets.median()
    keep = s[(s.n_patterns > 1) & (s.motif.map(med) >= FLOOR)]
    z = np.load(f"{OUT}/g1_pfms.npz")
    pal = {}
    for mo in keep.motif:
        g = p[p.motif == mo].sort_values("n_seqlets", ascending=False)
        pal[mo] = palindromicity(z[g.iloc[0].key])
    d = pd.read_csv(f"{OUT}/g5_seqlets.csv.gz")
    d = d[d.sign == "pos_patterns"].merge(p[["key", "motif"]], on="key", how="inner")
    d = d[d.motif.isin(set(keep.motif))].copy()
    d["centre"] = (d.start + d.end) // 2
    return d, keep.set_index("motif").motif_name.to_dict(), pal


def singles(x):
    n = x.groupby("example_idx").size()
    one = x[x.example_idx.isin(n[n == 1].index)]
    return one.set_index("example_idx")[["centre", "is_revcomp"]]


def strata(d):
    """One 2x2 orientation table and one order count per (pair, cell type)."""
    out = {}
    for ct, x in d.groupby("cell_type"):
        one = {m: singles(g) for m, g in x.groupby("motif")}
        ms = sorted(one)
        for i in range(len(ms)):
            for j in range(i + 1, len(ms)):
                a, b = ms[i], ms[j]
                A, B = one[a], one[b]
                sh = A.index.intersection(B.index)
                if len(sh) < MINREG:
                    continue
                pa, pb = A.loc[sh], B.loc[sh]
                dist = (pb.centre - pa.centre).to_numpy()
                near = (np.abs(dist) >= NEAR[0]) & (np.abs(dist) <= NEAR[1])
                if near.sum() < MINREG:
                    continue
                sa = pa.is_revcomp.to_numpy()[near].astype(bool)
                sb = pb.is_revcomp.to_numpy()[near].astype(bool)
                tab = np.array([[int((sa & sb).sum()), int((sa & ~sb).sum())],
                                [int((~sa & sb).sum()), int((~sa & ~sb).sum())]])
                # order, in A's frame: positive means B lies downstream of A
                sgn = np.where(sa, -1, 1) * np.sign(dist[near])
                # THE ORDER TEST'S NULL IS NOT AUTOMATICALLY 0.5. It is 0.5 only if a motif's
                # strand is independent of where it sits in the window; if forward instances of A
                # sit left of centre and reverse ones sit right, the frame flip manufactures a
                # direction. So the same within-cell-type permutation g6 used is run here and the
                # permuted order counts are carried alongside the observed one.
                pcen = pb.centre.to_numpy()
                acen = pa.centre.to_numpy()
                saf = pa.is_revcomp.to_numpy().astype(bool)
                perm = np.empty(NPERM)
                for k in range(NPERM):
                    q = RNG.permutation(len(pcen))
                    dn = pcen[q] - acen
                    nn = (np.abs(dn) >= NEAR[0]) & (np.abs(dn) <= NEAR[1])
                    sg = np.where(saf[nn], -1, 1) * np.sign(dn[nn])
                    perm[k] = (sg > 0).sum() / max(nn.sum(), 1)
                out.setdefault((a, b), []).append(
                    (ct, tab, int((sgn > 0).sum()), int(near.sum()), perm))
    return out


def cmh(tables):
    """Cochran-Mantel-Haenszel, stratified. Returns the common odds ratio and a two-sided p."""
    num = den = 0.0
    e = v = s11 = 0.0
    for t in tables:
        n = t.sum()
        if n == 0:
            continue
        num += t[0, 0] * t[1, 1] / n
        den += t[0, 1] * t[1, 0] / n
        r1, r2 = t[0].sum(), t[1].sum()
        c1, c2 = t[:, 0].sum(), t[:, 1].sum()
        e += r1 * c1 / n
        v += r1 * r2 * c1 * c2 / (n * n * (n - 1)) if n > 1 else 0
        s11 += t[0, 0]
    if v <= 0:
        return np.nan, np.nan, np.nan
    chi = (abs(s11 - e) - 0.5) ** 2 / v
    orr = num / den if den > 0 else np.inf
    return orr, float(stats.chi2.sf(chi, 1)), float((s11 - e) / np.sqrt(v))


def bh(p):
    p = np.asarray(p, float); ok = np.isfinite(p); q = np.full(len(p), np.nan)
    pv = p[ok]; o = np.argsort(pv); n = len(pv)
    adj = np.minimum.accumulate((pv[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    qq = np.empty(n); qq[o] = np.clip(adj, 0, 1); q[ok] = qq
    return q


def main():
    d, names, pal = load()
    st = strata(d)
    rows = []
    for (a, b), items in st.items():
        tabs = [t for _, t, _, _, _ in items]
        n = sum(int(t.sum()) for t in tabs)
        orr, p, zz = cmh(tabs)
        par = sum(int(t[0, 0] + t[1, 1]) for t in tabs)
        down = sum(o for _, _, o, _, _ in items)
        wn = np.array([n_ for _, _, _, n_, _ in items], float)
        pm = np.vstack([pp for _, _, _, _, pp in items])            # NPERM per stratum
        pooled_null = (pm * wn[:, None]).sum(axis=0) / wn.sum()     # weighted, per permutation
        mu_ord, sd_ord = float(pooled_null.mean()), float(pooled_null.std())
        # order: binomial against 0.5, which A's frame makes the null by construction
        p_ord = float(stats.binomtest(down, n, 0.5).pvalue) if n else np.nan
        rows.append(dict(motif_a=a, motif_b=b, name_a=names[a], name_b=names[b],
                         cell_types=len(items), n=n, parallel=par / n,
                         odds_ratio=orr, p_orientation=p, z_orientation=zz,
                         downstream=down / n, p_order=p_ord,
                         order_null=round(mu_ord, 4), order_null_sd=round(sd_ord, 4),
                         z_order=float((down / n - mu_ord) / sd_ord) if sd_ord > 0 else np.nan,
                         pal_a=round(pal[a], 3), pal_b=round(pal[b], 3),
                         palindromic=(pal[a] >= PAL) or (pal[b] >= PAL)))
    t = pd.DataFrame(rows).sort_values("p_orientation")
    t["q_orientation"] = bh(t.p_orientation)
    t["p_order"] = 2 * stats.norm.sf(t.z_order.abs())     # against the permuted null, not 0.5
    t["q_order"] = bh(t.p_order)
    t.to_csv(f"{OUT}/g7_orientation.csv", index=False)

    print(f"{len(t)} motif pairs, pooled over the cell types each occurs in")
    print(f"  total close-pair observations: {int(t.n.sum()):,}  "
          f"(g6 tested the same data as {sum(r['cell_types'] for r in rows)} separate tests)")
    print(f"  median n per pooled pair: {t.n.median():.0f}, against {t.n.min()} to {t.n.max()}")
    print()
    for lab, q, col in (("RELATIVE ORIENTATION, parallel against antiparallel", "q_orientation",
                         "parallel"), ("ORDER, B downstream of A in A's frame", "q_order",
                                       "downstream")):
        sig = t[t[q] < 0.05]
        print(f"  {lab}")
        print(f"    q < 0.05: {len(sig)} of {len(t)};  fraction observed "
              f"{t[col].min():.3f} to {t[col].max():.3f}, median {t[col].median():.3f}")
        if len(sig):
            print(sig[["name_a", "name_b", "cell_types", "n", col, "q_" + q.split("_")[1]]]
                  .head(12).to_string(index=False))
    # what the pooled test could now have seen
    mdd = 1.96 * 0.5 / np.sqrt(t.n)
    print()
    print(f"  smallest detectable deviation from 0.5, median over pooled pairs: "
          f"{np.median(mdd):.3f} (g6 per cell type: 0.127)")
    print(f"  pairs with neither motif palindromic: {int((~t.palindromic).sum())} of {len(t)}")
    # THE AGGREGATE TEST, which is what answers "is something modest hiding under the per-pair
    # threshold". If many pairs carried a small real preference, the per-pair z scores would be
    # over-dispersed against the standard normal even where no single one clears BH. Sum of
    # squares against chi-square on its degrees of freedom, and the same for order.
    print()
    for lab, col in (("relative orientation", "z_orientation"), ("order", None)):
        if col:
            zz = t[col].dropna().to_numpy()
        else:
            zz = t.z_order.dropna().to_numpy()
        ss, df = float((zz ** 2).sum()), len(zz)
        print(f"  aggregate over all pairs, {lab}: sum of z^2 = {ss:.0f} on {df} df, "
              f"p {stats.chi2.sf(ss, df):.3g}; observed sd of z = {zz.std():.2f} against 1.00 "
              f"under no preference anywhere")
    print("wrote g7_orientation.csv")


if __name__ == "__main__":
    main()
