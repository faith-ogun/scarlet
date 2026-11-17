#!/usr/bin/env python3
"""Figure 5 step 6: does the lexicon have a grammar, or only a vocabulary?. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{ROOT}/outputs"
FLOOR, NPERM, MINREG = 100.0, 2000, 150
BIN, MAXD = 10, 460
MINEXP = 5                     # expected count a bin needs before it can be the maximum
NEAR = (20, 100)               # the spacing band the orientation test uses
RNG = np.random.default_rng(20260927)


def load():
    s = pd.read_csv(f"{OUT}/g4_motifs_named.csv")
    p = pd.read_csv(f"{OUT}/g4_motif_named.csv")
    med = p.groupby("motif").n_seqlets.median()
    keep = s[(s.n_patterns > 1) & (s.motif.map(med) >= FLOOR)]
    d = pd.read_csv(f"{OUT}/g5_seqlets.csv.gz")
    d = d[d.sign == "pos_patterns"].merge(p[["key", "motif"]], on="key", how="inner")
    d = d[d.motif.isin(set(keep.motif))].copy()
    d["centre"] = (d.start + d.end) // 2
    return d, keep.set_index("motif").motif_name.to_dict()


def singles(x):
    """Region -> (position, strand) for the regions where this motif occurs exactly once."""
    n = x.groupby("example_idx").size()
    one = x[x.example_idx.isin(n[n == 1].index)]
    return (one.set_index("example_idx").centre.to_dict(),
            one.set_index("example_idx").is_revcomp.to_dict())


def run_cell_type(d, ct, names):
    x = d[d.cell_type == ct]
    pos, strand = {}, {}
    for m, g in x.groupby("motif"):
        pos[m], strand[m] = singles(g)
    edges = np.arange(0, MAXD + BIN, BIN)
    mid = edges[:-1] + BIN / 2
    rows, hists = [], []
    ms = sorted(pos)
    for ai in range(len(ms)):
        for bi in range(ai + 1, len(ms)):
            a, b = ms[ai], ms[bi]
            shared = sorted(pos[a].keys() & pos[b].keys())
            if len(shared) < MINREG:
                continue
            pa = np.array([pos[a][r] for r in shared])
            pb = np.array([pos[b][r] for r in shared])
            sa = np.array([strand[a][r] for r in shared])
            sb = np.array([strand[b][r] for r in shared])
            dist = np.abs(pa - pb)
            ok = dist <= MAXD
            if ok.sum() < MINREG:
                continue
            obs = np.histogram(dist[ok], bins=edges)[0]
            near = ok & (dist >= NEAR[0]) & (dist <= NEAR[1])
            same_obs = float((sa[near] == sb[near]).mean()) if near.sum() >= 50 else np.nan

            # strata for the second null: quintiles of A's distance from the window centre
            c = np.median(np.concatenate([pa, pb]))
            da = np.abs(pa - c)
            cut = np.quantile(da, [0.2, 0.4, 0.6, 0.8])
            strat = np.searchsorted(cut, da)
            sidx = [np.flatnonzero(strat == g) for g in range(5)]

            nulls = np.empty((NPERM, len(mid)))
            snull = np.empty((NPERM, len(mid)))
            same_null = np.empty(NPERM)
            for k in range(NPERM):
                q = RNG.permutation(len(pb))
                qs = np.arange(len(pb))
                for ii in sidx:
                    if len(ii) > 1:
                        qs[ii] = ii[RNG.permutation(len(ii))]
                ds = np.abs(pa - pb[qs])
                snull[k] = np.histogram(ds[ds <= MAXD], bins=edges)[0]
                dn = np.abs(pa - pb[q])
                okn = dn <= MAXD
                nulls[k] = np.histogram(dn[okn], bins=edges)[0]
                nn = okn & (dn >= NEAR[0]) & (dn <= NEAR[1])
                same_null[k] = (sa[nn] == sb[q][nn]).mean() if nn.sum() else np.nan
            mu, sd = nulls.mean(0), nulls.std(0)
            z = np.divide(obs - mu, sd, out=np.zeros_like(mu), where=sd > 0)

            sp = (np.arange(len(mid)) >= 2) & (mu >= MINEXP)   # spacing bins with enough mass
            if not sp.any():
                continue
            k = int(np.flatnonzero(sp)[np.argmax(np.abs(z[sp]))])
            # the max statistic, recomputed inside every permutation, so the p already covers the
            # search across the 44 bins rather than pretending the winner was the only test.
            zn = np.divide(nulls - mu, sd, out=np.zeros_like(nulls), where=sd > 0)
            mx = np.abs(zn[:, sp]).max(axis=1)
            p_space = (1 + int((mx >= abs(z[k])).sum())) / (NPERM + 1)
            p_coloc = ((1 + int((np.abs(zn[:, 0]) >= abs(z[0])).sum())) / (NPERM + 1)
                       if mu[0] >= MINEXP else np.nan)
            # the same max statistic against the stratified null
            smu, ssd = snull.mean(0), snull.std(0)
            sz_bins = np.divide(obs - smu, ssd, out=np.zeros_like(smu), where=ssd > 0)
            spm = (np.arange(len(mid)) >= 2) & (smu >= MINEXP)
            if spm.any():
                ks = int(np.flatnonzero(spm)[np.argmax(np.abs(sz_bins[spm]))])
                szn = np.divide(snull - smu, ssd, out=np.zeros_like(snull), where=ssd > 0)
                mxs = np.abs(szn[:, spm]).max(axis=1)
                p_strat = (1 + int((mxs >= abs(sz_bins[ks])).sum())) / (NPERM + 1)
                z_strat, bin_strat = float(sz_bins[ks]), int(edges[ks])
            else:
                p_strat, z_strat, bin_strat = np.nan, np.nan, -1
            sz, p_strand = np.nan, np.nan
            if same_obs == same_obs and np.isfinite(same_null).sum() > NPERM / 2:
                m0, s0 = np.nanmean(same_null), np.nanstd(same_null)
                sz = (same_obs - m0) / s0 if s0 > 0 else np.nan
                dev = np.abs(same_null - m0)
                p_strand = (1 + int((dev >= abs(same_obs - m0)).sum())) / (NPERM + 1)
            rows.append(dict(cell_type=ct, motif_a=a, motif_b=b,
                             name_a=names[a], name_b=names[b], n_regions=int(ok.sum()),
                             colocate_z=float(z[0]), peak_bin=int(edges[k]),
                             peak_z=float(z[k]), obs_n=int(obs[k]), null_n=float(mu[k]),
                             same_strand=same_obs, same_strand_z=float(sz),
                             p_spacing=p_space, p_colocate=p_coloc, p_strand=p_strand,
                             strat_bin=bin_strat, strat_z=z_strat, p_strat=p_strat))
            hists.append(dict(cell_type=ct, motif_a=a, motif_b=b,
                              name_a=names[a], name_b=names[b], n_regions=int(ok.sum()),
                              obs=",".join(map(str, obs)),
                              null=",".join(f"{v:.2f}" for v in mu),
                              null_sd=",".join(f"{v:.2f}" for v in sd),
                              strat=",".join(f"{v:.2f}" for v in smu),
                              strat_sd=",".join(f"{v:.2f}" for v in ssd)))
    return rows, hists


def main():
    d, names = load()
    only = sys.argv[1:] or sorted(d.cell_type.unique())
    allrows, allh = [], []
    for ct in only:
        r, h = run_cell_type(d, ct, names)
        allrows += r; allh += h
        if r:
            top = max(r, key=lambda v: abs(v["peak_z"]))
            print(f"  {ct:26s} {len(r):4d} pairs   strongest spacing "
                  f"{top['name_a']} + {top['name_b']}  z {top['peak_z']:+.1f} at {top['peak_bin']} bp")
        else:
            print(f"  {ct:26s}    0 pairs")
    t = pd.DataFrame(allrows)
    t.to_csv(f"{OUT}/g6_syntax_pairs.csv", index=False)
    pd.DataFrame(allh).to_csv(f"{OUT}/g6_syntax_hists.csv", index=False)
    print(f"\n{len(t)} motif pairs tested across {t.cell_type.nunique()} cell types, "
          f"{t.n_regions.sum():,} region observations")
    def bh(p):
        p = np.asarray(p, float); ok = np.isfinite(p); q = np.full(len(p), np.nan)
        pv = p[ok]; o = np.argsort(pv); n = len(pv)
        adj = np.minimum.accumulate((pv[o] * n / np.arange(1, n + 1))[::-1])[::-1]
        qq = np.empty(n); qq[o] = np.clip(adj, 0, 1); q[ok] = qq
        return q
    for lab, col in (("SPACING, free null", "p_spacing"), ("SPACING, stratified null", "p_strat"),
                     ("co-location, first bin", "p_colocate"), ("strand bias", "p_strand")):
        t["q_" + col.split("_", 1)[1]] = q = bh(t[col])
        print(f"  {lab:24s} q<0.05 {int((q < 0.05).sum()):4d} of {int(np.isfinite(q).sum()):4d}"
              f"   floor p = {1 / (NPERM + 1):.2e}")
    t.to_csv(f"{OUT}/g6_syntax_pairs.csv", index=False)
    print("wrote g6_syntax_pairs.csv and g6_syntax_hists.csv")


if __name__ == "__main__":
    main()
