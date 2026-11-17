#!/usr/bin/env python3
"""Is the section 6 spacing preference helical, or merely a preference for 'close'?. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import collections
import gzip
import os
import sys

import numpy as np
import pandas as pd

ROOT = "/path/to/scarlet"
OUT = f"{ROOT}/analysis/layer2b_grammar/outputs"
DST = f"{OUT}/p106_helical_periodicity.csv"
BIN, DMIN, DMAX = 2, 20, 200
BAND = (10.0, 11.0)            # the helical period band, B-form DNA is about 10.5 bp per turn
MINREG, FLOOR, NPERM = 150, 100.0, 2000   # g6_syntax.py:76 verbatim, so the pair set is section 6's
RNG = np.random.default_rng(20261002)


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def load():
    """g6's loader, unchanged, so the pair set is the same one section 6 reports on."""
    s = pd.read_csv(need(f"{OUT}/g4_motifs_named.csv"))
    p = pd.read_csv(need(f"{OUT}/g4_motif_named.csv"))
    med = p.groupby("motif").n_seqlets.median()
    keep = s[(s.n_patterns > 1) & (s.motif.map(med) >= FLOOR)]
    d = pd.read_csv(need(f"{OUT}/g5_seqlets.csv.gz"))
    d = d[d.sign == "pos_patterns"].merge(p[["key", "motif"]], on="key", how="inner")
    d = d[d.motif.isin(set(keep.motif))].copy()
    d["centre"] = (d.start + d.end) // 2
    return d, keep.set_index("motif").motif_name.to_dict()


def singles(x):
    n = x.groupby("example_idx").size()
    one = x[x.example_idx.isin(n[n == 1].index)]
    return one.set_index("example_idx").centre.to_dict()


def band_power(resid, freqs):
    """Max spectral power inside the helical band. The band, not a single frequency, because the
    period is about 10.5 and the record is short enough that the grid will not land on it."""
    lo, hi = 1.0 / BAND[1], 1.0 / BAND[0]
    sel = (freqs >= lo) & (freqs <= hi)
    if not sel.any():
        return np.nan
    sp = np.abs(np.fft.rfft(resid - resid.mean())) ** 2
    return float(sp[sel].max())


def main():
    d, names = load()
    edges = np.arange(DMIN, DMAX + BIN, BIN)
    nb = len(edges) - 1
    freqs = np.fft.rfftfreq(nb, d=BIN)
    print(f"{nb} bins of {BIN} bp over {DMIN} to {DMAX} bp; "
          f"frequency grid resolves periods down to {1/freqs[-1]:.1f} bp")
    print(f"helical band {BAND[0]} to {BAND[1]} bp\n")

    pooled_obs = np.zeros(nb)
    pooled_null = np.zeros((NPERM, nb))
    rows, npair = [], 0

    for ct, x in d.groupby("cell_type"):
        pos = {m: singles(g) for m, g in x.groupby("motif")}
        ms = sorted(pos)
        for ai in range(len(ms)):
            for bi in range(ai + 1, len(ms)):
                a, b = ms[ai], ms[bi]
                shared = sorted(pos[a].keys() & pos[b].keys())
                if len(shared) < MINREG:
                    continue
                pa = np.array([pos[a][r] for r in shared], float)
                pb = np.array([pos[b][r] for r in shared], float)
                dist = np.abs(pa - pb)
                if ((dist >= DMIN) & (dist <= DMAX)).sum() < MINREG:
                    continue
                npair += 1
                obs = np.histogram(dist, bins=edges)[0].astype(float)

                c = np.median(np.concatenate([pa, pb]))
                da = np.abs(pa - c)
                cut = np.quantile(da, [0.2, 0.4, 0.6, 0.8])
                strat = np.searchsorted(cut, da)
                sidx = [np.flatnonzero(strat == g) for g in range(5)]

                nulls = np.empty((NPERM, nb))
                for k in range(NPERM):
                    qs = np.arange(len(pb))
                    for ii in sidx:
                        if len(ii) > 1:
                            qs[ii] = ii[RNG.permutation(len(ii))]
                    nulls[k] = np.histogram(np.abs(pa - pb[qs]), bins=edges)[0]
                pooled_obs += obs
                pooled_null += nulls

                r = obs - nulls.mean(axis=0)
                po = band_power(r, freqs)
                pn = np.array([band_power(nulls[k] - nulls.mean(axis=0), freqs)
                               for k in range(min(NPERM, 400))])
                pv = (1 + (pn >= po).sum()) / (len(pn) + 1)
                rows.append(dict(cell_type=ct, motif_a=a, motif_b=b,
                                 name_a=names.get(a, a), name_b=names.get(b, b),
                                 n_regions=len(shared), band_power=round(po, 2),
                                 p=round(pv, 4)))

    print(f"{npair} pairs qualified ({MINREG}+ regions with one instance of each)\n")

    # ---- the headline: the pooled residual -------------------------------------------------------
    nullmean = pooled_null.mean(axis=0)
    resid = pooled_obs - nullmean
    obs_power = band_power(resid, freqs)
    null_power = np.array([band_power(pooled_null[k] - nullmean, freqs) for k in range(NPERM)])
    p = (1 + (null_power >= obs_power).sum()) / (NPERM + 1)

    sp = np.abs(np.fft.rfft(resid - resid.mean())) ** 2
    top = np.argsort(sp[1:])[::-1][:4] + 1
    print("POOLED, every qualifying pair")
    print(f"  observed band power {obs_power:,.0f}")
    print(f"  null  mean {null_power.mean():,.0f}, 95th pct {np.percentile(null_power,95):,.0f}")
    print(f"  p = {p:.4f}   ({int((null_power >= obs_power).sum())} of {NPERM} permutations reached it)")
    print("  strongest periods in the residual, for orientation:")
    for t in top:
        print(f"      period {1/freqs[t]:6.1f} bp   power {sp[t]:,.0f}")

    verdict = ("HELICAL PERIODICITY DETECTED. The spacing preference ripples with a period in the "
               "10 to 11 bp band,\n  which is the turn of B-form DNA, so the constraint is physical "
               "and not merely a preference for\n  proximity." if p < 0.05 else
               "NO HELICAL PERIODICITY. The spacing preference does not ripple at the turn of the "
               "DNA helix.\n  Section 6's result stays what it is, a preference for proximity, and "
               "the stronger physical reading\n  is ruled out rather than left untested.")
    print(f"\n  {verdict}")

    # per pair, with BH. A raw p-value count is not a result when 400 permutations floor the
    # p-value at 1/401 and several hundred pairs are tested.
    rows = sorted(rows, key=lambda r: r["p"])
    m = len(rows)
    pv = np.array([r["p"] for r in rows])
    q = np.minimum.accumulate((pv * m / np.arange(1, m + 1))[::-1])[::-1].clip(0, 1)
    for r, qi in zip(rows, q):
        r["q"] = round(float(qi), 4)
    print(f"\n  per pair: {int((pv < 0.05).sum())} of {m} at raw p < 0.05 "
          f"({0.05*m:.0f} expected by chance), {int((q < 0.05).sum())} survive BH")
    for r in rows[:5]:
        print(f"      {r['name_a']:<14}x {r['name_b']:<14}{r['cell_type']:<22} "
              f"p {r['p']:.4f}  q {r['q']:.3f}  n {r['n_regions']}")

    pd.DataFrame(rows).to_csv(DST, index=False)
    pd.DataFrame({"distance_bin_mid": edges[:-1] + BIN / 2, "observed": pooled_obs,
                  "null_mean": nullmean, "residual": resid}).to_csv(
        DST.replace(".csv", "_pooled.csv"), index=False)
    print(f"\n  wrote {DST}\n  wrote {DST.replace('.csv','_pooled.csv')}")


if __name__ == "__main__":
    sys.exit(main())
