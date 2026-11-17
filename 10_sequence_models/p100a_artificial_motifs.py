#!/usr/bin/env python3
"""Part 1: build the artificial control motif library. Zheng et al.'s design. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import os
import sys

import numpy as np
import pandas as pd

ROOT = "/path/to/scarlet"
OUT = f"{ROOT}/analysis/layer2b_grammar/outputs"
DST = f"{OUT}/p100_artificial_motifs.npz"
MINHALF, SIM_MAX, PER_PARENT = 3, 0.45, 3
MAX_REAL_ADMITTED = 0.15       # the filter is void if it would admit more real motifs than this
MIN_PARENTS = 150              # the paired test's n, see the note on coverage below
RNG = np.random.default_rng(20261002)
COMP = [3, 2, 1, 0]            # A C G T -> T G C A


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def revcomp(m):
    return m[::-1][:, COMP]


def norm(m):
    """Centre each column and scale it to unit length, so a dot product of two columns IS their
    Pearson correlation. A flat column becomes zeros and contributes nothing."""
    c = m - m.mean(axis=1, keepdims=True)
    n = np.linalg.norm(c, axis=1, keepdims=True)
    return np.divide(c, n, out=np.zeros_like(c), where=n > 1e-12)


def similarity(cand, bank, banklen, Lmax, drop=None):
    """Best mean per-column Pearson over every real motif, every alignment that covers the WHOLE
    candidate, and both strands. `drop` removes one real motif, used to score a real motif against
    the library without letting it match itself."""
    L = len(cand)
    best = -1.0
    for q in (cand, revcomp(cand)):
        qn = norm(q)
        for off in range(0, Lmax - L + 1):
            ok = banklen >= off + L
            if drop is not None:
                ok = ok.copy()
                ok[drop] = False
            if not ok.any():
                continue
            r = np.einsum("nij,ij->n", bank[ok, off:off + L], qn) / L
            best = max(best, float(r.max()))
    return best


def recombine(m, c, o):
    lo, hi = m[:c], m[c:]
    return (np.vstack([hi, lo]) if o == "swap" else
            np.vstack([revcomp(lo), hi]) if o == "rc_left" else
            np.vstack([lo, revcomp(hi)]))


def main():
    z = np.load(need(f"{OUT}/g1_pfms.npz"))
    named = pd.read_csv(need(f"{OUT}/g4_motif_named.csv"))
    pos = set(named[named.sign == "pos_patterns"].key)
    keys = [k for k in z.files if k in pos]
    print(f"{len(z.files)} PFMs in g1_pfms.npz, {len(keys)} of them pos_patterns")

    pfms = {k: z[k].astype(np.float64) for k in keys}
    Lmax = max(len(v) for v in pfms.values())
    bank = np.zeros((len(keys), Lmax, 4))
    banklen = np.array([len(pfms[k]) for k in keys])
    for i, k in enumerate(keys):
        bank[i, :banklen[i]] = norm(pfms[k])
    print(f"comparison bank: {len(keys)} real motifs, lengths {banklen.min()} to {Lmax}\n")

    # ---- calibration, printed so the threshold is never a bare number ---------------------------
    samp = RNG.choice(len(keys), 150, replace=False)
    real_sim = np.array([similarity(pfms[keys[i]], bank, banklen, Lmax, drop=i) for i in samp])
    admitted = float((real_sim < SIM_MAX).mean())
    print(f"CALIBRATION, 150 real motifs scored against the library with themselves removed")
    print(f"  real motif vs library: median {np.median(real_sim):.3f}, "
          f"5th pct {np.percentile(real_sim, 5):.3f}, min {real_sim.min():.3f}")
    print(f"  at SIM_MAX = {SIM_MAX}, {admitted:.1%} of REAL motifs would wrongly pass as artificial")
    if admitted > MAX_REAL_ADMITTED:
        sys.exit(f"the filter admits {admitted:.1%} of real motifs, above {MAX_REAL_ADMITTED:.0%}; "
                 f"it is not separating artificial from real and the control is void")

    # ---- build ----------------------------------------------------------------------------------
    arts, meta, tried, sims = {}, [], 0, []
    for k in keys:
        m = pfms[k]
        L = len(m)
        plan = [(c, o) for c in range(MINHALF, L - MINHALF + 1)
                for o in ("swap", "rc_left", "rc_right")]
        RNG.shuffle(plan)
        kept = 0
        for c, o in plan:
            if kept >= PER_PARENT:
                break
            cand = recombine(m, c, o)
            tried += 1
            s = similarity(cand, bank, banklen, Lmax)
            sims.append(s)
            if s >= SIM_MAX:
                continue
            name = f"{k}|art{kept}"
            arts[name] = cand.astype(np.float32)
            meta.append(dict(artificial=name, parent=k, cut=c, orientation=o,
                             length=L, best_similarity=round(s, 4)))
            kept += 1

    sims = np.array(sims)
    parents = {r["parent"] for r in meta}
    print(f"\n{tried:,} recombinants evaluated, {len(arts):,} kept, "
          f"covering {len(parents):,} of {len(keys):,} parents")
    print(f"  recombinant vs library: median {np.median(sims):.3f}, "
          f"min {sims.min():.3f}, {(sims < SIM_MAX).mean():.1%} below {SIM_MAX}")
    for o in ("swap", "rc_left", "rc_right"):
        print(f"    {o:<9} {sum(1 for r in meta if r['orientation'] == o):>5,}")

    # ---- the two invariants that make this the right control, checked rather than claimed --------
    def ic(x):
        return 2 + (x * np.log2(np.clip(x, 1e-9, None))).sum(1)

    gc = lambda x: float(x[:, 1:3].sum())
    bad_ic, bad_gc, bad_abc, n_swap = [], [], [], 0
    for r in meta:
        p_, a_ = pfms[r["parent"]], arts[r["artificial"]].astype(np.float64)
        if not np.allclose(np.sort(ic(p_)), np.sort(ic(a_)), atol=1e-5):
            bad_ic.append(r["artificial"])
        if abs(gc(p_) - gc(a_)) > 1e-5:
            bad_gc.append(r["artificial"])
        if r["orientation"] == "swap":
            n_swap += 1
            if not np.allclose(np.sort(p_.sum(0)), np.sort(a_.sum(0)), atol=1e-5):
                bad_abc.append(r["artificial"])
    print(f"\n  column information content preserved: {len(meta) - len(bad_ic):,} of {len(meta):,}")
    print(f"  GC content preserved:                 {len(meta) - len(bad_gc):,} of {len(meta):,}")
    print(f"  all four base totals preserved:       {n_swap - len(bad_abc):,} of {n_swap:,} swaps "
          f"(rc_left and rc_right permute them by construction)")
    for lab, b in (("information content", bad_ic), ("GC content", bad_gc),
                   ("base totals under swap", bad_abc)):
        if b:
            sys.exit(f"{len(b)} recombinants changed {lab}, which recombination cannot do: {b[:3]}")
    # is the covered subset of parents a biased slice? Printed, not assumed.
    cov = np.array([len(pfms[k]) for k in keys if k in parents], float)
    unc = np.array([len(pfms[k]) for k in keys if k not in parents], float)
    icov = np.array([ic(pfms[k]).sum() for k in keys if k in parents])
    iunc = np.array([ic(pfms[k]).sum() for k in keys if k not in parents])
    print(f"\n  parents WITH an artificial child ({len(cov)}): "
          f"median length {np.median(cov):.0f}, median total IC {np.median(icov):.2f}")
    print(f"  parents WITHOUT one        ({len(unc)}): "
          f"median length {np.median(unc):.0f}, median total IC {np.median(iunc):.2f}")
    print("  the test is paired within parent, so a parent with no child does not enter it")

    if len(arts) < 500 or len(parents) < MIN_PARENTS:
        sys.exit(f"{len(arts)} artificial motifs over {len(parents)} parents is below the "
                 f"{MIN_PARENTS}-pair floor the paired test needs")

    np.savez_compressed(DST, **arts)
    pd.DataFrame(meta).to_csv(DST.replace(".npz", ".csv"), index=False)
    print(f"\n  wrote {DST}\n  wrote {DST.replace('.npz', '.csv')}")


if __name__ == "__main__":
    sys.exit(main())
