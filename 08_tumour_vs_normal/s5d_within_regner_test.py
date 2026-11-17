#!/usr/bin/env python3
"""Section 5d: the within-Regner control, and what it does to section 5. Part of the SCARLET analysis code (08_tumour_vs_normal). Paths are placeholders; see the repository README."""
import collections
import csv
import math
import os
import sys

import numpy as np

ROOT = "/path/to/scarlet"
RX = f"{ROOT}/analysis/reactivation/outputs"
CONSOL = f"{ROOT}/analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"
OUT = f"{RX}/s5d_within_regner_result.csv"
MIN_CELLS, NPERM, SEED = 50, 4000, 1


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}\nRun s5d_within_regner.R (job 5215993) and rsync back.")
    return p


def spearman(a, b):
    from scipy.stats import spearmanr
    return spearmanr(a, b).statistic


def partial(x, y, Z):
    """Pearson partial correlation of x and y given the columns of Z."""
    A = np.column_stack([np.ones(len(x))] + [z for z in Z])
    bx, *_ = np.linalg.lstsq(A, x, rcond=None)
    by, *_ = np.linalg.lstsq(A, y, rcond=None)
    rx, ry = x - A @ bx, y - A @ by
    return float(np.corrcoef(rx, ry)[0, 1])


def main():
    rng = np.random.default_rng(SEED)

    counts = {r["group"]: int(r["n"])
              for r in csv.DictReader(open(need(f"{RX}/s5d_regner_group_counts.csv")))}
    keys, cols = [], collections.defaultdict(list)
    rdr = csv.DictReader(open(need(f"{RX}/s5d_regner_group_means.csv")))
    gcols = [c for c in rdr.fieldnames if "__" in c]
    for r in rdr:
        keys.append((r["seqnames"], int(r["start"]), int(r["end"])))
        for c in gcols:
            cols[c].append(float(r[c]))
    pos = {k: i for i, k in enumerate(keys)}
    if len(pos) != len(keys):
        sys.exit("coordinates not unique")
    npk = len(keys)
    G = {c: np.array(v) for c, v in cols.items()}

    print("=" * 104)
    print("SECTION 5d: THE WITHIN-REGNER CONTROL")
    print("=" * 104)
    kept, dropped = collections.defaultdict(list), []
    for c in gcols:
        ct, tis, samp = c.split("__")
        if counts.get(c, 0) < MIN_CELLS:
            dropped.append((c, counts.get(c, 0)))
            continue
        kept[(ct, tis)].append(c)
    print(f"\nGroups kept at the {MIN_CELLS}-nucleus floor:")
    for (ct, tis), v in sorted(kept.items()):
        n = sum(counts[c] for c in v)
        print(f"  {ct:<24} {tis:<7} {len(v):>2} samples, {n:>7,} nuclei")
    if dropped:
        print(f"  dropped below floor: {', '.join(f'{c.split('__')[2]}({n})' for c, n in dropped)}")

    # ---- the within-Regner tumour axis, sample-level means ----
    tumour_axis = {}
    for ct in ("Luminal", "Normal_Myoepithelial"):
        tn, nn = kept.get((ct, "Tumour"), []), kept.get((ct, "Normal"), [])
        if not tn or not nn:
            print(f"  {ct}: one arm empty inside Regner, skipping")
            continue
        tumour_axis[ct] = (np.mean([G[c] for c in tn], axis=0)
                           - np.mean([G[c] for c in nn], axis=0))

    # ---- the differentiation axes, from the NEM nuclei ----
    dkeys, b, p_, m = [], [], [], []
    for r in csv.DictReader(open(need(f"{RX}/s5b_state_means.csv"))):
        dkeys.append((r["seqnames"], int(r["start"]), int(r["end"])))
        b.append(float(r["NEM_basal_myoepithelial"]))
        p_.append(float(r["NEM_luminal_progenitor"]))
        m.append(float(r["NEM_mature_luminal"]))
    order = np.array([pos[k] for k in dkeys])
    b = np.array(b); p_ = np.array(p_); m = np.array(m)
    prog = np.empty(npk); lin = np.empty(npk)
    prog[order] = p_ - 0.5 * (m + b)
    lin[order] = m - b

    breadth = np.full(npk, -1, dtype=int)
    acc = np.full(npk, np.nan)
    hit = 0
    for r in csv.DictReader(open(need(f"{RX}/s5_peak_breadth_measured.csv"))):
        i = pos.get((r["seqnames"], int(r["start"]), int(r["end"])))
        if i is None:
            continue
        breadth[i] = int(r["breadth"]); acc[i] = float(r["mean_acc"]); hit += 1
    if hit != npk:
        sys.exit(f"breadth covered {hit:,} of {npk:,}; refusing a partial join")
    strat = np.digitize(breadth, [1, 2, 3, 5, 9, 17])

    # ---- Q1: do the published Layer 4b sets reproduce inside Regner? ----
    tsets = collections.defaultdict(set)
    for r in csv.DictReader(open(need(CONSOL))):
        if r["layer"] != "Layer4b" or r["group"] not in ("Luminal", "Normal_Myoepithelial"):
            continue
        i = pos.get((r["seqnames"], int(r["start"]), int(r["end"])))
        if i is not None:
            tsets[(r["group"], r["direction"])].add(i)

    print("\n" + "=" * 104)
    print("Q1. DO THE PUBLISHED LAYER 4b SETS REPRODUCE WITH BOTH ARMS INSIDE REGNER?")
    print("=" * 104)
    print(f"{'set':<44}{'n':>7}{'predicted':<12}{'shift':>10}{'z':>8}   verdict")
    rows = []
    for (ct, direc), ids in sorted(tsets.items()):
        if ct not in tumour_axis:
            continue
        v = tumour_axis[ct]
        sm = np.zeros(npk, dtype=bool); sm[list(ids)] = True
        n = int(sm.sum())
        mu = var = 0.0
        for s in np.unique(strat):
            mm = strat == s
            ns = int((mm & sm).sum())
            if ns == 0:
                continue
            vv = v[mm]; Ns = vv.size
            mu += ns / n * vv.mean()
            if Ns > 1:
                var += ns / n**2 * vv.var(ddof=1) * max((Ns - ns) / (Ns - 1), 0.0)
        obs = float(v[sm].mean()); sd = math.sqrt(max(var, 1e-300))
        z = (obs - mu) / sd
        want = "+ (higher)" if direc == "gained in tumour" else "- (lower)"
        ok = (z > 0) == (direc == "gained in tumour")
        verdict = "REPRODUCES" if (ok and abs(z) > 3) else (
            "WRONG DIRECTION" if abs(z) > 3 else "no signal")
        print(f"{ct + ' | ' + direc:<44}{n:>7,}{want:<12}{obs - mu:>+10.4f}{z:>8.1f}   {verdict}")
        rows.append(dict(question="Q1", cell=f"{ct} | {direc}", n=n,
                         shift=round(obs - mu, 5), z=round(z, 2), verdict=verdict))

    # ---- Q2: lineage or progenitor? ----
    print("\n" + "=" * 104)
    print("Q2. DOES THE COHORT-CLEAN TUMOUR SIGNAL TRACK LINEAGE OR PROGENITOR?")
    print("=" * 104)
    print("Reactivation predicts PROGENITOR. Intensification predicts LINEAGE, positive for")
    print("Luminal and negative for Normal_Myoepithelial, each moving towards its own end.\n")
    print(f"{'cell type':<24}{'axis':<14}{'Spearman':>10}{'partial r':>11}"
          f"{'within-stratum':>16}")
    for ct, v in sorted(tumour_axis.items()):
        for an, a in (("PROGENITOR", prog), ("LINEAGE", lin)):
            rs = spearman(v, a)
            pr = partial(v, a, [breadth.astype(float), acc])
            ws, wn = 0.0, 0
            for s in np.unique(strat):
                mm = strat == s
                if mm.sum() < 500:
                    continue
                ws += np.corrcoef(v[mm], a[mm])[0, 1] * mm.sum(); wn += mm.sum()
            print(f"{ct:<24}{an:<14}{rs:>+10.3f}{pr:>+11.3f}{ws / wn:>+16.3f}")
            rows.append(dict(question="Q2", cell=f"{ct} | {an}", n=npk,
                             shift=round(rs, 4), z=round(pr, 4), verdict="correlation"))

    # ---- leave one patient out ----
    print("\n" + "=" * 104)
    print("LEAVE ONE TUMOUR PATIENT OUT: is any single donor carrying the answer?")
    print("=" * 104)
    for ct in sorted(tumour_axis):
        tn, nn = kept[(ct, "Tumour")], kept[(ct, "Normal")]
        if len(tn) < 3:
            print(f"  {ct}: only {len(tn)} tumour samples, skipping")
            continue
        base = np.mean([G[c] for c in nn], axis=0)
        vals = {}
        for drop in tn:
            v = np.mean([G[c] for c in tn if c != drop], axis=0) - base
            vals[drop.split("__")[2]] = (np.corrcoef(v, lin)[0, 1],
                                         np.corrcoef(v, prog)[0, 1])
        lr = [x[0] for x in vals.values()]; pr_ = [x[1] for x in vals.values()]
        print(f"  {ct}: LINEAGE r ranges {min(lr):+.3f} to {max(lr):+.3f} over "
              f"{len(vals)} leave-one-out fits")
        print(f"  {'':<{len(ct)}}  PROGENITOR r ranges {min(pr_):+.3f} to {max(pr_):+.3f}")
        worst = min(vals.items(), key=lambda kv: abs(kv[1][0]))
        print(f"  {'':<{len(ct)}}  weakest without: {worst[0]} (LINEAGE r {worst[1][0]:+.3f})")

    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}")
    print("=" * 104)


if __name__ == "__main__":
    main()
