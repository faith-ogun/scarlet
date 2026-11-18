#!/usr/bin/env python3
"""Layer 5: the locus-level null and leave-one-locus-out for the lineage-matched claim. Part of the SCARLET analysis code (13_germline_risk). Paths are placeholders; see the repository README."""
import collections
import csv
import itertools
import os
import sys

import numpy as np

ROOT = "/path/to/scarlet"
CONSOL = f"{ROOT}/analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
VDIR = f"{ROOT}/analysis/layer5_gwas/data"
OUTDIR = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812"

LUM = [("Layer1a", "Luminal", "opened"), ("Layer1a", "Luminal_TamR", "opened"),
       ("Layer1b", "Luminal", "opened"), ("Layer1b", "Luminal_AR_high", "opened"),
       ("Layer1b", "Luminal_Proliferating", "opened"), ("Layer1b", "Luminal_TamR", "opened"),
       ("Layer4b", "Luminal", "gained in tumour")]
BAS = [("Layer1a", "Basal", "opened"), ("Layer1b", "Basal_Myoepithelial", "opened"),
       ("Layer1b", "Basal_like_EMT", "opened"), ("Layer1b", "Normal_Myoepithelial", "opened"),
       ("Layer4b", "Normal_Myoepithelial", "gained in tumour")]
LIN = {k: "luminal" for k in LUM}
LIN.update({k: "basal" for k in BAS})
TRAITS = {"ERpos": "fachal_ERpos.bed", "ERneg": "fachal_ERneg.bed"}


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def main():
    keys, breadth = [], []
    for r in csv.DictReader(open(need(BREADTH))):
        keys.append((r["seqnames"], int(r["start"]), int(r["end"])))
        breadth.append(int(r["breadth"]))
    pos = {k: i for i, k in enumerate(keys)}
    npk = len(keys)
    breadth = np.array(breadth)
    strat = np.digitize(breadth, [1, 2, 3, 5, 9, 17])

    bystart = collections.defaultdict(list)
    for (c, s, e), i in pos.items():
        bystart[c].append((s, e, i))
    for c in bystart:
        bystart[c].sort()

    # LOCUS UNIT: APPROXIMATELY INDEPENDENT LD BLOCK, WITH THE 1 Mb WINDOW AS A FALLBACK.
    #
    # The 1 Mb window was a proxy for "one independent signal" and it is mildly anti-conservative.
    # Fachal's own region is 1 Mb CENTRED ON THE LEAD AND MERGED WHERE OVERLAPPING, so 1 Mb is
    # their floor, not their unit: their Table 1 runs min 1.00, median 1.06, max 2.62 Mb. A fixed
    # 1 Mb grid therefore splits some single signals across two bins, which inflates the number of
    # units the leave-one-out drops and makes each drop look smaller than it is.
    #
    # The field's unit is the approximately independent LD block (Berisa and Pickrell,
    # Bioinformatics 2016;32:283-285), and for GRCh38 the deCODE-recombination rebuild by
    # MacDonald et al. This project has already held itself to that standard once, when the HER2
    # germline leg was dropped on an effective-block count of 27.7, so using blocks here makes the
    # two decisions consistent rather than importing a new convention.
    #
    # Set LOCUS_UNIT to "window" to reproduce the released 1 Mb numbers exactly.
    LOCUS_UNIT = os.environ.get("LOCUS_UNIT", "ldblock")
    global OUT
    OUT = (f"{OUTDIR}/l5_locus_level_null.csv" if LOCUS_UNIT == "ldblock"
           else f"{OUTDIR}/l5_locus_level_null_1mb.csv")
    blocks = collections.defaultdict(list)
    if LOCUS_UNIT == "ldblock":
        for line in open(need(f"{VDIR}/ldblocks/deCODE_EUR_LD_blocks_GRCh38.bed")):
            c, a, b = line.split()[:3]
            blocks[c].append((int(a), int(b)))
        for c in blocks:
            blocks[c].sort()
        nb = sum(len(v) for v in blocks.values())
        assert nb == 1361, f"expected 1,361 autosomal EUR blocks, read {nb}"
        print(f"  locus unit: approximately independent LD block, {nb:,} autosomal EUR blocks")
    else:
        print("  locus unit: 1 Mb window (the released proxy)")

    def locus_of(c, vs):
        if LOCUS_UNIT != "ldblock":
            return (c, vs // 1_000_000)
        for a, b in blocks.get(c, []):
            if a <= vs < b:
                return (c, a)
        return (c, vs // 1_000_000, "unblocked")   # outside every block, kept as its own unit

    # variant -> peak, and variant -> locus
    hits = {}
    for tr, fn in TRAITS.items():
        per_locus = collections.defaultdict(set)
        all_loci = set()
        nv = 0
        for line in open(need(f"{VDIR}/{fn}")):
            p = line.split()
            if len(p) < 3:
                continue
            nv += 1
            c, vs, ve = p[0], int(p[1]), int(p[2])
            loc = locus_of(c, vs)
            all_loci.add(loc)
            for s, e, i in bystart.get(c, []):
                if s <= ve <= e:  # peaks are 1-based closed, variant at BED end
                    per_locus[loc].add(i)
        hits[tr] = per_locus
        npeak = len(set().union(*per_locus.values())) if per_locus else 0
        # THE OLD LINE PRINTED len(per_locus) TWICE, so it never logged the total the Methods
        # quotes. per_locus only ever gains a key when a variant lands in a peak, so its length
        # IS the touching count; the total needs its own tally.
        print(f"  {tr:<7} {nv:>6,} variants in {len(all_loci):>3} loci, "
              f"{len(per_locus):>3} of which touch a peak, in {npeak} peaks")

    fg = collections.defaultdict(set)
    for r in csv.DictReader(open(need(CONSOL))):
        k = (r["layer"], r["group"], r["direction"])
        if k not in LIN:
            continue
        i = pos.get((r["seqnames"], int(r["start"]), int(r["end"])))
        if i is not None:
            fg[k].add(i)
    fgs = [k for k in LIN if k in fg]
    print(f"\n  {len(fgs)} foregrounds reconstructed from the consolidated table")

    masks = {}
    for k in fgs:
        m = np.zeros(npk, dtype=bool)
        m[list(fg[k])] = True
        masks[k] = m
    strata = np.unique(strat)
    pre = {s: (strat == s) for s in strata}
    fg_bystrat = {k: {s: int((masks[k] & pre[s]).sum()) for s in strata} for k in fgs}
    strat_n = {s: int(pre[s].sum()) for s in strata}

    def cells(drop_loci=()):
        carry = {}
        for tr in TRAITS:
            ids = set()
            for loc, v in hits[tr].items():
                if loc in drop_loci:
                    continue
                ids |= v
            m = np.zeros(npk, dtype=bool)
            m[list(ids)] = True
            carry[tr] = m
        out = {}
        for k in fgs:
            for tr in TRAITS:
                obs = int((masks[k] & carry[tr]).sum())
                exp = 0.0
                for s in strata:
                    ns = fg_bystrat[k][s]
                    if ns == 0:
                        continue
                    good = int((carry[tr] & pre[s]).sum())
                    if good:
                        exp += ns * good / strat_n[s]
                role = ("MATCHED" if (LIN[k], tr) in (("luminal", "ERpos"), ("basal", "ERneg"))
                        else "CROSSED")
                out.setdefault(k, {})[role] = (obs, exp)
        return out

    def paired_exact(c):
        ks = list(c)
        n = len(ks)

        def ratio(bits):
            mo = me = co = ce = 0.0
            for b, k in zip(bits, ks):
                m, x = c[k]["MATCHED"], c[k]["CROSSED"]
                a, z = (m, x) if b else (x, m)
                mo += a[0]; me += a[1]; co += z[0]; ce += z[1]
            return (mo / me) / (co / ce) if (me and co and ce) else None

        obs = ratio([1] * n)
        vals = [v for v in (ratio(b) for b in itertools.product([1, 0], repeat=n)) if v is not None]
        return obs, sum(1 for v in vals if v >= obs) / len(vals)

    print("\n" + "=" * 96)
    print("HEADLINE, measured-breadth null, paired-exact permutation over 4,096 arrangements")
    print("=" * 96)
    base = cells()
    r0, p0 = paired_exact(base)
    mo = sum(v["MATCHED"][0] for v in base.values()); me = sum(v["MATCHED"][1] for v in base.values())
    co = sum(v["CROSSED"][0] for v in base.values()); ce = sum(v["CROSSED"][1] for v in base.values())
    print(f"  matched {mo:>4} obs vs {me:>7.2f} exp = {mo/me:.2f}x")
    print(f"  crossed {co:>4} obs vs {ce:>7.2f} exp = {co/ce:.2f}x")
    print(f"  ratio {r0:.3f}x, exact p = {p0:.4f}")

    print("\n" + "=" * 96)
    print(f"LEAVE ONE LOCUS OUT ({LOCUS_UNIT}): does any single risk signal carry the result?")
    print("=" * 96)
    allloci = sorted(set(hits["ERpos"]) | set(hits["ERneg"]))
    rows = []
    for loc in allloci:
        c = cells(drop_loci={loc})
        r, p = paired_exact(c)
        lab = (f"{loc[0]}:{loc[1]}Mb" if LOCUS_UNIT != "ldblock"
               else f"{loc[0]}:{loc[1] / 1e6:.1f}Mb")
        # KEEP THE KEY, DO NOT RE-PARSE THE LABEL. The worst-two step used to recover its two
        # loci by string-splitting the printed label, which silently matched nothing the moment
        # the label format changed and reported "no drop" as though it were a result.
        rows.append(dict(locus=lab, ratio=round(r, 4), p=round(p, 5), _key=loc))
    rows.sort(key=lambda r: -r["p"])
    print(f"  {len(allloci)} loci tested. Worst ten by resulting p:")
    print(f"  {'dropped locus':<20}{'ratio':>9}{'exact p':>11}")
    for r in rows[:10]:
        flag = "   <-- loses nominal significance" if r["p"] > 0.05 else ""
        print(f"  {r['locus']:<20}{r['ratio']:>9.3f}{r['p']:>11.4f}{flag}")
    nlose = sum(1 for r in rows if r["p"] > 0.05)
    print(f"\n  {nlose} of {len(rows)} single-locus drops push p above 0.05.")

    d2 = {r["_key"] for r in rows[:2]}
    assert len(d2) == 2, f"worst-two lookup recovered {len(d2)} loci, not 2"
    r2, p2 = paired_exact(cells(drop_loci=d2))
    print(f"  dropping the worst TWO together: ratio {r2:.3f}x, exact p = {p2:.4f}")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["locus", "ratio", "p"])
        w.writeheader()
        [w.writerow({k: v for k, v in r.items() if k != "_key"}) for r in rows]
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
