#!/usr/bin/env python3
"""Does SCARLET's candidate target-gene list agree with Fachal's own 191?. Part of the SCARLET analysis code (14_target_genes). Paths are placeholders; see the repository README."""
import collections
import csv
import importlib.util
import json
import os
import random
import sys

ROOT = "/path/to/scarlet"
FACHAL = f"{ROOT}/analysis/layer5_gwas/data/fachal_level1_target_genes.csv"
OUT = f"{ROOT}/analysis/layer5_gwas/outputs/p124_fachal_target_gene_overlap.csv"
NPERM = 10000
SEED = 20261002


def load_builder():
    sys.argv = ["p124"]
    spec = importlib.util.spec_from_file_location(
        "f7", f"{ROOT}/writing/figures/Figure7/build_F7_risk_to_genes.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def main():
    if not os.path.exists(FACHAL):
        sys.exit(f"missing {FACHAL}; it is Table 6a of 41588_2019_537_MOESM8_ESM.xlsx")
    fa = list(csv.DictReader(open(FACHAL)))
    F = {r["gene"].strip() for r in fa if r["gene"]}
    print(f"Fachal Level 1 target genes: {len(F)}  (the paper's 191)")

    m = load_builder()
    tab = m._locus_table()
    g, nlinked, nall = m._shortlist()
    supported = set(g)
    print(f"SCARLET: {len(tab)} loci reach a gene; {nlinked} linked elements, {nall} nominations")

    # the two foregrounds, and the per-locus pools behind them
    loci = [t for t in tab if t["nom"]]
    allnom = set().union(*[t["nom"] for t in loci])
    print(f"  nominated at all        {len(allnom)} genes over {len(loci)} loci")
    print(f"  with independent support {len(supported)} genes  (Figure 7e)")

    rng = random.Random(SEED)
    rows = []
    nulls = {}
    for label, keep in (("all nominations", None), ("independent support", supported)):
        fg = set()
        pools = []
        for t in loci:
            nom = t["nom"] if keep is None else (t["nom"] & keep)
            if not nom:
                continue
            fg |= nom
            pools.append((sorted(t["win"]), len(nom)))
        obs = len(fg & F)
        # locus-matched null: redraw each locus's nominations from that locus's own window
        null = []
        for _ in range(NPERM):
            drawn = set()
            for win, k in pools:
                drawn |= set(rng.sample(win, min(k, len(win))))
            null.append(len(drawn & F))
        mean = sum(null) / len(null)
        ge = sum(1 for v in null if v >= obs)
        p = (1 + ge) / (NPERM + 1)
        fold = obs / mean if mean else float("inf")
        print(f"\n  {label.upper()}: {len(fg)} genes over {len(pools)} loci")
        print(f"    in Fachal's 191        {obs}  ({100 * obs / len(fg):.1f}% of the list)")
        print(f"    locus-matched null     {mean:.2f}  (fold {fold:.2f}x)")
        print(f"    permutation p          {p:.5f}   ({ge} of {NPERM} draws reached {obs})")
        rows.append(dict(foreground=label, n_genes=len(fg), n_loci=len(pools),
                         observed_in_fachal=obs, null_mean=round(mean, 3),
                         fold=round(fold, 3), perm_p=round(p, 5), n_perm=NPERM))
        nulls[label] = null

    # ---- locus-level agreement, matched on actual COORDINATES, not on chromosome ----------------
    # Fachal's region is "chr19:16795023_17894124" and SCARLET's locus key is an LD block printed
    # as "chr19:16.8Mb". Matching on the chromosome alone would call chr1 a single locus and mean
    # nothing, so a SCARLET locus is paired to a Fachal region only when its printed megabase
    # position falls inside that region's span.
    print("\n  LOCUS-LEVEL AGREEMENT, matched on coordinates")
    freg = []
    for r in fa:
        reg = (r.get("region") or "").strip()
        if not reg or ":" not in reg:
            continue
        c, span = reg.split(":", 1)
        span = span.replace("-", "_")
        try:
            lo, hi = (int(x) for x in span.split("_")[:2])
        except ValueError:
            continue
        freg.append((c, lo, hi, r["gene"].strip()))
    byreg = collections.defaultdict(set)
    for c, lo, hi, gene in freg:
        byreg[(c, lo, hi)].add(gene)
    print(f"    Fachal nominates in {len(byreg)} distinct fine-mapping regions")

    both_loci = agree = 0
    pairs = []
    for t in loci:
        c, mb = t["locus"].split(":")
        pos = float(mb.replace("Mb", "")) * 1e6
        hits = {k: v for k, v in byreg.items()
                if k[0] == c and k[1] - 1e6 <= pos <= k[2] + 1e6}
        if not hits:
            continue
        both_loci += 1
        fs = set().union(*hits.values())
        shared = t["nom"] & fs
        if shared:
            agree += 1
        pairs.append((t["locus"], len(t["nom"]), len(fs), sorted(shared)))
    print(f"    {both_loci} SCARLET loci fall in a region where Fachal also nominates")
    print(f"    {agree} of those {both_loci} ({100 * agree / both_loci:.0f}%) share at least one gene")
    print("    locus          SCARLET  Fachal  shared")
    for loc, ns, nf, sh in sorted(pairs, key=lambda x: -len(x[3]))[:12]:
        print(f"      {loc:<13}{ns:>6}{nf:>8}  {', '.join(sh) if sh else '-'}")

    unmatched = sorted(allnom - F)
    print(f"\n  SYMBOL AUDIT. {len(unmatched)} SCARLET nominations are not in Fachal's 191.")
    print("    " + ", ".join(unmatched[:40]) + (" ..." if len(unmatched) > 40 else ""))
    print("    Inspect these before calling any of them a disagreement: Fachal's symbols are 2019")
    print("    GENCODE and SCARLET's are Cell Ranger GRCh38-2020-A.")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"\n  wrote {OUT}")

    # ---- the two files Figure 7f draws from -----------------------------------------------------
    # PER-LOCUS CONCORDANCE, in Gao et al.'s grammar: a SCARLET locus is scored only where Fachal
    # nominates in a region covering it. FULL means every gene SCARLET nominates there is also one
    # of Fachal's; PARTIAL means they share at least one but not all; DISCORDANT means they share
    # none. Loci where Fachal nominates nothing are NOT ASSESSABLE and are counted separately
    # rather than scored as disagreements, which would be wrong in SCARLET's favour or against it
    # depending on which way you read a blank.
    cls_f = OUT.replace(".csv", "_per_locus.csv")
    with open(cls_f, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["locus", "concordance", "n_scarlet", "n_scarlet_supported",
                    "n_fachal", "shared"])
        for t in loci:
            c, mb = t["locus"].split(":")
            pos = float(mb.replace("Mb", "")) * 1e6
            hits = {k: v for k, v in byreg.items()
                    if k[0] == c and k[1] - 1e6 <= pos <= k[2] + 1e6}
            nsup = len(t["nom"] & supported)
            if not hits:
                w.writerow([t["locus"], "not assessable", len(t["nom"]), nsup, 0, ""])
                continue
            fs = set().union(*hits.values())
            sh = sorted(t["nom"] & fs)
            cl = "discordant" if not sh else ("full" if t["nom"] <= fs else "partial")
            w.writerow([t["locus"], cl, len(t["nom"]), nsup, len(fs), ";".join(sh)])
    print(f"  wrote {cls_f}")

    null_f = OUT.replace(".csv", "_null.csv")
    with open(null_f, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["foreground", "draw", "n_in_fachal"])
        for lab, vals in nulls.items():
            for i, v in enumerate(vals):
                w.writerow([lab, i, v])
    print(f"  wrote {null_f}  ({NPERM:,} draws per foreground)")


if __name__ == "__main__":
    sys.exit(main())
