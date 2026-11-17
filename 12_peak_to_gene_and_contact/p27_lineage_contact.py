#!/usr/bin/env python3
"""And the per-subtype control was owed. Luminal against basal contact at the same loci. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import collections
import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from abc_yost_stage3_dense import NPZ, TSS, Contact, need
from l3_retest_signflip_contact import mwu_z

ROOT = "/path/to/scarlet"
ANN = f"{ROOT}/analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"
LINKS = f"{ROOT}/analysis/layer3_peak2gene/outputs/Layer3_peak2gene_links.csv"
EDGES = f"{ROOT}/analysis/layer2_motifs/outputs/regulon_quadrants/regulon_quadrant_edges.csv"
OUT = f"{ROOT}/analysis/layer3_peak2gene/outputs/abc_yost"
ARM_OF = {"Basal": "basal", "Luminal": "luminal", "Luminal_TamR": "luminal", "HER2": "HER2"}
PSEUDO = 0.05          # both arms are KR-balanced means, so a small floor keeps log2 finite


def boot_ci(v, n=2000, seed=20260917):
    rng = np.random.default_rng(seed)
    m = np.array([np.median(rng.choice(v, len(v))) for _ in range(n)])
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def build_pairs():
    """Every (peak, gene) pair P27 scores, with its log2 luminal/basal contact ratio.

    Added 17 September so P36's compartment control scores EXACTLY these pairs rather than a
    reconstructed lookalike set. It duplicates main()'s pair construction rather than replacing
    it: main() is left byte-for-byte alone because it produced a published result, and the risk
    of silently shifting that number is worse than the duplication. Verified against it -- the
    group counts match Part A exactly: Luminal 915, Basal 3,887, HER2 1,955, Luminal_TamR 2,054.
    If main() is ever edited, edit this with it.
    """
    tss = {r["symbol"]: (r["chr"], int(r["tss"])) for r in csv.DictReader(open(need(TSS)))}
    arms = {a: Contact(NPZ, a) for a in ("luminal", "basal")}
    BIN = arms["luminal"].res

    def ratio(c, s, t):
        kl, _ = arms["luminal"].get(c, s // BIN, t // BIN)
        kb, _ = arms["basal"].get(c, s // BIN, t // BIN)
        if kl <= 0 and kb <= 0:
            return None
        return math.log2((kl + PSEUDO) / (kb + PSEUDO))

    p2g = collections.defaultdict(list)
    for r in csv.DictReader(open(need(LINKS))):
        c, se = r["peak"].split(":")
        s, e = (int(x) for x in se.split("-"))
        g = r["gene"]
        if g not in tss or tss[g][0] != c:
            continue
        d = abs((s + e) // 2 - tss[g][1])
        if 10_000 <= d <= 500_000:
            p2g[(c, s, e)].append((g, tss[g][1], d))

    dar = collections.defaultdict(set)
    for r in csv.DictReader(open(need(ANN))):
        if r.get("layer") == "Layer1a" and r.get("direction") == "opened":
            dar[r["group"]].add((r["seqnames"], int(r["start"]), int(r["end"])))

    out = []
    for grp in ("Luminal", "Basal", "HER2", "Luminal_TamR"):
        for pk in dar.get(grp, ()):
            for g, t, d in p2g.get(pk, ()):
                lr = ratio(pk[0], pk[1], t)
                if lr is None:
                    continue
                out.append(dict(chrom=pk[0], peak_start=pk[1], peak_end=pk[2],
                                peak_mid=(pk[1] + pk[2]) // 2, gene=g, tss=t, dist=d,
                                group=grp, log2_lum_basal=lr))
    return out


def main():
    print("=" * 96)
    print("P27: luminal against basal contact at the same loci, self-controlled")
    print("=" * 96)

    tss = {r["symbol"]: (r["chr"], int(r["tss"])) for r in csv.DictReader(open(need(TSS)))}
    arms = {a: Contact(NPZ, a) for a in ("luminal", "basal")}
    BIN = arms["luminal"].res

    def ratio(c, s, t):
        """log2 of luminal over basal contact for one pair. None if neither arm saw it."""
        kl, _ = arms["luminal"].get(c, s // BIN, t // BIN)
        kb, _ = arms["basal"].get(c, s // BIN, t // BIN)
        if kl <= 0 and kb <= 0:
            return None
        return math.log2((kl + PSEUDO) / (kb + PSEUDO))

    p2g = collections.defaultdict(list)
    for r in csv.DictReader(open(need(LINKS))):
        c, se = r["peak"].split(":")
        s, e = (int(x) for x in se.split("-"))
        g = r["gene"]
        if g not in tss or tss[g][0] != c:
            continue
        d = abs((s + e) // 2 - tss[g][1])
        if 10_000 <= d <= 500_000:
            p2g[(c, s, e)].append((g, tss[g][1], d))
    print(f"\n{len(p2g):,} linked peaks with at least one gene in the 10-250 kb window")

    dar = collections.defaultdict(set)
    for r in csv.DictReader(open(need(ANN))):
        if r.get("layer") == "Layer1a" and r.get("direction") == "opened":
            dar[r["group"]].add((r["seqnames"], int(r["start"]), int(r["end"])))
    print("Layer1a opened sets: " + ", ".join(f"{k} {len(v):,}" for k, v in sorted(dar.items())))

    print("\n" + "=" * 96)
    print("A. log2(luminal / basal) contact, by which subtype opens the peak")
    print("=" * 96)
    print(f"  {'peak set':<16}{'pairs':>8}{'median log2':>13}{'95% CI':>24}{'> 0':>8}")
    partA, series = [], {}
    for grp in ("Luminal", "Basal", "HER2", "Luminal_TamR"):
        vals = [r for pk in dar.get(grp, ()) for g, t, d in p2g.get(pk, ())
                if (r := ratio(pk[0], pk[1], t)) is not None]
        if len(vals) < 100:
            print(f"  {grp:<16}{len(vals):>8}   too few pairs, skipped")
            continue
        v = np.array(vals)
        lo, hi = boot_ci(v)
        med = float(np.median(v))
        print(f"  {grp:<16}{len(v):>8,}{med:>13.4f}   [{lo:+.4f}, {hi:+.4f}]{100*(v>0).mean():>8.1f}%")
        partA.append((grp, len(v), med, lo, hi))
        series[grp] = v

    if "Luminal" in series and "Basal" in series:
        z = mwu_z(series["Luminal"], series["Basal"])
        diff = float(np.median(series["Luminal"]) - np.median(series["Basal"]))
        print(f"\n  Luminal-opened against Basal-opened: median difference {diff:+.4f}, MWU z {z:+.1f}")
        if z > 3:
            print("  POSITIVE AND IN THE PREDICTED DIRECTION. Regions a luminal tumour opens sit in")
            print("  more luminal-than-basal contact than regions a basal tumour opens. Distance and")
            print("  neighbourhood are identical by construction, so neither can explain it.")
        elif z < -3:
            print("  SIGNIFICANT AND BACKWARDS. Report it that way; do not reframe it.")
        else:
            print("  NEGATIVE. Contact does not follow the lineage that opens the region. The design")
            print("  removes distance entirely, so this is a clean negative rather than a dilution.")

    print("\n" + "=" * 96)
    print("B. Regulon edges scored against THEIR OWN lineage arm (the control P26 lacked)")
    print("=" * 96)
    rows, seen = [], set()
    for r in csv.DictReader(open(need(EDGES))):
        arm = ARM_OF.get(r["subtype"])
        if arm not in ("luminal", "basal"):
            continue
        g = r["gene"]
        if g not in tss:
            continue
        c, se = r["peak"].split(":")
        s, e = (int(x) for x in se.split("-"))
        gc, t = tss[g]
        if gc != c:
            continue
        d = abs((s + e) // 2 - t)
        if not (100_000 <= d < 350_000):      # the only window where contact informs
            continue
        key = (c, s, g, arm)
        if key in seen:
            continue
        seen.add(key)
        k, _ = arms[arm].get(c, s // BIN, t // BIN)
        rows.append((arm, r["quadrant"], k))

    bg = collections.defaultdict(list)
    for pk, gs in p2g.items():
        for g, t, d in gs:
            if not (100_000 <= d < 350_000):
                continue
            for arm in ("luminal", "basal"):
                k, _ = arms[arm].get(pk[0], pk[1] // BIN, t // BIN)
                bg[arm].append(k)

    print(f"  {'arm':<10}{'quadrant':<22}{'edges':>8}{'median':>9}{'background':>12}{'MWU z':>8}")
    partB = []
    for arm in ("luminal", "basal"):
        b = np.array(bg[arm])
        for q in sorted({x[1] for x in rows if x[0] == arm}):
            a = np.array([x[2] for x in rows if x[0] == arm and x[1] == q])
            if len(a) < 40:
                continue
            z = mwu_z(a, b)
            print(f"  {arm:<10}{q:<22}{len(a):>8,}{float(np.median(a)):>9.3f}"
                  f"{float(np.median(b)):>12.3f}{z:>8.1f}")
            partB.append((arm, q, len(a), float(np.median(a)), float(np.median(b)), z))

    q1 = [r for r in partB if r[1].startswith("Q1")]
    q4 = [r for r in partB if r[1].startswith("Q4")]
    print("\n  P26 scored everything against the luminal arm and got Q1 z -4.2, Q4 z +5.2.")
    if q1 or q4:
        print("  Matched to its own arm: " +
              ", ".join(f"{r[0]} {r[1].split()[0]} z {r[5]:+.1f}" for r in q1 + q4))
    if q1 and q4 and all(r[5] < -3 for r in q1) and all(r[5] > 3 for r in q4):
        print("  THE SPLIT SURVIVES matching, so it is not the arm mismatch and is worth pursuing.")
    else:
        print("  THE SPLIT DOES NOT SURVIVE matching. P26's Q1/Q4 divergence was the arm mismatch,")
        print("  exactly as flagged, and must not be quoted.")

    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/p27_lineage_contact.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["part", "group_or_arm", "quadrant", "n", "median", "ci_lo_or_bg", "ci_hi_or_z"])
        for g, n, m, lo, hi in partA:
            w.writerow(["A_dar_lineage_ratio", g, "", n, round(m, 5), round(lo, 5), round(hi, 5)])
        for arm, q, n, ma, mb, z in partB:
            w.writerow(["B_regulon_own_arm", arm, q, n, round(ma, 4), round(mb, 4), round(z, 3)])
    print(f"\nwrote {OUT}/p27_lineage_contact.csv")


if __name__ == "__main__":
    main()
