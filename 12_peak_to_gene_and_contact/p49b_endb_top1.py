#!/usr/bin/env python3
"""The ENdb benchmark scored fairly, one guess per peak, with the guess counts printed. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import collections
import csv
import os

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.abspath(os.path.join(B, "..", ".."))
ENDB = f"{B}/benchmark/ENdb_human_2026-09-22.csv"
CHAIN = f"{B}/benchmark/hg19ToHg38.over.chain.gz"
D1 = f"{ROOT}/FERR-deliverables/TableD1_breast_CRE_map.csv"
A7 = f"{B}/outputs/TableA7_enhancer_gene_confidence_tiers.csv"
OUT = f"{B}/outputs/Layer3_endb_benchmark_top1.txt"
CSV = f"{B}/outputs/Layer3_endb_top1_summary.csv"


def load_elements(L):
    from pyliftover import LiftOver
    lo = LiftOver(CHAIN)
    rows = list(csv.DictReader(open(ENDB, encoding="utf-8", errors="replace")))
    ends, dropped = [], collections.Counter()
    for r in rows:
        if (r.get("Type") or "").strip() == "Silencer":
            dropped["silencer entry"] += 1; continue
        if (r.get("Regulatory_State") or "").strip() != "Active":
            dropped["not Active"] += 1; continue
        c = (r.get("Chromosome") or "").strip()
        if not c.startswith("chr"):
            c = "chr" + c
        try:
            s, e = int(float(r["Start"])), int(float(r["End"]))
        except (ValueError, KeyError, TypeError):
            dropped["bad coordinates"] += 1; continue
        g = (r.get("Target_Gene") or "").strip().upper()
        if not g or g in ("-", "NA", "NONE"):
            dropped["no target gene"] += 1; continue
        b = (r.get("Genome_Build") or "").strip()
        if b == "hg19":
            a, z = lo.convert_coordinate(c, s), lo.convert_coordinate(c, e)
            if not a or not z:
                dropped["lift failed"] += 1; continue
            if a[0][0] != c or z[0][0] != c:
                dropped["lift changed chromosome"] += 1; continue
            s2, e2 = sorted((a[0][1], z[0][1]))
            if abs((e2 - s2) - (e - s)) > 0.1 * max(1, e - s):
                dropped["lift changed length >10%"] += 1; continue
            s, e = s2, e2
        elif b != "hg38":
            dropped[f"build {b} not lifted"] += 1; continue
        tissue = ((r.get("Tissue") or "") + " " + (r.get("Cell_Source") or "") + " " +
                  (r.get("Disease_Name") or "")).lower()
        ends.append((c, s, e, g, "breast" in tissue))
    L.append(f"ENdb human entries: {len(rows):,}")
    L.append(f"usable after filtering and lift: {len(ends):,}   "
             f"breast-related among them: {sum(1 for x in ends if x[4]):,}")
    L.append("dropped: " + ", ".join(f"{k} {v}" for k, v in dropped.most_common()))
    return ends


def main():
    L = []
    ends = load_elements(L)

    idx, cre = collections.defaultdict(list), {}
    with open(D1) as f:
        for r in csv.DictReader(f):
            s, e = int(r["start"]), int(r["end"])
            key = f'{r["chr"]}:{s}-{e}'          # 1-based, as p49 verified
            cre[key] = r["CRE_type"]
            for b in range(s // 10000, e // 10000 + 1):
                idx[(r["chr"], b)].append((s, e, key))

    # every link per peak, and the single best one by |correlation|
    allg, best, nearest = collections.defaultdict(set), {}, {}
    bestr = {}
    with open(A7) as f:
        for r in csv.DictReader(f):
            p, g = r["peak"], r["linked_gene"].upper()
            allg[p].add(g)
            nearest[p] = r["nearest_gene"].upper()
            try:
                c = abs(float(r["correlation"]))
            except (ValueError, TypeError):
                continue
            if p not in bestr or c > bestr[p]:
                bestr[p], best[p] = c, g

    def overlapping(c, s, e):
        out = set()
        for b in range(s // 10000, e // 10000 + 1):
            for ps, pe, key in idx.get((c, b), ()):
                if ps <= e and s <= pe:
                    out.add(key)
        return out

    def score(subset, label, rows):
        tested = have = 0
        union_hit = top1_hit = near_hit = 0
        gu = gt = gn = 0
        disc_u = collections.Counter()
        disc_t = collections.Counter()
        for c, s, e, g, _ in subset:
            tested += 1
            peaks = [k for k in overlapping(c, s, e) if k in allg]
            if not peaks:
                continue
            have += 1
            u = set().union(*(allg[k] for k in peaks))
            t = {best[k] for k in peaks if k in best}
            n = {nearest[k] for k in peaks if k in nearest}
            gu += len(u); gt += len(t); gn += len(n)
            ok_u, ok_t, ok_n = g in u, g in t, g in n
            union_hit += ok_u; top1_hit += ok_t; near_hit += ok_n
            if ok_u != ok_n:
                disc_u["ours" if ok_u else "nearest"] += 1
            if ok_t != ok_n:
                disc_t["ours" if ok_t else "nearest"] += 1

        def mcnemar(d):
            from math import comb
            b, c_ = d["ours"], d["nearest"]
            n = b + c_
            if n == 0:
                return float("nan")
            k = min(b, c_)
            return min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)

        pu, pt = mcnemar(disc_u), mcnemar(disc_t)
        L.append(f"\n== {label} ==")
        L.append(f"  elements tested {tested:,}; carrying a peak with links {have:,}")
        L.append(f"  GUESSES PER ELEMENT   union {gu / max(have,1):.2f}   "
                 f"top-1 {gt / max(have,1):.2f}   nearest {gn / max(have,1):.2f}")
        L.append(f"  union of all links   {union_hit:,} ({100*union_hit/max(have,1):.1f}%)  "
                 f"McNemar p {pu:.4g}   <- the WITHDRAWN rule, unfair")
        L.append(f"  top link per peak    {top1_hit:,} ({100*top1_hit/max(have,1):.1f}%)  "
                 f"McNemar p {pt:.4g}   <- the fair rule")
        L.append(f"  nearest gene         {near_hit:,} ({100*near_hit/max(have,1):.1f}%)")
        rows.append(dict(subset=label, n_elements=have,
                         guesses_union=round(gu / max(have, 1), 3),
                         guesses_top1=round(gt / max(have, 1), 3),
                         guesses_nearest=round(gn / max(have, 1), 3),
                         pct_union=round(100 * union_hit / max(have, 1), 2),
                         pct_top1=round(100 * top1_hit / max(have, 1), 2),
                         pct_nearest=round(100 * near_hit / max(have, 1), 2),
                         p_union=pu, p_top1=pt))

    rows = []
    score(ends, "ALL usable ENdb elements", rows)
    score([x for x in ends if x[4]], "BREAST-related only", rows)
    txt = "\n".join(L)
    open(OUT, "w").write(txt + "\n")
    with open(CSV, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(txt)
    print(f"\nwrote {OUT} and {CSV}")


if __name__ == "__main__":
    main()
