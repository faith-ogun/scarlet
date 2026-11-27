#!/usr/bin/env python3
"""P28: the locus card's Contact row from primary breast tumour HiChIP (the genes a region reaches, ranked by measured contact; where the nearest gene ranks; contact beyond distance; the luminal over basal ratio), for three exemplar elements or a region given on the command line; writes p28_locus_card_contact.json. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import collections
import csv
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from abc_yost_stage3_dense import NPZ, TSS, Contact, need

ROOT = "/path/to/scarlet"
OUT = f"{ROOT}/analysis/layer3_peak2gene/outputs/abc_yost"
WIN = 500_000
EXEMPLARS = [
    ("chr11:69515134-69515634", "the CCND1 exemplar: four ER-positive credible causal variants"),
    ("chr17:39700000-39700500", "inside the ERBB2 amplicon, where the atlas sees one block"),
    ("chr8:127400000-127400500", "near MYC, the most recurrently gained locus in the atlas"),
]


class ContactRow:
    def __init__(self):
        self.arms = {}
        for a in ("luminal", "basal", "HER2"):
            try:
                self.arms[a] = Contact(NPZ, a)
            except Exception:
                pass
        self.bin = self.arms["luminal"].res
        self.tss = collections.defaultdict(list)
        for r in csv.DictReader(open(need(TSS))):
            self.tss[r["chr"]].append((int(r["tss"]), r["symbol"]))
        for c in self.tss:
            self.tss[c].sort()
        # the measured decay curve, so "beyond distance" means beyond what this map actually does
        ct = self.arms["luminal"]
        tot = np.zeros(ct.maxd + 1); cnt = np.zeros(ct.maxd + 1)
        for c in sorted(ct.chroms):
            kr, _ = ct._arrs(c)
            fin = np.isfinite(kr)
            tot += np.where(fin, kr, 0.0).sum(axis=0)
            cnt += fin.sum(axis=0)
        self.expected = np.divide(tot, np.maximum(cnt, 1))

    def row(self, region):
        c, se = region.split(":")
        s, e = (int(x) for x in se.replace(",", "").split("-"))
        mid = (s + e) // 2
        pb = s // self.bin
        genes = [(g, t) for t, g in self.tss.get(c, []) if abs(t - mid) <= WIN]
        out = {"region": region, "chrom": c, "start": s, "end": e,
               "genes_in_window": len(genes), "reaches": []}
        if not genes:
            out["note"] = "no annotated TSS within 500 kb"
            return out
        for g, t in genes:
            d = abs(t - mid)
            sep = min(abs(t // self.bin - pb), self.arms["luminal"].maxd)
            vals = {}
            for a, ct in self.arms.items():
                k, _ = ct.get(c, pb, t // self.bin)
                vals[a] = k
            ex = self.expected[sep]
            out["reaches"].append({
                "gene": g, "distance": d,
                "luminal": round(vals.get("luminal", 0.0), 4),
                "basal": round(vals.get("basal", 0.0), 4),
                "HER2": round(vals.get("HER2", 0.0), 4),
                "residual": round(vals.get("luminal", 0.0) / ex, 3) if ex > 0 else None,
                "log2_lum_basal": round(math.log2((vals.get("luminal", 0.0) + .05) /
                                                  (vals.get("basal", 0.0) + .05)), 3),
            })
        out["reaches"].sort(key=lambda r: -r["luminal"])
        nearest = min(out["reaches"], key=lambda r: r["distance"])
        out["nearest_gene"] = nearest["gene"]
        out["nearest_distance"] = nearest["distance"]
        out["nearest_contact_rank"] = out["reaches"].index(nearest) + 1
        out["top_gene"] = out["reaches"][0]["gene"]
        out["top_is_nearest"] = out["top_gene"] == out["nearest_gene"]
        return out

    def render(self, r, note=""):
        L = []
        L.append(f"CONTACT   {r['region']}" + (f"   ·   {note}" if note else ""))
        L.append("  source          Yost et al. 2025 TCGA-HiChIP, 13 primary breast tumours,")
        L.append("                  10 kb bins, KR-balanced, 83.5% of within-window pairs covered")
        if not r["reaches"]:
            L.append("  reaches         " + r.get("note", "nothing in range"))
            return "\n".join(L)
        L.append(f"  in range        {r['genes_in_window']} genes within 500 kb")
        L.append("  reaches         " + "  ".join(
            f"{x['gene']} ({x['distance']//1000} kb, {x['luminal']:.2f})"
            for x in r["reaches"][:4]))
        rank = r["nearest_contact_rank"]
        same = "and it is the most contacted" if r["top_is_nearest"] else \
               f"but it ranks {rank} of {len(r['reaches'])} by contact"
        L.append(f"  nearest         {r['nearest_gene']} at {r['nearest_distance']//1000} kb, {same}")
        top = r["reaches"][0]
        if top["distance"] >= 100_000 and top["residual"]:
            verdict = ("above" if top["residual"] > 1.2 else
                       "below" if top["residual"] < 0.8 else "at")
            L.append(f"  beyond distance {top['residual']:.2f}x the measured expectation at "
                     f"{top['distance']//1000} kb, {verdict} it")
        else:
            L.append("  beyond distance not reported under 100 kb: contact carries no information")
            L.append("                  there, so a number would only invite over-reading")
        lean = ("luminal" if top["log2_lum_basal"] > -0.76 else "basal")
        L.append(f"  lineage         log2(luminal/basal) {top['log2_lum_basal']:+.2f} to "
                 f"{top['gene']}, leaning {lean}")
        L.append("                  (interpretable BETWEEN regions; the absolute value carries an")
        L.append("                   arm-level offset, so it is not a claim about this locus alone)")
        if "HER2" in self.arms:
            L.append(f"  HER2            {top['HER2']:.2f}, n=1 tumour, exploratory, never in a statistic")
        return "\n".join(L)


def main():
    cr = ContactRow()
    regions = sys.argv[1:]
    todo = [(r, "") for r in regions] if regions else EXEMPLARS
    print("=" * 96)
    print("P28: the locus card Contact row")
    print("=" * 96)
    print(f"arms loaded: {', '.join(cr.arms)}   resolution {cr.bin:,} bp\n")
    rows = []
    for reg, note in todo:
        r = cr.row(reg)
        rows.append(r)
        print(cr.render(r, note))
        print()
    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/p28_locus_card_contact.json", "w") as f:
        json.dump(rows, f, indent=1)
    print(f"wrote {OUT}/p28_locus_card_contact.json")
    print("\nThe renderer is importable: ContactRow().row(region) returns the structured form and")
    print(".render() the card text, so the portal calls one object rather than reimplementing it.")


if __name__ == "__main__":
    main()
