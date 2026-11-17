#!/usr/bin/env python3
"""Turn Wang 2025's breast CRISPRi screen into an ENCODE-rE2G benchmark table. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import collections
import csv
import gzip
import os
import sys

ROOT = "/path/to/scarlet"
L3 = f"{ROOT}/analysis/layer3_peak2gene"
XLSX = f"{L3}/data/breast_crispr/wang2025_MOESM7.xlsx"
TSS = f"{ROOT}/build/annotation_rna/outputs/gene_tss.csv"
ALIAS = f"{L3}/benchmark/hgnc_symbol_aliases.tsv.gz"
OUT = f"{L3}/benchmark/Wang2025_breast_CRISPRi.GRCh38.tsv.gz"
LOCUS_TOL = 100_000   # above this, the same symbol is a different locus, not a different TSS

LINES = {"MDA-MB-361": ("MDAMB361-local (no filter)", "MDAMB361-local (filter)", "ER+ luminal"),
         "MDA-MB-231": ("MDAMB231-local (no filter)", "MDAMB231-local (filter)", "basal / TNBC")}

COLS = ["chrom", "chromStart", "chromEnd", "name", "EffectSize", "chrTSS", "startTSS", "endTSS",
        "measuredGeneSymbol", "wangGeneSymbol", "Significant", "ValidConnection", "CellType",
        "Reference", "Regulated", "Dataset", "distanceToTSS", "distanceWang", "tssOffsetBp",
        "foldChange", "pValueEmpirical", "significanceScore", "nCells", "symbolResolved"]


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def sheet(wb, name):
    """Rows with a real `region`. openpyxl's max_row OVER-REPORTS in read-only mode when a sheet
    carries trailing formatted-but-empty rows, which is how the filter sheets first read as 411
    and 436 positives when the true counts are 147 and 181, the numbers in the paper."""
    ws = wb[name]
    rows = ws.iter_rows(values_only=True)
    hdr = [str(h) if h is not None else "" for h in next(rows)]
    i = hdr.index("region")
    for r in rows:
        if r and r[i] is not None:
            yield dict(zip(hdr, r))


def parse_region(s):
    c, se = str(s).split(":")
    a, b = se.split("-")
    return c, int(a), int(b)


def main():
    import openpyxl
    tss = {}
    for r in csv.DictReader(open(need(TSS))):
        tss.setdefault(r["symbol"], (r["chr"], int(r["tss"])))
    print(f"{len(tss):,} gene symbols in the TSS annotation")

    # Wang's symbols are an older GENCODE vintage: ADRBK1 for GRK2, ADCK3 for COQ8A, and so on.
    # A previous symbol is an authoritative rename and is trusted; an alias can be ambiguous, so
    # it is only accepted when exactly one of its current symbols is in our annotation.
    prev, alias = {}, collections.defaultdict(set)
    with gzip.open(need(ALIAS), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["kind"] == "prev":
                prev.setdefault(r["old_symbol"], r["current_symbol"])
            else:
                alias[r["old_symbol"]].add(r["current_symbol"])
    print(f"{len(prev):,} previous-symbol and {len(alias):,} alias mappings from HGNC")

    def resolve(g):
        """Wang symbol -> (chrom, tss, how). None when the gene is not in our annotation."""
        if g in tss:
            return tss[g] + ("exact",)
        c = prev.get(g)
        if c and c in tss:
            return tss[c] + ("prev",)
        cands = [c for c in alias.get(g, ()) if c in tss]
        if len(cands) == 1:
            return tss[cands[0]] + ("alias",)
        return None

    wb = openpyxl.load_workbook(need(XLSX), read_only=True)
    out, stats = [], {}
    for cell, (all_sheet, hit_sheet, subtype) in LINES.items():
        hits = {(str(r["region"]), str(r["gene_names"])) for r in sheet(wb, hit_sheet)}
        n_all = n_bad = n_nogene = n_locus = 0
        how = collections.Counter()
        off = []
        for r in sheet(wb, all_sheet):
            if r.get("gene_names") is None:
                continue
            n_all += 1
            gene = str(r["gene_names"])
            try:
                c, s_, e_ = parse_region(r["region"])
            except Exception:
                n_bad += 1
                continue
            got = resolve(gene)
            if got is None or got[0] != c:
                # Not in our annotation, or our annotation puts the symbol on another contig.
                # Either way the pair cannot be given a distance or a contact, so it is dropped
                # and counted, never coerced onto a coordinate it does not have.
                n_nogene += 1
                continue
            _, t, kind = got
            d_ours = abs(t - s_)
            dw = r.get("distance")
            # Wang's distance is |TSS - region start| and so is unsigned: their TSS is at
            # start+d OR start-d. Comparing |t-start| to d directly would score every gene on the
            # far side as a disagreement, which is how the first pass reported 10%.
            if dw is None:
                d_off = 0
            else:
                dw = int(dw)
                d_off = min(abs(t - (s_ + dw)), abs(t - (s_ - dw)))
            if d_off > LOCUS_TOL:
                # Same symbol, different locus. Scoring this would measure a gene Wang did not test.
                n_locus += 1
                continue
            how[kind] += 1
            off.append(d_off)
            reg = (str(r["region"]), gene) in hits
            fc = r.get("fc")
            out.append({
                "chrom": c, "chromStart": s_, "chromEnd": e_,
                "name": f"{c}:{s_}-{e_}|{gene}",
                "EffectSize": "" if fc is None else f"{float(fc) - 1.0:.6f}",
                "chrTSS": c, "startTSS": t, "endTSS": t,
                "measuredGeneSymbol": gene, "wangGeneSymbol": gene,
                "Significant": "TRUE" if reg else "FALSE",
                "ValidConnection": "TRUE",
                "CellType": cell, "Reference": "Wang2025",
                "Regulated": "TRUE" if reg else "FALSE",
                "Dataset": f"Wang2025_{cell}",
                "distanceToTSS": d_ours, "distanceWang": "" if dw is None else dw,
                "tssOffsetBp": d_off,
                "foldChange": "" if fc is None else f"{float(fc):.6f}",
                "pValueEmpirical": r.get("pval-empirical", ""),
                "significanceScore": r.get("Significance_score", ""),
                "nCells": r.get("num_cell", ""),
                "symbolResolved": kind,
            })
        off.sort()
        stats[cell] = dict(subtype=subtype, read=n_all, kept=n_all - n_bad - n_nogene - n_locus,
                           bad_region=n_bad, no_gene=n_nogene, locus_mismatch=n_locus,
                           hits_sheet=len(hits), how=how,
                           off_med=off[len(off)//2] if off else 0,
                           off_p99=off[int(.99*(len(off)-1))] if off else 0)
    wb.close()

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with gzip.open(OUT, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, delimiter="\t")
        w.writeheader()
        w.writerows(out)

    print("=" * 96)
    print("P41 step 1: Wang 2025 breast CRISPRi as an ENCODE-rE2G benchmark table")
    print("=" * 96)
    for cell, s in stats.items():
        kept = [r for r in out if r["CellType"] == cell]
        pos = [r for r in kept if r["Regulated"] == "TRUE"]
        print(f"\n---- {cell}  ({s['subtype']}) ----")
        print(f"  tested pairs read         {s['read']:>8,}")
        print(f"  dropped, gene not in ours {s['no_gene']:>8,}   "
              f"({100*s['no_gene']/s['read']:.1f}%, mostly clone-ID lncRNAs our annotation lacks)")
        print(f"  dropped, locus mismatch   {s['locus_mismatch']:>8,}   "
              f"(same symbol, TSS >{LOCUS_TOL//1000} kb from Wang's)")
        print(f"  kept                      {s['kept']:>8,}")
        print(f"  symbol resolved by        " + ", ".join(f"{k} {v:,}" for k, v in s['how'].most_common()))
        print(f"  TSS offset vs Wang        median {s['off_med']:,} bp, 99th {s['off_p99']:,} bp")
        print(f"  positives                 {len(pos):>8,}   "
              f"({100*len(pos)/len(kept):.3f}% of kept; the authors' own sheet has {s['hits_sheet']:,}, "
              f"and the paper reports that number)")
        dd = sorted(int(r["distanceToTSS"]) for r in kept)
        dp = sorted(int(r["distanceToTSS"]) for r in pos)
        q = lambda v, f: v[int(f * (len(v) - 1))]
        print(f"  distance, all tested      median {q(dd,.5):>9,}   90th {q(dd,.9):>10,}   max {dd[-1]:>10,}")
        print(f"  distance, positives       median {q(dp,.5):>9,}   90th {q(dp,.9):>10,}   max {dp[-1]:>10,}")
        for lo, hi, lab in ((0, 10_000, "<10 kb"), (10_000, 100_000, "10-100 kb"),
                            (100_000, 10**12, ">100 kb")):
            nt = sum(1 for v in dd if lo <= v < hi)
            np_ = sum(1 for v in dp if lo <= v < hi)
            print(f"    {lab:>10s}  tested {nt:>7,}  positive {np_:>5,}  "
                  f"rate {100*np_/nt if nt else 0:.3f}%")

    tot = len(out)
    totpos = sum(1 for r in out if r["Regulated"] == "TRUE")
    print("\n" + "=" * 96)
    print(f"  {tot:,} tested pairs, {totpos:,} positives, two subtypes, all breast.")
    print(f"  For scale, the ENCODE held-out split is 4,378 pairs and 731 positives, and contains")
    print(f"  no breast cell type at all.")
    print("=" * 96)
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
