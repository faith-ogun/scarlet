#!/usr/bin/env python3
"""The confidence-tiered enhancer-gene table. 22 September 2026. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import csv, gzip, os, sys
from collections import defaultdict

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BM = f"{B}/benchmark"
OUT = f"{B}/outputs/TableA7_enhancer_gene_confidence_tiers.csv"


def norm(g):
    return (g or "").strip().upper()


def main():
    links = list(csv.DictReader(open(f"{B}/outputs/Layer3_link_vs_nearest.csv")))
    print(f"  {len(links):,} links")

    # ---- axis 1: GTEx breast eQTL. Gene-level eGene support for the linked gene -------------
    # signif_variant_gene_pairs is 32 MB gzipped and keyed on versioned ENSG; egenes carries the
    # symbol. Use egenes, which is the gene-level call, and say so: this is "the linked gene is an
    # eGene in breast", NOT "this peak's variant is the eQTL for it". The stronger per-variant test
    # is what Layer3_eqtl_concordance.txt already reports and it is not per-link.
    egenes = set()
    with gzip.open(f"{BM}/Breast_Mammary_Tissue.v8.egenes.txt.gz", "rt") as f:
        r = csv.DictReader(f, delimiter="\t")
        for x in r:
            if x.get("qval") and float(x["qval"]) <= 0.05:
                egenes.add(norm(x.get("gene_name")))
    print(f"  GTEx breast eGenes at q<=0.05: {len(egenes):,}")

    # ---- axis 2: CRISPRi. Any validated regulatory element-gene pair, breast and non-breast ---
    crispr = set()
    crispr_breast = set()
    files = [("EPCrisprBenchmark_combined_data.heldout_5_cell_types.GRCh38.tsv.gz", False),
             ("EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz", False),
             ("Wang2025_breast_CRISPRi.GRCh38.tsv.gz", True)]
    for fn, is_breast in files:
        p = f"{BM}/{fn}"
        if not os.path.exists(p):
            print(f"  MISSING {fn}, skipped"); continue
        with gzip.open(p, "rt") as f:
            r = csv.DictReader(f, delimiter="\t")
            n = 0
            for x in r:
                reg = str(x.get("Regulated", x.get("regulated", ""))).strip().lower()
                if reg not in ("true", "1", "yes"):
                    continue
                g = norm(x.get("measuredGeneSymbol") or x.get("gene") or x.get("Gene"))
                c, s, e = x.get("chrom"), x.get("chromStart"), x.get("chromEnd")
                if not (g and c and s):
                    continue
                # bin the element to 1 kb so a peak overlapping it matches without an interval join
                for b in range(int(s) // 1000, int(e) // 1000 + 1):
                    crispr.add((c, b, g))
                    if is_breast:
                        crispr_breast.add((c, b, g))
                n += 1
        print(f"  {fn}: {n:,} positive pairs")

    def crispr_hit(peak, gene, which):
        c, rest = peak.split(":"); s, e = rest.split("-")
        g = norm(gene)
        for b in range(int(s) // 1000, int(e) // 1000 + 1):
            if (c, b, g) in which:
                return True
        return False

    # ---- assemble -----------------------------------------------------------------------------
    rows = []
    tally = defaultdict(int)
    for x in links:
        gene = x["linkedGene"]
        e_sup = norm(gene) in egenes
        c_sup = crispr_hit(x["peak"], gene, crispr)
        cb_sup = crispr_hit(x["peak"], gene, crispr_breast) if c_sup else False
        concord = (x["reassigned"].strip().upper() == "FALSE")
        n_sup = int(e_sup) + int(c_sup) + int(concord)

        # Tier is the count, with CRISPRi promoted: a perturbation result is the only axis that
        # establishes causation rather than association, so a link carrying one is never below T2.
        if c_sup and n_sup >= 2:
            tier = "T1"
        elif c_sup or n_sup >= 2:
            tier = "T2"
        elif n_sup == 1:
            tier = "T3"
        else:
            tier = "T4"
        tally[tier] += 1
        rows.append({
            "peak": x["peak"], "linked_gene": gene, "nearest_gene": x["nearestGene"],
            "correlation": x["Correlation"], "FDR": x["FDR"],
            # NAMED FOR WHAT THEY ARE. Both describe the peak's relation to its NEAREST gene,
            # which is NOT the linked gene in 65% of rows. Calling them dist_to_TSS and distal
            # invites the reading that they describe the LINK, and they do not: the median here is
            # 3.3 kb while the Methods report a median LINK SPAN of 68.7 kb with 81.6% above 10 kb.
            # The link span is not carried in this table because it needs a TSS join this script
            # does not do; take it from the Methods or from the peak-to-gene object.
            "dist_to_nearest_TSS_bp": x["distToTSS"], "peak_type": x["peakType"],
            "peak_distal_from_nearest_gene": x["distal"],
            "reassigned_from_nearest": x["reassigned"],
            "support_nearest_concordant": concord,
            "support_gtex_breast_egene": e_sup,
            "support_crispri_any": c_sup,
            "support_crispri_breast": cb_sup,
            "n_independent_supports": n_sup,
            "confidence_tier": tier,
        })

    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    print(f"\n  wrote {OUT}: {len(rows):,} rows x {len(rows[0])} columns\n")

    n = len(rows)
    for t in ("T1", "T2", "T3", "T4"):
        print(f"    {t}  {tally[t]:>7,}  ({100*tally[t]/n:5.2f}%)")
    for k in ("support_nearest_concordant", "support_gtex_breast_egene",
              "support_crispri_any", "support_crispri_breast"):
        c = sum(1 for r in rows if r[k])
        print(f"    {k:32} {c:>7,} ({100*c/n:5.2f}%)")


if __name__ == "__main__":
    main()
