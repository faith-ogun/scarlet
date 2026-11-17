#!/usr/bin/env python3
"""Stage 1: normalise every trait to one LDSC-ready table before munging. Part of the SCARLET analysis code (13_germline_risk). Paths are placeholders; see the repository README."""
import csv
import glob
import gzip
import os
import sys

ROOT = "/path/to/scarlet/analysis/layer5_gwas/sldsc"
SRC, VCF = f"{ROOT}/sumstats", f"{ROOT}/sumstats_opengwas"
DST = f"{ROOT}/munge_ready"

# trait -> (n_cases, n_controls) for binary, or (None, total) for quantitative.
# All from the GWAS Catalog bulk metadata or, for the BCAC arms, from OpenGWAS `gwasinfo`.
N = {
    "A_breast_overall_BCAC_combined_ieu-a-1126": (122977, 105974),
    "A_breast_ERpos_BCAC_combined_ieu-a-1127":   (69501, 105974),
    "A_breast_ERneg_BCAC_combined_ieu-a-1128":   (21468, 105974),
    "A_breast_overall_GCST004988":               (76192, 63082),
    "B_rheumatoid_arthritis_GCST90132223":       (22350, 74823),
    "B_inflammatory_bowel_disease_GCST004131":   (25042, 34915),
    "C_prostate_cancer_GCST90274714":            (122188, 604640),
    "C_ovarian_cancer_GCST90016665":             (23564, 40138),
    "C_endometrial_cancer_GCST90269970":         (21779, 449087),
    "D_alzheimers_GCST90027158":                 (85934, 401577),   # 39,106 clinical + 46,828 proxy
    "E_bmi_GCST002783":                          (None, 238944),
    "E_height_GCST90029008":                     (None, 673878),
}
ALIASES = {
    "SNP": ["hm_rsid", "rsid", "variant_id"],
    "A1":  ["hm_effect_allele", "effect_allele"],
    "A2":  ["hm_other_allele", "other_allele"],
    "BETA": ["hm_beta", "beta"],
    "SE":  ["standard_error", "se"],
    "P":   ["p_value", "pval", "p"],
    "N":   ["n", "sample_size"],
}


def _gzip_ok(path):
    """A truncated gzip raises on the last read. Cheaper than decompressing the whole file:
    seek near the end and try to finish the stream."""
    try:
        with gzip.open(path, "rb") as f:
            f.seek(0, 2)
        return True
    except Exception:
        return False


def pick(header, key):
    hs = {h.lower(): h for h in header}
    for a in ALIASES[key]:
        if a in hs:
            return hs[a]
    return None


def do_tsv(path, out):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        rd = csv.reader(fh, delimiter="\t")
        hdr = next(rd)
        cols = {k: pick(hdr, k) for k in ALIASES}
        for k in ("SNP", "A1", "A2", "BETA", "SE", "P"):
            if not cols[k]:
                return None, f"missing {k}; header starts {hdr[:6]}"
        idx = {k: hdr.index(v) for k, v in cols.items() if v}
        kept = 0
        with gzip.open(out, "wt") as o:
            has_n = "N" in idx
            o.write("SNP\tA1\tA2\tBETA\tSE\tP" + ("\tN\n" if has_n else "\n"))
            for row in rd:
                try:
                    s = row[idx["SNP"]]
                    if not s.startswith("rs"):
                        continue
                    b, se, p = row[idx["BETA"]], row[idx["SE"]], row[idx["P"]]
                    if "" in (b, se, p) or "NA" in (b, se, p) or "nan" in (b, se, p):
                        continue
                    line = f"{s}\t{row[idx['A1']].upper()}\t{row[idx['A2']].upper()}\t{b}\t{se}\t{p}"
                    if has_n:
                        line += f"\t{row[idx['N']]}"
                    o.write(line + "\n")
                    kept += 1
                except (IndexError, KeyError):
                    continue
    return kept, None


def do_vcf(path, out):
    """GWAS-VCF: one sample column, FORMAT ES:SE:LP:AF:SS:ID. LP is -log10(p)."""
    kept = 0
    with gzip.open(path, "rt") as fh, gzip.open(out, "wt") as o:
        o.write("SNP\tA1\tA2\tBETA\tSE\tP\tN\n")
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            rsid, ref, alt = f[2], f[3], f[4]
            if not rsid.startswith("rs") or len(ref) != 1 or len(alt) != 1:
                continue
            keys, vals = f[8].split(":"), f[9].split(":")
            d = dict(zip(keys, vals))
            es, se, lp, ss = d.get("ES"), d.get("SE"), d.get("LP"), d.get("SS")
            if not all((es, se, lp, ss)) or "NA" in (es, se, lp, ss):
                continue
            try:
                p = 10 ** (-float(lp))
            except ValueError:
                continue
            # ALT is the effect allele in GWAS-VCF
            o.write(f"{rsid}\t{alt}\t{ref}\t{es}\t{se}\t{p:.6g}\t{ss}\n")
            kept += 1
    return kept, None


def main():
    os.makedirs(DST, exist_ok=True)
    jobs = ([(f, do_tsv) for f in sorted(glob.glob(f"{SRC}/*.h.tsv.gz"))]
            + [(f, do_vcf) for f in sorted(glob.glob(f"{VCF}/*.vcf.gz"))])
    print(f"{len(jobs)} traits to normalise -> {DST}\n")
    rows, bad = [], []
    for path, fn in jobs:
        lab = os.path.basename(path).replace(".h.tsv.gz", "").replace(".vcf.gz", "")
        out = f"{DST}/{lab}.tsv.gz"
        # A size check is NOT enough to call a file done: a half-written gzip is large and looks
        # fine. On 3 October two files were left truncated because a second copy of this script
        # was started while the first was still writing, and the size guard skipped them. Write
        # to .part and rename on success, so a partial file can never be mistaken for a finished
        # one, and verify the gzip trailer before trusting an existing output.
        if os.path.exists(out) and os.path.getsize(out) > 1000 and _gzip_ok(out):
            print(f"  have   {lab}")
            rows.append((lab, None))
            continue
        kept, err = fn(path, out + ".part")
        if not err:
            os.replace(out + ".part", out)
        if err:
            print(f"  FAIL   {lab}: {err}")
            bad.append(lab)
            continue
        print(f"  ok     {lab:<48} {kept:>10,} variants")
        rows.append((lab, kept))

    missing = [lab for lab, _ in rows if lab not in N]
    print(f"\n  traits with no sample size in the N table: {missing if missing else 'none'}")
    if bad or missing:
        sys.exit(f"{len(bad)} failed to parse, {len(missing)} lack an N entry")
    with open(f"{DST}/sample_sizes.tsv", "w") as f:
        f.write("trait\tn_cases\tn_controls\tn_total\n")
        for lab, _ in rows:
            ca, co = N[lab]
            f.write(f"{lab}\t{ca if ca else 'NA'}\t{co if ca else 'NA'}\t{(ca or 0)+co}\n")
    print(f"  wrote {DST}/sample_sizes.tsv")


if __name__ == "__main__":
    sys.exit(main())
