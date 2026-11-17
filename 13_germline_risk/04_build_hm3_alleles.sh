#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -J hm3_alleles
#SBATCH -o /path/to/project/sldsc/logs/hm3_alleles_%j.out
exec 2>&1
set -euo pipefail
#
# P105 fix: build the three-column `--merge-alleles` file LDSC actually wants.
#
# WHAT WENT WRONG. The Zenodo reference set ships `hm3_no_MHC.list.txt`, which is a ONE-COLUMN
# List of rsIDs. `munge_sumstats.py --merge-alleles` requires **SNP A1 A2** and fails immediately
# with "must have columns SNP, A1, A2". The historical three-column file is `w_hm3.snplist`, which
# lived at the Broad URLs that now 404.
#
# THE FIX, AND IT IS BETTER THAN THE FILE IT REPLACES. Take the alleles from the 1000G plink
# `.bim` files of the reference panel itself, restricted to the HapMap3 rsIDs. The merge-alleles
# alleles then come from **the same panel the LD scores are computed on**, so allele alignment and
# LD estimation cannot disagree. The historical w_hm3.snplist took its alleles from HapMap3, a
# different panel.
#
# GRCh38 is used because that is the reference arm the annotations will be built on. LDSC matches
# on rsID, not coordinate, so the GRCh37 BCAC sumstats align against this file perfectly well.
module --force purge; module load env/release/2025.1
B=/path/to/project/sldsc
BIM="$B/ref/GRCh38/GRCh38/plink_files/plink_files"
HM3="$B/ref/hm3_no_MHC.list.txt"
OUT="$B/ref/w_hm3_grch38.snplist"

[ -s "$HM3" ] || { echo "missing $HM3" >&2; exit 1; }
n=$(ls "$BIM"/*.bim 2>/dev/null | wc -l)
[ "$n" -ge 22 ] || { echo "expected 22 .bim files, found $n" >&2; exit 1; }
echo "  hm3 rsIDs      : $(wc -l < "$HM3")"
echo "  plink bim files: $n"

awk 'NR==FNR{keep[$1]=1; next} ($2 in keep){print $2"\t"$5"\t"$6}' "$HM3" "$BIM"/*.bim \
  | sort -u -k1,1 > "$OUT.body"
{ printf "SNP\tA1\tA2\n"; cat "$OUT.body"; } > "$OUT"
rm -f "$OUT.body"

echo "  wrote $OUT"
echo "  SNPs: $(( $(wc -l < "$OUT") - 1 ))"
echo "  header: $(head -1 "$OUT")"
echo "  sample: $(sed -n 2p "$OUT")"
echo
echo "  A SNP in hm3 but absent from the panel is dropped, which is correct: LDSC cannot use a"
echo "  variant it has no LD score for. Expect somewhat fewer than the 1,217,311 hm3 rsIDs."
