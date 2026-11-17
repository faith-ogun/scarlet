#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=120G
#SBATCH -t 12:00:00
#SBATCH -J ldsc_munge
#SBATCH -o /path/to/project/sldsc/logs/munge_%j.out
exec 2>&1
set -euo pipefail
#
# P105 stage 2, corrected. Job 5285512 died in 71 s on
#   ValueError: --merge-alleles must have columns SNP, A1, A2.
# The Zenodo reference set ships `hm3_no_MHC.list.txt`, a ONE-COLUMN rsID list. LDSC needs the
# Three-column `w_hm3.snplist`, which only ever lived at the Broad URLs that now 404.
# `04_build_hm3_alleles.sh` rebuilt it from the 1000G plink .bim files of the reference panel
# itself: 1,189,841 SNPs with SNP/A1/A2, and the alleles now come from the same panel the LD
# scores are computed on, which the historical file could not claim.
module --force purge
module load env/release/2025.1
module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
# THE IMAGE MATTERS. ldsc:1.0.1--py_0 (2024) and --pyhdfd78af_1 both ship pandas 0.24.2 and fail
# every trait with "KeyError: None of [Int64Index([-2, -2, ...])] are in the [index]", because
# LDSC calls .loc[] with -1/-2 sentinels that pandas 0.20 tolerated and 0.21+ rejects. LDSC's own
# environment.yml pins pandas==0.20. Only **1.0.1--pyhdfd78af_2** ships pandas 0.20.3.
# Verified by 05_fix_pandas_container.sh, job 5285638. Do not "upgrade" this image.
TAG=$(cat "$B/WORKING_LDSC_TAG" 2>/dev/null || echo "1.0.1--pyhdfd78af_2")
IMG="$B/img/ldsc_${TAG//[:\/]/_}.sif"
HM3="$B/ref/w_hm3_grch38.snplist"
IN="$B/munge_ready"; OUT="$B/munged"
mkdir -p "$OUT"
echo "  image: $TAG"
for f in "$IMG" "$HM3" "$IN/sample_sizes.tsv"; do [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }; done
head -1 "$HM3" | grep -q "^SNP" || { echo "merge-alleles file has no SNP header" >&2; exit 1; }
echo "  merge-alleles: $(( $(wc -l < "$HM3") - 1 )) SNPs, header $(head -1 "$HM3" | tr '\t' ' ')"
for f in "$IN"/*.tsv.gz; do gzip -t "$f" || { echo "TRUNCATED INPUT: $f" >&2; exit 1; }; done
echo "  all $(ls "$IN"/*.tsv.gz | wc -l) inputs pass gzip -t"; echo

tail -n +2 "$IN/sample_sizes.tsv" | while IFS=$'\t' read -r trait ncas ncon ntot; do
  [ -n "${trait:-}" ] || continue
  src="$IN/${trait}.tsv.gz"
  [ -s "$src" ] || { echo "  SKIP $trait"; continue; }
  [ -s "$OUT/${trait}.sumstats.gz" ] && { echo "  have  $trait"; continue; }
  echo "==== $trait"
  if [ "$ncas" = "NA" ]; then NARGS=(--N "$ntot"); else NARGS=(--N-cas "$ncas" --N-con "$ncon"); fi
  apptainer exec -B "$B":"$B" "$IMG" munge_sumstats.py \
      --sumstats "$src" --merge-alleles "$HM3" --out "$OUT/${trait}" \
      --chunksize 500000 "${NARGS[@]}" 2>&1 | tail -14 || true
  echo
done

echo "==== RESULT ===="
printf "%-46s %12s\n" "trait" "SNPs kept"
ok=0
for f in "$OUT"/*.sumstats.gz; do
  [ -e "$f" ] || continue
  b=$(basename "$f" .sumstats.gz)
  # --merge-alleles pads the output to the full merge list with NA, so a row count is NOT the QC.
  # The meaningful number is how many rows carry a real Z.
  read -r n z <<<"$(gzip -dc "$f" | awk -F"\t" 'NR==1{for(i=1;i<=NF;i++) if($i=="Z") c=i; next}
                     {n++; if(c && $c!="" && $c!="NA") z++} END{print n, z+0}')"
  printf "%-46s %12s rows %12s with a real Z\n" "$b" "$n" "$z"; ok=$((ok+1))
done
echo
echo "  $ok of 12 traits munged against a 1,189,841-SNP merge list."
echo "  The row count is always the merge-list size; the Z count is the real overlap."
echo "  Expect roughly 0.9 to 1.2 M with a real Z. Far below that means the trait did not overlap."
