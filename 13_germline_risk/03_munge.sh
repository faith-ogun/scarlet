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
#
# P105 stage 2: munge all twelve traits to LDSC format against HapMap3.
#
# WHAT MUNGE DOES AND WHY IT IS NOT OPTIONAL. `munge_sumstats.py` restricts to the HapMap3 SNP
# List, aligns alleles, drops strand-ambiguous and duplicated variants, converts effect and
# standard error to a signed Z, and refuses variants whose sample size is far below the study
# median. S-LDSC regresses chi-square on LD score over those SNPs, so everything has to be on one
# SNP set with one allele convention before any annotation is built.
#
# N IS PASSED EXPLICITLY AND PER TRAIT. For a binary trait `--N-cas` and `--N-con` are the correct
# inputs and are NOT the same as passing the total: LDSC uses the case fraction when converting to
# the liability scale. Counts come from `munge_ready/sample_sizes.tsv`, which was built from the
# GWAS Catalog BULK study metadata (`studies_alternative`) and from OpenGWAS `gwasinfo`, not from
# the per-study API, which rate-limits to 429 after one call.
#
# NO `--merge-alleles` STRAND FILE IS USED beyond hm3. The HapMap3 list shipped with the Zenodo
# reference set (`hm3_no_MHC.list.txt`, 1,217,311 SNPs) already excludes the MHC, which S-LDSC
# excludes by convention because its LD structure breaks the regression.
#
# `| head` IS GUARDED EVERYWHERE. Under `set -euo pipefail` a closed pipe gives SIGPIPE and
# exit 141, which killed job 5285314 earlier today after an expensive step had already succeeded.
set -euo pipefail
module --force purge
module load env/release/2025.1
module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
IMG="$B/img/ldsc_1.0.1.sif"
HM3="$B/ref/hm3_no_MHC.list.txt"
IN="$B/munge_ready"
OUT="$B/munged"
mkdir -p "$OUT"
for f in "$IMG" "$HM3" "$IN/sample_sizes.tsv"; do
  [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }
done

echo "==== inputs ===="
echo "  HapMap3 SNPs: $(wc -l < "$HM3")"
n=$(ls "$IN"/*.tsv.gz 2>/dev/null | wc -l)
echo "  traits: $n"
# a truncated gzip looks fine by size; verify every input before spending 12 hours on it
for f in "$IN"/*.tsv.gz; do
  gzip -t "$f" || { echo "TRUNCATED INPUT: $f" >&2; exit 1; }
done
echo "  all $n inputs pass gzip -t"
echo

tail -n +2 "$IN/sample_sizes.tsv" | while IFS=$'\t' read -r trait ncas ncon ntot; do
  [ -n "${trait:-}" ] || continue
  src="$IN/${trait}.tsv.gz"
  [ -s "$src" ] || { echo "  SKIP $trait: no normalised file"; continue; }
  if [ -s "$OUT/${trait}.sumstats.gz" ]; then echo "  have  $trait"; continue; fi
  echo "==== $trait"
  if [ "$ncas" = "NA" ]; then
    NARGS=(--N "$ntot")
  else
    NARGS=(--N-cas "$ncas" --N-con "$ncon")
  fi
  apptainer exec -B "$B":"$B" "$IMG" munge_sumstats.py \
      --sumstats "$src" \
      --merge-alleles "$HM3" \
      --out "$OUT/${trait}" \
      --chunksize 500000 \
      "${NARGS[@]}" 2>&1 | tail -18 || true
  echo
done

echo "==== RESULT ===="
printf "%-46s %12s\n" "trait" "SNPs kept"
for f in "$OUT"/*.sumstats.gz; do
  [ -e "$f" ] || continue
  b=$(basename "$f" .sumstats.gz)
  printf "%-46s %12s\n" "$b" "$(( $(gzip -dc "$f" | wc -l) - 1 ))"
done
echo
echo "  Expect roughly 1.0 to 1.2 M SNPs per trait against the 1,217,311-SNP HapMap3 list."
echo "  A trait far below that did not overlap HapMap3 properly and must not be carried forward."
