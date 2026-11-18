#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=60G
#SBATCH -t 12:00:00
#SBATCH -J cts_l2
#SBATCH -a 1-24
#SBATCH -o /path/to/project/sldsc/logs/cts_l2_%A_%a.out
exec 2>&1
# S-LDSC step 10: LD scores per annotation for the cell-type-specific test.
set -euo pipefail
module --force purge; module load env/release/2025.1; module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
G=$B/ref/GRCh38/GRCh38
TAG=$(cat "$B/WORKING_LDSC_TAG" 2>/dev/null || echo "1.0.1--pyhdfd78af_2")
IMG="$B/img/ldsc_${TAG//[:\/]/_}.sif"
N=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$B/annot_cts/names.txt")
[ -n "$N" ] || { echo "no annotation at index ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }
D="$B/annot_cts/$N"
echo "  annotation: $N"

for CHR in $(seq 1 22); do
  [ -s "$D/${N}.${CHR}.l2.ldscore.gz" ] && { echo "    chr${CHR} already done"; continue; }
  apptainer exec -B /project:/project "$IMG" ldsc.py \
    --l2 \
    --bfile "$G/plink_files/plink_files/1000G.EUR.hg38.${CHR}" \
    --ld-wind-cm 1 \
    --annot "$D/${N}.${CHR}.annot.gz" \
    --thin-annot \
    --print-snps "$B/ref/hm3_no_MHC.list.txt" \
    --out "$D/${N}.${CHR}" >/dev/null
  echo "    chr${CHR} done"
done
n=$(ls "$D"/*.l2.ldscore.gz 2>/dev/null | wc -l)
[ "$n" -eq 22 ] || { echo "  $N: only $n of 22 chromosomes" >&2; exit 1; }
echo "  $N complete, 22 chromosomes"
