#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=60G
#SBATCH -t 08:00:00
#SBATCH -J ldsc_l2
#SBATCH -a 1-22
#SBATCH -o /path/to/project/sldsc/logs/l2_%A_%a.out
exec 2>&1
# S-LDSC step 7: LD scores for the 24 annotations, one array task per chromosome.
set -euo pipefail
module --force purge
module load env/release/2025.1
module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
G=$B/ref/GRCh38/GRCh38
TAG=$(cat "$B/WORKING_LDSC_TAG" 2>/dev/null || echo "1.0.1--pyhdfd78af_2")
IMG="$B/img/ldsc_${TAG//[:\/]/_}.sif"
CHR=${SLURM_ARRAY_TASK_ID}
OUT=$B/ldscores; mkdir -p "$OUT"

for f in "$IMG" "$B/annot/scarlet.${CHR}.annot.gz" "$G/plink_files/plink_files/1000G.EUR.hg38.${CHR}.bim"; do
  [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }
done
echo "  chr${CHR}, $(zcat "$B/annot/scarlet.${CHR}.annot.gz" | head -1 | awk '{print NF}') annotations"

# the HapMap3 SNP list keeps the printed scores to the SNPs the regression will actually use
SNPS=$B/ref/hm3_no_MHC.list.txt

apptainer exec -B /project:/project "$IMG" ldsc.py \
  --l2 \
  --bfile "$G/plink_files/plink_files/1000G.EUR.hg38.${CHR}" \
  --ld-wind-cm 1 \
  --annot "$B/annot/scarlet.${CHR}.annot.gz" \
  --thin-annot \
  --print-snps "$SNPS" \
  --out "$OUT/scarlet.${CHR}"

echo "  wrote:"; ls -lh "$OUT/scarlet.${CHR}".* | sed 's/^/    /'
