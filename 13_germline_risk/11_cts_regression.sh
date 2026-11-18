#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=60G
#SBATCH -t 06:00:00
#SBATCH -J cts_h2
#SBATCH -o /path/to/project/sldsc/logs/cts_h2_%j.out
exec 2>&1
# S-LDSC step 11: cell-type-specific heritability (--h2-cts), each cell type against baselineLD v2.2 with the union of all peaks as the control.
set -euo pipefail
module --force purge; module load env/release/2025.1; module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
G=$B/ref/GRCh38/GRCh38
TAG=$(cat "$B/WORKING_LDSC_TAG" 2>/dev/null || echo "1.0.1--pyhdfd78af_2")
IMG="$B/img/ldsc_${TAG//[:\/]/_}.sif"
A=$B/annot_cts
RES=$B/results_cts; mkdir -p "$RES"
FAILED=0

LDCTS=$B/scarlet.ldcts; : > "$LDCTS"
while read -r N; do
  [ "$N" = "UNION_all_peaks" ] && continue
  n=$(ls "$A/$N"/*.l2.ldscore.gz 2>/dev/null | wc -l)
  [ "$n" -eq 22 ] || { echo "incomplete LD scores for $N ($n of 22)" >&2; exit 1; }
  printf '%s\t%s,%s\n' "$N" "$A/$N/$N." "$A/UNION_all_peaks/UNION_all_peaks." >> "$LDCTS"
done < "$A/names.txt"
echo "  .ldcts built: $(wc -l < "$LDCTS") cell types, control = UNION_all_peaks"

for f in "$B"/munged/*.sumstats.gz; do
  t=$(basename "$f" .sumstats.gz)
  echo; echo "=== $t ==="
  apptainer exec -B /project:/project "$IMG" ldsc.py \
    --h2-cts "$f" \
    --ref-ld-chr "$G/baselineLD_v2.2/baselineLD_v2.2/baselineLD." \
    --ref-ld-chr-cts "$LDCTS" \
    --w-ld-chr "$G/weights/weights/weights.hm3_noMHC." \
    --out "$RES/$t" || { echo "  FAILED: $t"; FAILED=$((FAILED+1)); continue; }
  head -4 "$RES/$t.cell_type_results.txt" | sed 's/^/    /'
done

[ "$FAILED" -eq 0 ] || { echo; echo "$FAILED traits FAILED" >&2; exit 1; }
n=$(ls "$RES"/*.cell_type_results.txt 2>/dev/null | wc -l)
[ "$n" -eq 12 ] || { echo "expected 12 result files, found $n" >&2; exit 1; }
echo; echo "  12 of 12 traits produced cell-type results"
