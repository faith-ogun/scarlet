#!/bin/bash
# Harvest every bias model's counts-pearsonr-in-peaks into one small CSV. Part of the SCARLET analysis code (10_sequence_models).
# Paths and the Slurm account are placeholders; see the repository README.
set -euo pipefail
OUT="outputs/bias_metrics_harvest.csv"
mkdir -p outputs
echo "cell_type,threshold,counts_pearsonr_peaks,has_model" > "$OUT"
n=0
for m in work/*/bias_own*/evaluation/bias_metrics.json; do
  [ -e "$m" ] || continue
  d=$(dirname "$(dirname "$m")")            # .../work/<CellType>/bias_own<thr>
  ct=$(basename "$(dirname "$d")")
  thr=$(basename "$d" | sed 's/^bias_own//')
  h5="$d/models/bias.h5"
  r=$(python3 -c "import json,sys;print('%.6f'%json.load(open('$m'))['counts_metrics']['peaks']['pearsonr'])" 2>/dev/null || echo "")
  [ -n "$r" ] || continue
  echo "$ct,${thr:-default},$r,$([ -f "$h5" ] && echo yes || echo no)" >> "$OUT"
  n=$((n+1))
done
echo "wrote $OUT  ($n rows)"
echo
echo "Cell types represented:"
tail -n +2 "$OUT" | cut -d, -f1 | sort -u | sed 's/^/  /'
