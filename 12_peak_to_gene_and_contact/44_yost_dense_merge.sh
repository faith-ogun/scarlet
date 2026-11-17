#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 04:00:00
#SBATCH -J yost_merge
#SBATCH -o /path/to/project/FERR/logs/44_yost_merge_%j.out
#SBATCH -e /path/to/project/FERR/logs/44_yost_merge_%j.err
exec 2>&1
set -euo pipefail

# P24: average the 13 per-tumour dense matrices into luminal, basal and HER2 means.
#
# Submit with a dependency so it cannot run on a partial set:
#   sbatch --dependency=afterok:<extract array jobid> 44_yost_dense_merge.sh
#
# The merge refuses to start if any tumour in the column map has no npz, so a partial set fails
# Loudly rather than producing a mean over whichever tumours happened to finish.

module --force purge
module load env/release/2025.1
module load micromamba/1.5.7
export MAMBA_ROOT_PREFIX=/path/to/project/FERR/envs/mamba_root
eval "$(micromamba shell hook --shell bash)"
micromamba activate /path/to/project/FERR/envs/neoloop

F=/path/to/project/FERR
IN=$F/work/yost_dense
OUT=$F/work/yost_dense/merged; mkdir -p $OUT
COLMAP=$F/config/yost_column_map.csv

date; echo "node=$(hostname)"
echo "per-tumour npz present: $(ls $IN/*.npz 2>/dev/null | wc -l)"
echo

python3 $F/scripts/yost_dense_merge.py "$IN" "$COLMAP" "$OUT/yost_contact_10kb_bylineage.npz"

echo
ls -la $OUT/
date
echo "DONE_YOST_MERGE"
