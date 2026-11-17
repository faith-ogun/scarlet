#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 08:00:00
#SBATCH -J yost_ext
#SBATCH -a 0-12
#SBATCH -o /path/to/project/FERR/logs/43_yost_extract_%A_%a.out
#SBATCH -e /path/to/project/FERR/logs/43_yost_extract_%A_%a.err
exec 2>&1
set -euo pipefail

# P24: extract the dense cis contact matrix from each of the 13 Yost BRCA tumours.
#
# ONE TASK PER TUMOUR, ON `default` QOS DELIBERATELY. `long` has MaxJobsPU = 1, which is why the
# EagleC array runs strictly one task at a time and task 2 sat in QOSMaxJobsPerUserLimit for a day.
# `default` has no per-user job limit and a 2-day wall, so all thirteen run at once and none of
# Them queues behind BREST-MAP.
#
# ARRAY_TASKS IS NOT OPTIONAL ON THE MAIL LINE. Without it SLURM mails only for the array as a
# whole, so a single task failing is invisible. That is exactly how EagleC task 0 failed silently
# after 16 h 49 m on 17 September.
#
# The pooled BRCA_H3K27ac map is NOT one of the thirteen and is excluded here on purpose: it mixes
# lineages, which is the one thing the per-lineage means exist to separate.

module --force purge
module load env/release/2025.1
module load Apptainer/1.4.2-GCCcore-14.2.0
module load micromamba/1.5.7
export MAMBA_ROOT_PREFIX=/path/to/project/FERR/envs/mamba_root
eval "$(micromamba shell hook --shell bash)"
micromamba activate /path/to/project/FERR/envs/neoloop

F=/path/to/project/FERR
HICDIR=$F/data/yost/hic_brca/TCGA_HiChIP_hic
OUT=$F/work/yost_dense; mkdir -p $OUT

python3 -c "import numpy" || { echo "numpy is not importable under the loaded modules"; exit 1; }

# Sorted, and the pooled map filtered out, so the array index maps to the same tumour on any rerun.
mapfile -t FILES < <(ls $HICDIR/BRCA-*.allValidPairs.hic | sort)
n=${#FILES[@]}
echo "$n per-tumour .hic files (the pooled BRCA_H3K27ac map is excluded on purpose)"
if [ "$n" -ne 13 ]; then echo "expected 13, refusing to run on $n"; exit 1; fi

HIC=${FILES[$SLURM_ARRAY_TASK_ID]}
STEM=$(basename "$HIC" .allValidPairs.hic)

echo "################ Yost dense extract: task $SLURM_ARRAY_TASK_ID  $STEM ################"
date; echo "node=$(hostname)"
echo

echo "==== guard: md5 of the source .hic BEFORE ===="
before=$(md5sum "$HIC" | cut -d' ' -f1); echo "$before  $HIC"
echo

python3 $F/scripts/yost_dense_extract.py "$HIC" "$OUT/${STEM}.npz" --resolution 10000 --window 500000
echo

echo "==== guard: md5 AFTER (must be identical) ===="
after=$(md5sum "$HIC" | cut -d' ' -f1); echo "$after  $HIC"
[ "$before" = "$after" ] && echo "SOURCE UNTOUCHED" || { echo "SOURCE CHANGED"; exit 1; }

date
echo "DONE_YOST_EXTRACT_$STEM"
