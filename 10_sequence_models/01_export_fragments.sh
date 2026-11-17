#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=240G
#SBATCH -t 12:00:00
#SBATCH -J l2b_frag
#SBATCH -o /path/to/project/layer2b/logs/01_export_%j.out
#SBATCH -e /path/to/project/layer2b/logs/01_export_%j.err
exec 2>&1
set -euo pipefail

# Layer 2b step 1: export one cell type's fragments, plus the small Zenodo assets step 0
# Deliberately declined to guess at.
#
#   CELLTYPE=Luminal sbatch 01_export_fragments.sh
#
# GSL IS LOADED BECAUSE EVERY ArchR WRAPPER NEEDS IT. Without it TFBSTools fails to load through
# S4 dispatch and the failure lands AFTER the expensive call. That has cost 180 minutes and 45
# minutes on separate jobs in this project.

module --force purge
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs

F=/path/to/project
L2B=$F/layer2b
CT=${CELLTYPE:-Luminal}

echo "################ Layer 2b step 1 ################"
date; echo "node=$(hostname)  celltype=$CT"
echo "disk before:"; df -h /path/to/project_root | tail -1
echo

########################################################################
echo "==== 0b. the Zenodo assets worth having ===="
########################################################################
# Named explicitly rather than pattern-matched. hg38.genome.fa is in that record too and is NOT
# fetched: step 0 already put a UCSC hg38 in ref/ and two copies of a 3 GB genome is how a disk
# at 96% becomes a disk at 100%.
cd $L2B/ref
for f in bias_models.zip folds.zip motifs.meme.txt motif_to_pwm.ATAC.tsv; do
  if [ -s "$f" ] || [ -d "${f%.zip}" ]; then
    echo "  $f already here"
  else
    url=$(awk -F'\t' -v k="$f" '$1==k{print $2}' bias/filelist.txt 2>/dev/null | head -1)
    if [ -z "$url" ]; then echo "  $f NOT IN THE RECORD LISTING"; continue; fi
    echo "  fetching $f"
    curl -sL "$url" -o "$f" && echo "    $(du -h $f | cut -f1)"
  fi
done
for z in bias_models folds; do
  [ -s "$z.zip" ] && [ ! -d "$z" ] && { mkdir -p $z && unzip -q -o "$z.zip" -d $z && echo "  unpacked $z"; }
done
echo "  ATAC bias models found:"
find $L2B/ref/bias_models -iname '*.h5' 2>/dev/null | head -10 || echo "    none yet"
echo "  fold definitions found:"
find $L2B/ref/folds -iname '*.json' 2>/dev/null | head -5 || echo "    none yet"
echo

########################################################################
echo "==== 1. export the fragments ===="
########################################################################
cd $L2B
CELLTYPE=$CT Rscript $L2B/scripts/01_export_fragments.R
echo

echo "==== what came out ===="
ls -la $L2B/work/$CT/ 2>/dev/null
echo
echo "head of the fragment file (chrom, start, end, barcode, count):"
zcat $L2B/work/$CT/${CT}_fragments.tsv.gz 2>/dev/null | head -3 || true
echo
echo "disk after:"; df -h /path/to/project_root | tail -1
date
echo "DONE_L2B_STEP1_$CT"
