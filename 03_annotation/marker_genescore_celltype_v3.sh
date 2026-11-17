#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q short
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=180G
#SBATCH -t 04:00:00
#SBATCH -J f1b_markers
#SBATCH -o /path/to/project/scarlet/logs/f1b_markers_%j.out
#SBATCH -e /path/to/project/scarlet/logs/f1b_markers_%j.err
set -u
module --force purge
module load env/release/2025.1
module load R
module load GSL/2.8-GCC-14.2.0     # ArchR reaches TFBSTools by S4 dispatch; without this the
                                   # failure lands AFTER the expensive call. 180 min, twice.
Rscript /path/to/project/scarlet/hpc/layer1/marker_genescore_celltype_v3.R
echo "exit=$?  $(date)"
