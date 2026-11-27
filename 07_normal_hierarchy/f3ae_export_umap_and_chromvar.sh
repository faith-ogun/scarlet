#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q short
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=180G
#SBATCH -t 04:00:00
#SBATCH -J f3ae_umap_motifs
#SBATCH -o /path/to/project/scarlet/logs/f3ae_%j.out
#SBATCH -e /path/to/project/scarlet/logs/f3ae_%j.err
set -u
module --force purge
module load env/release/2025.1
module load R
module load GSL/2.8-GCC-14.2.0     # ArchR reaches TFBSTools by S4 dispatch; without this the
                                   # failure lands AFTER the expensive call. 180 min, twice.
# The scripts default SCARLET_ROOT to a local path; point it at the project copy.
export SCARLET_ROOT=/path/to/project/scarlet
export R_LIBS_USER=/path/to/project/R_libs
Rscript /path/to/project/scarlet/hpc/layer1/f3ae_export_umap_and_chromvar.R
echo "exit=$?  $(date)"
