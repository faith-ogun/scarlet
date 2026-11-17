#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=180G
#SBATCH -t 04:00:00
#SBATCH -J l3_bothsigns
#SBATCH -o /path/to/project/scarlet/logs/l3_bothsigns_%j.out
#SBATCH -e /path/to/project/scarlet/logs/l3_bothsigns_%j.err
set -u
module --force purge
module load env/release/2025.1
module load R
module load GSL/2.8-GCC-14.2.0     # ArchR reaches TFBSTools by S4 dispatch; without this the
                                   # failure lands AFTER the expensive call. Cost: 180 min, twice.
Rscript /path/to/project/scarlet/hpc/layer3/export_all_links_bothsigns.R
echo "exit=$?  $(date)"
