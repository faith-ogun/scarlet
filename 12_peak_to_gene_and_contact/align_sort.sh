#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 01:00:00
#SBATCH -J ferr_align_sort
#SBATCH -o /path/to/project/FERR/logs/align_sort_%j.log

exec 2>&1
set -u
module --force purge
module load env/release/2025.1
module load R/4.5.1
echo "host: $(hostname)  start: $(date)"
Rscript /path/to/project/FERR/scripts/align_sort.R
echo "rc=$?  end: $(date)"
