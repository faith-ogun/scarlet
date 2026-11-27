#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=200G
#SBATCH -t 04:00:00
#SBATCH -J ferr_probe_export
#SBATCH -o /path/to/project/FERR/logs/probe_export_%j.log

exec 2>&1
set -u
module --force purge
module load env/release/2025.1
module load R/4.5.1
echo "host: $(hostname)  start: $(date)"
Rscript /path/to/project/FERR/scripts/probe_export.R
echo "rc=$?  end: $(date)"
