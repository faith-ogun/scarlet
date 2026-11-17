#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 24:00:00 -N1 --exclusive -J reint_full
#SBATCH -o /path/to/home/scarlet_reintegration/logs/reint_full_%j.out
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
cd /path/to/home/scarlet_reintegration/scripts
Rscript reintegrate_full.R
