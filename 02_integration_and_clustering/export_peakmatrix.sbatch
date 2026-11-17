#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 12:00:00 -N1 --exclusive -J reint_peakmat
#SBATCH -o /path/to/home/scarlet_reintegration/logs/peakmat_%j.out
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
cd /path/to/home/scarlet_reintegration/scripts
Rscript export_peakmatrix.R
