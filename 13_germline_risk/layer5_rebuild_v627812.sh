#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 12:00:00 -N1 -n1 -c8 --mem=300G -J l5_rebuild
#SBATCH -o /path/to/project/scarlet/analysis/layer5_gwas/logs/l5_rebuild_%j.out
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
export SCARLET_ROOT=/path/to/project/scarlet
Rscript /path/to/project/scarlet/analysis/layer5_gwas/scripts/layer5_rebuild_v627812.R
