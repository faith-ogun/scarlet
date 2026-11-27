#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 06:00:00 -N1 -n1 -c16 --mem=480G -J l2_2a_cv
#SBATCH -o /path/to/project/scarlet/analysis/layer2_motifs/logs/l2_2a_cv_%j.out
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
export L2_OUT=/path/to/project/scarlet/analysis/layer2_motifs/outputs/chromvar_v627812
mkdir -p "$L2_OUT"
Rscript /path/to/project/scarlet/analysis/layer2_motifs/scripts/l2_2a_chromvar_v627812.R
