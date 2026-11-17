#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 04:00:00 -N1 -n1 -c8 --mem=360G -J regquad
#SBATCH -o /path/to/project/scarlet/analysis/layer2_motifs/logs/regulon_quadrants_%j.out
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
Rscript /path/to/project/scarlet/analysis/layer2_motifs/scripts/regulon_quadrants.R
