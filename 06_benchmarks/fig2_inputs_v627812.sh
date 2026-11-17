#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q short -t 00:30:00 -N1 -n1 -c4 --mem=200G -J fig2in
#SBATCH -o /path/to/project/scarlet/analysis/layer1_accessibility/logs/fig2in_%j.out
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
Rscript /path/to/project/scarlet/analysis/layer1_accessibility/scripts/fig2_inputs_v627812.R
