#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=240G
#SBATCH --job-name=f4g_regner_traj
#SBATCH --output=/path/to/project/scarlet/analysis/layer4_tumour_normal/logs/f4g_%j.out
#SBATCH --error=/path/to/project/scarlet/analysis/layer4_tumour_normal/logs/f4g_%j.err
set -euo pipefail
# EVERY ArchR WRAPPER NEEDS GSL. Without it TFBSTools fails to load through S4 dispatch and the
# Failure lands AFTER the expensive call. That has cost 180 minutes and 45 minutes on separate
# jobs in this project.
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
# STOP BEFORE THE EXPENSIVE CALL if the toolchain is not actually there. The first submission of
# this job named a module that does not exist on MeluXina and would have reached Rscript with no R.
command -v Rscript || { echo "Rscript not on PATH, stopping before the expensive call"; exit 1; }
mkdir -p /path/to/project/scarlet/analysis/layer4_tumour_normal/logs
cd /path/to/project/scarlet
Rscript analysis/layer4_tumour_normal/scripts/f4g_regner_trajectory.R
