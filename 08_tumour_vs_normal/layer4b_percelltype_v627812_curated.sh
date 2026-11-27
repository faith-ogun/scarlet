#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=480G
#SBATCH --array=1-4
#SBATCH --job-name=layer4b_curated
#SBATCH --output=/path/to/project/scarlet/analysis/layer1_accessibility/logs/layer4b_curated_%A_%a.out
#
# Layer 4b sensitivity (27 Nov 2026): one state per array task, tumour arm = curated tumour only.
# Each released contrast took 1 h 41 m to 2 h 15 m (job of 13 Sep, file times); 6 h is padded
# because Slurm cannot extend a running job.
# Part of the SCARLET analysis code (08_tumour_vs_normal).
# Paths and the Slurm account are placeholders; see the repository README.
set -euo pipefail
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
export SCARLET_ROOT=/path/to/project/scarlet
STATES=(Basal_Myoepithelial Luminal Normal_Epithelium_Mixed Normal_Myoepithelial)
STATE=${STATES[$((SLURM_ARRAY_TASK_ID - 1))]}
cd "$HOME"
Rscript /path/to/project/scarlet/analysis/layer1_accessibility/scripts/layer4b_percelltype_v627812_curated.R "$STATE"
