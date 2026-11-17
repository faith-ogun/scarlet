#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=480G
#SBATCH --job-name=layer4b_percelltype_v627812
#SBATCH --output=/path/to/project/scarlet/analysis/layer1_accessibility/logs/layer4b_percelltype_v627812_%j.out
# Part of the SCARLET analysis code (08_tumour_vs_normal).
# Paths and the Slurm account are placeholders; see the repository README.
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
cd "$HOME"
Rscript /path/to/project/scarlet/analysis/layer1_accessibility/scripts/layer4b_percelltype_v627812.R
