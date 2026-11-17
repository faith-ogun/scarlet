#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -t 23:59:00
#SBATCH -N 1 -n 1 -c 16 --mem=256G
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/d1b_%x_%j.out
#SBATCH -e /path/to/project/scarlet/build/annotation_rna/logs/d1b_%x_%j.err
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
cd /path/to/project/scarlet
Rscript build/annotation_rna/scripts/stageD1b_transfer_one.R "$1" "$2" "$3"
