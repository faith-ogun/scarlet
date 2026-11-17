#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -t 00:15:00
#SBATCH -N 1 -n 1 -c 4 --mem=32G
#SBATCH -J gate3
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/gate3_%j.out
#SBATCH -e /path/to/project/scarlet/build/annotation_rna/logs/gate3_%j.err
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/stageE_gate3_reconcile.R
