#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -t 01:30:00
#SBATCH -N 1 -n 1 -c 8 --mem=110G
#SBATCH -J stageG
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/stageG_%j.out
#SBATCH -e /path/to/project/scarlet/build/annotation_rna/logs/stageG_%j.err
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/stageG_finalize_v2.R
