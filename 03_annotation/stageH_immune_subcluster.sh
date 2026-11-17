#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -t 04:00:00
#SBATCH -N 1 -n 1 -c 12 --mem=160G
#SBATCH -J immsub
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/immsub_%j.out
#SBATCH -e /path/to/project/scarlet/build/annotation_rna/logs/immsub_%j.err
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/stageH_immune_subcluster.R
