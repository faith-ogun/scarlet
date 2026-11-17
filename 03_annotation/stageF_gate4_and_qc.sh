#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -t 02:00:00
#SBATCH -N 1 -n 1 -c 8 --mem=128G
#SBATCH -J gate4
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/gate4_%j.out
#SBATCH -e /path/to/project/scarlet/build/annotation_rna/logs/gate4_%j.err
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/stageF_gate4_and_qc.R
