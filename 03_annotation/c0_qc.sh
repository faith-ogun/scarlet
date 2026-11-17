#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 00:20:00 -N1 -n1 -c4 --mem=64G -J c0qc
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/c0qc_%j.out
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/c0_qc.R
