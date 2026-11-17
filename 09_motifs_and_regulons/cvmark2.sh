#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 08:00:00 -N1 -n1 -c16 --mem=200G -J cvmark2
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/cvmark2_%j.out
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a; module load GSL/2.8-GCC-14.2.0
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/figjobs/cvmark2.R
