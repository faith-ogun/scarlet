#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 02:00:00 -N1 -n1 -c8 --mem=96G -J tfreg2
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/tfreg2_%j.out
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a; module load GSL/2.8-GCC-14.2.0
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/figjobs/tfreg2.R
