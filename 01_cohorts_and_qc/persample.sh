#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q short -t 00:30:00 -N1 -n1 -c4 --mem=64G -J persample
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/persample_%j.out
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/figjobs/persample.R
