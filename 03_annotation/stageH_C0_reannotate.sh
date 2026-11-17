#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 04:00:00 -N1 -n1 -c12 --mem=160G -J c0relab
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/c0relab_%j.out
#SBATCH -e /path/to/project/scarlet/build/annotation_rna/logs/c0relab_%j.err
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/stageH_C0_reannotate.R
