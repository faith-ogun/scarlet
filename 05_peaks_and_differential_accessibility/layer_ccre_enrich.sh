#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 2-00:00:00 -N1 -n1 -c8 --mem=120G -J ccre_enrich
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/ccre_enrich_%j.out
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/layer_ccre_enrich.R
