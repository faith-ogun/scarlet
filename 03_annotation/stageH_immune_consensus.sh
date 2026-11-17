#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 01:30:00 -N 1 -n 1 -c 8 --mem=110G -J immcons2
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/immcons2_%j.out
#SBATCH -e /path/to/project/scarlet/build/annotation_rna/logs/immcons2_%j.err
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/stageH_immune_consensus.R
