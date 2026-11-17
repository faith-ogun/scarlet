#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 12:00:00 -N1 -n1 -c16 --mem=480G -J a8_circ
#SBATCH -o /path/to/project/scarlet/analysis/layer3_peak2gene/logs/a8_circ_%j.out
# Added 13 September 2026. Three A8 jobs failed silently at the one-hour mark and nobody. Part of the SCARLET analysis code (12_peak_to_gene_and_contact).
# Paths and the Slurm account are placeholders; see the repository README.
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
# GSL is NOT pulled in by the R module. Without it DirichletMultinomial.so cannot resolve
# Libgsl.so.28, TFBSTools fails to load, and any S4 dispatch touching a TFBSTools class dies.
# That killed job 5201200 after 180 minutes and job 5205432 after 45, both at the saveRDS
# AFTER the expensive call had completed. layer4_v4_batch.sh already carried this fix.
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
export SCARLET_ROOT=/path/to/project/scarlet
echo "CELLTYPE=$CELLTYPE"
Rscript /path/to/project/scarlet/analysis/layer3_peak2gene/scripts/a8_circularity_bound.R
