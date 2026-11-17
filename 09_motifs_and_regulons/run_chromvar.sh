#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 2-00:00:00 -N1 -n1 -c16 --mem=180G -J chromVAR
#SBATCH -o /path/to/project/scarlet/build/annotation_rna/logs/chromVAR_%j.out
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a; module load GSL/2.8-GCC-14.2.0
export SCARLET_ROOT=/path/to/project/scarlet
Rscript /path/to/project/scarlet/build/annotation_rna/scripts/figjobs/job_chromvar.R
