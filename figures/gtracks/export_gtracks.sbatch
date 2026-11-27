#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p cpu -q default -t 10:00:00 -N1 --exclusive -J gtracks_bw
#SBATCH -o /path/to/home/scarlet_gtracks/gtracks_%j.out
module load env/release/2025.1; module load R/4.5.1-gfbf-2025a
cd /path/to/home/scarlet_gtracks
Rscript export_gtracks.R
