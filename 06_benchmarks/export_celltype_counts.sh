#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 00:30:00
#SBATCH -J ctcount
#SBATCH -o /path/to/project/scarlet/analysis/_shared/logs/export_celltype_counts_%j.out
#SBATCH -e /path/to/project/scarlet/analysis/_shared/logs/export_celltype_counts_%j.err
exec 2>&1
set -euo pipefail

module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
command -v Rscript || { echo "Rscript not on PATH, stopping before the expensive call"; exit 1; }

cd /path/to/project/scarlet
mkdir -p analysis/_shared/logs analysis/reactivation/outputs
[ -d build/SCARLET_Atlas_full ] || { echo "MISSING atlas"; exit 1; }

Rscript analysis/_shared/scripts/export_celltype_counts.R
