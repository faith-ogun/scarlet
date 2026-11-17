#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=180G
#SBATCH -t 04:00:00
#SBATCH -J s3_hier
#SBATCH -o /path/to/project/scarlet/analysis/layer1_accessibility/logs/s3_hierarchy_%j.out
#SBATCH -e /path/to/project/scarlet/analysis/layer1_accessibility/logs/s3_hierarchy_%j.err
exec 2>&1
set -euo pipefail

# Section 3, Axis A of the manuscript spine: the normal differentiation hierarchy.
# Module block copied from l4_4c_arm1_reseeded.sh, which ran. GSL alone is not enough:
# The release env and the R module come first, and job 5212961 died at exit 127 in five
# seconds for exactly that reason.
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
module list 2>&1 | head -8
command -v Rscript || { echo "Rscript not on PATH, stopping before the expensive call"; exit 1; }

cd /path/to/project/scarlet
mkdir -p analysis/layer1_accessibility/logs analysis/layer1_accessibility/outputs/s3_hierarchy
Rscript analysis/layer1_accessibility/scripts/s3_normal_hierarchy.R
