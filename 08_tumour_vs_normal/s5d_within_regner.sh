#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=480G
#SBATCH -t 06:00:00
#SBATCH -J s5d_regner
#SBATCH -o /path/to/project/scarlet/analysis/reactivation/logs/s5d_within_regner_%j.out
#SBATCH -e /path/to/project/scarlet/analysis/reactivation/logs/s5d_within_regner_%j.err
exec 2>&1
set -euo pipefail

# One getGroupSE over 46,390 nuclei. Cheaper than a single marker contrast, which took 55
# Minutes on 1,000 subsampled cells, and it uses every nucleus instead of 500 per group.
# Six-hour window is generous.
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
command -v Rscript || { echo "Rscript not on PATH, stopping before the expensive call"; exit 1; }

cd /path/to/project/scarlet
mkdir -p analysis/reactivation/logs analysis/reactivation/outputs
[ -d build/SCARLET_Atlas_full ] || { echo "MISSING atlas"; exit 1; }

Rscript analysis/reactivation/scripts/s5d_within_regner.R
