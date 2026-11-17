#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=480G
#SBATCH -t 16:00:00
#SBATCH -J s5_react
#SBATCH -o /path/to/project/scarlet/analysis/reactivation/logs/s5_reactivation_%j.out
#SBATCH -e /path/to/project/scarlet/analysis/reactivation/logs/s5_reactivation_%j.err
exec 2>&1
set -euo pipefail

# Section 5, the programme-definition half. Sized from job 5204619, which ran four
# PeakMatrix marker contrasts on this atlas in 7h40m at 480G, so roughly two hours each.
# This is two contrasts plus one getGroupSE over all 511,503 cells: budget ~6h, window 16h.
#
# Module block copied verbatim from s3_normal_hierarchy.sh, which ran (job 5214004, 3m57s).
# GSL alone is NOT enough. Job 5212961 died at exit 127 in five seconds with GSL loaded and
# No R, and 5213132 died on a guessed project path. Both are guarded below.
module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load GSL/2.8-GCC-14.2.0
export R_LIBS_USER=/path/to/project/R_libs
module list 2>&1 | head -8
command -v Rscript || { echo "Rscript not on PATH, stopping before the expensive call"; exit 1; }

cd /path/to/project/scarlet
mkdir -p analysis/reactivation/logs analysis/reactivation/outputs

# preflight: both inputs must exist before 480G is held for six hours
S3=analysis/layer1_accessibility/outputs/s3_hierarchy/s3_per_nucleus_scores.csv
[ -s "$S3" ] || { echo "MISSING section 3 scores at $S3"; exit 1; }
[ -d build/SCARLET_Atlas_full ] || { echo "MISSING atlas at build/SCARLET_Atlas_full"; exit 1; }
echo "preflight ok: $(wc -l < "$S3") lines in the section 3 table"

Rscript analysis/reactivation/scripts/s5_reactivation_programmes.R
