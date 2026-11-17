#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --job-name=cnv_rerun1mb
#SBATCH --output=/path/to/project/scarlet/analysis/cnv_malignancy/logs/cnv_rerun1mb_%j.out
#SBATCH --error=/path/to/project/scarlet/analysis/cnv_malignancy/logs/cnv_rerun1mb_%j.err

# Re-run epiAneufinder on I_HT374B1 at windowSize = 1e6, the production setting used
# For the other 51 CNV samples. The original run was the proof of concept and used
# 1e5, which put that sample on a coordinate grid the rest of the cohort does not
# share: only 1,347 of its 15,585 bins carry a "seq:start" key that any other sample
# also has.
#
# Output goes to a NEW directory, outputs/I_HT374B1_1MB. The original 1e5 results are
# deliberately left in place, because cnv_score_rerun_1mb_v3.R has to rebuild the
# frozen v3 direction vector from the 52 original outputs exactly as they were.
#
# Roughly 1 to 2 hours expected: the 1e5 proof of concept took about 1h50m on 15,585
# windows, and this run has 2,296 windows and reuses the existing fragments export.
#
# Usage: sbatch cnv_rerun_1mb.sbatch [SOURCE_SAMPLE] [OUT_NAME]

set -euo pipefail

SAMPLE="${1:-I_HT374B1}"
OUTNAME="${2:-${SAMPLE}_1MB}"

module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
export SCARLET_ROOT=/path/to/project/scarlet

echo "1Mb re-run: source sample $SAMPLE -> output dir $OUTNAME"
Rscript "$SCARLET_ROOT/analysis/cnv_malignancy/scripts/cnv_rerun_1mb.R" "$SAMPLE" "$OUTNAME"
