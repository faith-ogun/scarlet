#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --job-name=cnv_gapfill
#SBATCH --output=/path/to/project/scarlet/analysis/cnv_malignancy/logs/cnv_gapfill_%j.out
#SBATCH --error=/path/to/project/scarlet/analysis/cnv_malignancy/logs/cnv_gapfill_%j.err

# Gap-fill: run epiAneufinder on ONE tumour sample that was missing from the
# Original 52-sample CNV run (cnv_samples.txt).
#
# T_HT497B1 is the motivating case. It holds 533 of the 567 Normal_Epithelium_Mixed
# cells in tumour samples that carry no CNV score, which is the last real blind spot
# in the diploid gate. It was never scored because it is absent from cnv_samples.txt,
# not because its data is missing.
#
# Parameters come from cnv_fullrun.R unchanged, which means windowSize = 1e6.
# That is deliberate. 51 of the 52 existing samples were run at 1e6; only the
# I_HT374B1 proof-of-concept used 1e5, and its bins therefore do not line up with
# the shared direction vector. Running a new sample at 1e5 would make it just as
# incomparable, so 1e6 is the setting that keeps the score on the existing scale.
#
# Fragments are re-exported from the sample's Arrow file and deleted afterwards,
# exactly as every earlier run did. No pre-existing fragments.tsv.gz is needed.
#
# Usage: sbatch cnv_gapfill_run.sbatch T_HT497B1

set -euo pipefail

SAMPLE="${1:-T_HT497B1}"

module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load Python/3.13.1-GCCcore-14.2.0
export SCARLET_ROOT=/path/to/project/scarlet

echo "gap-fill CNV run for sample: $SAMPLE"
Rscript "$SCARLET_ROOT/analysis/cnv_malignancy/scripts/cnv_fullrun.R" "$SAMPLE"
