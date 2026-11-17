#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=2-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=480G
#SBATCH --job-name=layer4_v4
#SBATCH --output=/path/to/project/scarlet/analysis/layer4_tumour_normal/logs/layer4_v4_%j.out
#SBATCH --error=/path/to/project/scarlet/analysis/layer4_tumour_normal/logs/layer4_v4_%j.err

# Layer 4 v4: tumour vs normal epithelial rewiring with the normal side gated on
# Per-cell copy number (normal_epi_gate_v4.csv, built from per_cell_cnv_score_v4.csv
# at the frozen 5.020 gate).
#
# Resources copied from build/annotation_rna/scripts/layer4_v3.sh, the submission
# that actually produced the current Layer 4 result: 16 cores, 480G, 2-day walltime.
# That run spent 111 minutes in getMarkerFeatures; this one runs two contrasts, so
# budget roughly four hours of compute inside the two-day limit.
#
# PREREQUISITE: analysis/cnv_malignancy/outputs/normal_epi_gate_v4.csv must exist.

set -euo pipefail

module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
# GSL is NOT pulled in by the R module. Without it, DirichletMultinomial.so cannot
# resolve libgsl.so.28, TFBSTools fails to load, and any S4 dispatch that touches a
# TFBSTools class dies. That is what killed job 5201200 on 2026-09-11: it happened
# INSIDE getMarkerFeatures, after the pairwise tests had run for 180 minutes and
# before the saveRDS on the next line, so three hours of compute were lost.
module load GSL/2.8-GCC-14.2.0

export SCARLET_ROOT=/path/to/project/scarlet
# GATE_VERSION defaults to v4 inside layer4_v4.R, which is the OLD frozen-gate table. It must be
# set explicitly or a six-hour run silently re-gates on the superseded 5.020 boundary. Job 5207918
# was cancelled one minute in for exactly that; the log line to check is "gate version:".
export GATE_VERSION=v5
mkdir -p "$SCARLET_ROOT/analysis/layer4_tumour_normal/logs"
mkdir -p "$SCARLET_ROOT/analysis/layer4_tumour_normal/outputs"

echo "host : $(hostname)"
echo "start: $(date)"
Rscript "$SCARLET_ROOT/analysis/layer4_tumour_normal/scripts/layer4_v4.R"
echo "done : $(date)"
