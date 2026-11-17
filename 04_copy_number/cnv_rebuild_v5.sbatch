#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --job-name=cnv_rebuild_v5
#SBATCH --output=/path/to/project/scarlet/analysis/cnv_malignancy/logs/cnv_rebuild_v5_%j.out
#SBATCH --error=/path/to/project/scarlet/analysis/cnv_malignancy/logs/cnv_rebuild_v5_%j.err

# Rebuild the CNV derived tables that read the per-sample epiAneufinder state
# Matrices, on the corrected v4 input set: I_HT374B1 from the 1 Mb re-run
# (I_HT374B1_1MB/) instead of the 100 kb run, plus the T_HT497B1 gap-fill.
#
# Two stages, submitted as two independent jobs so one failure does not block the
# other. Neither reads the other's output.
#
#   agg  cnv_aggregate_v5.R    -> per_cell_aneuploidy_allsamples_v5.csv
#                                 cnv_malignancy_summary_by_group_v5.csv
#                                 cnv_aneuploid_by_celltype_v5.csv
#                                 atlas_pseudobulk_profile_v5.csv
#   viz  cnv_viz_matrices_v5.R -> cnv_singlecell_matrix_v5.csv
#                                 cnv_singlecell_meta_v5.csv   (CNV-gated normal_epi)
#                                 cnv_persample_pseudobulk_v5.csv
#                                 cnv_oncogene_by_compartment_v5.csv
#                                 cnv_oncogene_by_subtype_v5.csv
#
# viz requires normal_epi_gate_v5.csv to exist already; build it with
# build_normal_epi_gate.py --scores per_cell_cnv_score_v5.csv first.
#
# Usage:
#   sbatch cnv_rebuild_v5.sbatch agg
#   sbatch cnv_rebuild_v5.sbatch viz

set -euo pipefail

STAGE="${1:-agg}"

module load env/release/2025.1
module load R/4.5.1-gfbf-2025a

export SCARLET_ROOT=/path/to/project/scarlet
S="$SCARLET_ROOT/analysis/cnv_malignancy/scripts"
mkdir -p "$SCARLET_ROOT/analysis/cnv_malignancy/logs"

case "$STAGE" in
  agg) SCRIPT="$S/cnv_aggregate_v5.R" ;;
  viz) SCRIPT="$S/cnv_viz_matrices_v5.R" ;;
  *)   echo "unknown stage: $STAGE (expected agg or viz)" >&2; exit 2 ;;
esac

echo "stage: $STAGE"
echo "host : $(hostname)"
echo "start: $(date)"
Rscript "$SCRIPT"
echo "done : $(date)"
