#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 64
#SBATCH --mem=240G
#SBATCH -t 04:00:00
#SBATCH -J p34_free
#SBATCH -o /path/to/project/scarlet/logs/51_p34_%j.out
#SBATCH -e /path/to/project/scarlet/logs/51_p34_%j.err
exec 2>&1
set -euo pipefail

# P34: patient-privacy without the clustering.
#
# The published number uses Leiden clusters twice over: the statistic is a property of the clusters,
# And the label saying which cells are tumour epithelium was assigned per cluster. P38 showed that
# is not hypothetical -- Luminal_AR_high reads as 0.00% private while being 96.1% one tumour block.
#
# This version takes malignancy from the per-cell CNV score, which is computed from copy number and
# never touches the embedding, and measures privacy as the effective number of samples among each
# nucleus's 50 nearest neighbours. No clusters on either side.
#
# GSL because every ArchR wrapper needs it; the R step only reads an RDS but the rule is the rule.

module --force purge
module load env/release/2025.1
module load GSL/2.8-GCC-14.2.0
module load R/4.5.1-gfbf-2025a
module load micromamba/1.5.7
export MAMBA_ROOT_PREFIX=/path/to/project/FERR/envs/mamba_root
export R_LIBS_USER=/path/to/project/R_libs

F=/path/to/project/scarlet
S=$F/hpc/scarlet/scripts
O=$F/analysis/composition/outputs
mkdir -p $F/logs $O

date; echo "node=$(hostname)"

echo "==== 1. export the corrected embedding ===="
if ls $O/reduceddims_*.csv >/dev/null 2>&1; then
  echo "  already exported: $(ls $O/reduceddims_*.csv)"
else
  Rscript $S/export_reduceddims.R "$F/build/SCARLET_Atlas_full/Save-ArchR-Project.rds" "$O"
fi
RD=$(ls $O/reduceddims_*.csv | head -1)
echo "  using $RD"

echo
echo "==== 2. the cluster-free statistic ===="
eval "$(micromamba shell hook --shell bash)"
micromamba activate /path/to/project/FERR/envs/neoloop
python3 -c "import sklearn, scipy; print('sklearn', sklearn.__version__, 'scipy', scipy.__version__)"
python3 $S/p34_clusterfree_privacy.py \
  "$RD" \
  "$O/cellcoldata_v511503.csv" \
  "$F/analysis/cnv_malignancy/outputs/per_cell_cnv_score_v5.csv" \
  "$O/p34_clusterfree_privacy.csv"
date
echo "DONE_P34"
