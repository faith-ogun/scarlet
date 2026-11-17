#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --mem=200G
#SBATCH -t 04:00:00
#SBATCH -J lisi_v3
#SBATCH -o /path/to/project/scarlet/analysis/_shared/logs/lisi_v3_%j.out
#SBATCH -e /path/to/project/scarlet/analysis/_shared/logs/lisi_v3_%j.err

# Re-run of the per-cell-type iLISI diagnostic on the CURRENT 511,503-cell v3 atlas.
# The 8 Sept run used build/snapatac2_io/harmony_matrix.csv, which is the pre-v3 565,253-cell
# Embedding (errata A4). See lisi_v3_by_celltype.py for the join logic.
#
# Reads only from scarlet/. Writes only to scarlet/analysis/_shared/outputs/.
# Estimated 5-15 min; walltime 4h.

exec 2>&1
set -u
module --force purge
module load env/release/2025.1
module load matplotlib/3.10.3-gfbf-2025a
module load scikit-learn/1.7.0-gfbf-2025a

export SCARLET_ROOT=/path/to/project/scarlet
mkdir -p "$SCARLET_ROOT/analysis/_shared/logs" "$SCARLET_ROOT/analysis/_shared/outputs"
python3 -c "import numpy,pandas,sklearn; print('numpy',numpy.__version__,'pandas',pandas.__version__,'sklearn',sklearn.__version__)"
date; echo
python3 "$SCARLET_ROOT/analysis/_shared/scripts/lisi_v3_by_celltype.py"
echo; date; echo "done."
