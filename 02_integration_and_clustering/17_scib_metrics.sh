#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH --mem=400G
#SBATCH -t 24:00:00
#SBATCH -J scib_metrics
#SBATCH -o /path/to/project/scarlet/analysis/_shared/logs/scib_metrics_%j.out
#SBATCH -e /path/to/project/scarlet/analysis/_shared/logs/scib_metrics_%j.err

# Composition-robust integration metrics: graph connectivity, PCR batch, batch ASW,
#
# WHY. The integration section rests on one absolute number, global median iLISI 1.000
# Against a ceiling of 3.077. LISI is the one metric in this family documented to be
# unstable under cell-type composition imbalance (Luetge et al., Life Sci Alliance 2021),
# and a single absolute value cannot separate "the composition forbids mixing" from
# "the method did not mix". The four scIB metrics computed here are stable under that
# imbalance, and they are computed on three arms over the same nuclei, which is what
# actually answers the question:
#
#   unintegrated IterativeLSI  -> the scIB baseline; PCR comparison is undefined without it
#   Harmony theta = 2          -> the embedding the atlas ships
#   PeakVI latent              -> the non-Harmony comparator (action 4 of the same section)
#
# ArchR ships none of these metrics, so this is a standalone step outside the workflow.
#
# READS ONLY  scarlet/reintegration/outputs/{full_iterativeLSI,full_harmony_t2,
#             peakvi_latent}.csv, build/annotation_rna/outputs/cell_annotations.csv,
#             analysis/_shared/outputs/per_sample_metadata.csv
# WRITES ONLY scarlet/analysis/_shared/outputs/integration_scib_*.csv and this log.
#             The atlas is never opened. No ArchR call anywhere in this job.
#
# RUNTIME. Two brute-force 511,503-nucleus kNN graphs dominate. Stage 2 (109,371 matched
# nuclei, three arms) runs first so every code path is exercised inside the first hour and
# the PeakVI comparator lands early; stage 1 (full atlas, two arms) follows. Results are
# rewritten to CSV after every single metric, so a walltime kill still leaves everything
# computed up to that point on disk. Estimate 5-8 h; walltime 24 h is over the 2x rule.

exec 2>&1
set -u

module --force purge
# the stack proven by jobs 5189497 / 5189510 (the iLISI runs); scikit-learn and matplotlib
# on gfbf-2025a pull numpy, scipy and pandas as dependencies
module load env/release/2025.1
module load scikit-learn/1.7.0-gfbf-2025a
module load matplotlib/3.10.3-gfbf-2025a

export SCARLET_ROOT=/path/to/project/scarlet
mkdir -p "$SCARLET_ROOT/analysis/_shared/logs" "$SCARLET_ROOT/analysis/_shared/outputs"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-32}
export OPENBLAS_NUM_THREADS=$OMP_NUM_THREADS
export MKL_NUM_THREADS=$OMP_NUM_THREADS

# ---------------------------------------------------------------------------------------
# Optional: leidenalg for the isolated-label F1 clustering sweep, which is how scIB does it.
# It is not in the module stack. This attempt is deliberately NON-FATAL: if the venv or the
# install fails, the Python script falls back to a MiniBatchKMeans granularity sweep and
# records which backend it used in the output. $HOME has a 100,000-inode cap (32,707 used
# at submission), and igraph plus leidenalg is a few hundred files, so this is inode-safe.
# --no-cache-dir keeps pip out of $HOME/.cache.
# ---------------------------------------------------------------------------------------
SCIBENV="$HOME/scibenv"
if [ ! -x "$SCIBENV/bin/python" ]; then
  python3 -m venv --system-site-packages "$SCIBENV" || echo "venv creation failed; continuing"
fi
if [ -f "$SCIBENV/bin/activate" ]; then
  # shellcheck disable=SC1091
  source "$SCIBENV/bin/activate"
  pip install --no-cache-dir --timeout 60 --retries 1 igraph leidenalg 2>&1 | tail -5 \
    || echo "pip install failed; continuing with the k-means fallback"
  # a broken venv must not take the whole job down with it
  if ! python3 -c "import numpy, pandas, sklearn, scipy" 2>/dev/null; then
    echo "venv shadows the module stack; deactivating and using the modules alone"
    deactivate || true
  fi
fi

echo "=== environment ==="
which python3
python3 -c "import numpy,scipy,pandas,sklearn; print('numpy',numpy.__version__,'| scipy',scipy.__version__,'| pandas',pandas.__version__,'| sklearn',sklearn.__version__)"
python3 -c "import leidenalg,igraph; print('leidenalg',leidenalg.version,'| igraph',igraph.__version__)" 2>/dev/null \
  || echo "leidenalg: NOT AVAILABLE -> isolated-label F1 uses the MiniBatchKMeans sweep"
echo "cores: ${SLURM_CPUS_PER_TASK:-unset}   node: $(hostname)"
date
echo

python3 "$SCARLET_ROOT/analysis/_shared/scripts/scib_composition_robust.py"

echo
date
echo "done."
echo "  headline table : $SCARLET_ROOT/analysis/_shared/outputs/integration_scib_metrics.csv"
echo "  per-cell-type  : $SCARLET_ROOT/analysis/_shared/outputs/integration_scib_graphconn_by_celltype.csv"
echo "                   $SCARLET_ROOT/analysis/_shared/outputs/integration_scib_batchasw_by_celltype.csv"
echo "  isolated label : $SCARLET_ROOT/analysis/_shared/outputs/integration_scib_isolabel_f1.csv"
echo "  presence table : $SCARLET_ROOT/analysis/_shared/outputs/integration_scib_label_batch_presence.csv"
