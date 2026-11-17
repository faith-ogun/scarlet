#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=16:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --job-name=holdout_stepD2_cellstates
#SBATCH --output=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepD2_cellstates_%j.out
#SBATCH --error=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepD2_cellstates_%j.err

# Step D2 of the Sundaram TCGA breast holdout: the atlas's 23 cell states transferred to the holdout, and
# Immune and stromal subclustering as the atlas did it, for the post hoc follow-ups to Step C2, as planned
# stepC2_tests.sh.
#
# Resources: C2 took 32 minutes per iterative LSI and about 23 minutes per reference transfer. Here: two
# LSIs, two transfers against a larger reference, the reference build from 87 discovery Arrow files, two
# small subset embeddings, one fine transfer and three pseudobulks. Expect 3 to 5 hours; 16 hours
# requested. Every stage persists before the next starts and is reused on a rerun. Reads the discovery
# project only; writes nothing to it.

set -euo pipefail

module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
# GSL is NOT pulled in by the R module. Without it, DirichletMultinomial.so cannot resolve
# libgsl.so.28 and the failure lands after the expensive call (180 and 45 minutes lost before).
module load GSL/2.8-GCC-14.2.0

export SCARLET_ROOT=/path/to/project/scarlet
export R_LIBS_USER=/path/to/project/R_libs
mkdir -p "$SCARLET_ROOT/hpc/holdout_sundaram/logs"

echo "host : $(hostname)"
echo "job  : ${SLURM_JOB_ID:-none}"
echo "start: $(date)"
Rscript "$SCARLET_ROOT/hpc/holdout_sundaram/stepD2_cellstates.R"
echo "done : $(date)"
