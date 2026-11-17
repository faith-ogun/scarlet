#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --job-name=holdout_stepA_arrows
#SBATCH --output=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepA_arrows_%j.out
#SBATCH --error=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepA_arrows_%j.err

# Step A of the Sundaram TCGA breast holdout: build 16 ArchR Arrow files from the delivered
# Wrapper copied from analysis/layer4_tumour_normal/scripts/layer4_v4_batch.sh.
#
# Resources: the Mac build, single-threaded, took 183 minutes. 12 hours is about four times the
# Fully sequential time, so the job finishes even if 8 threads gain nothing. Expect about 1 hour.
# Writes about 27 GB to build/holdout_sundaram_archr/.
#
# HOLDOUT ONLY. These Arrow files must never be passed to a discovery project.

set -euo pipefail

module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
# GSL is NOT pulled in by the R module. Without it, DirichletMultinomial.so cannot resolve
# libgsl.so.28 and the failure lands after the expensive call (180 and 45 minutes lost before).
module load GSL/2.8-GCC-14.2.0

export SCARLET_ROOT=/path/to/project/scarlet
export R_LIBS_USER=/path/to/project/R_libs
mkdir -p "$SCARLET_ROOT/hpc/holdout_sundaram/logs"
mkdir -p "$SCARLET_ROOT/build/holdout_sundaram_archr"

echo "host : $(hostname)"
echo "job  : ${SLURM_JOB_ID:-none}"
echo "start: $(date)"
Rscript "$SCARLET_ROOT/hpc/holdout_sundaram/stepA_arrows.R"
echo "done : $(date)"
