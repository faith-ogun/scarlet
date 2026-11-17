#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=18:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --job-name=holdout_stepC2_tests
#SBATCH --output=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepC2_tests_%j.out
#SBATCH --error=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepC2_tests_%j.err

# StepC1_peakmatrix.sh.
#
# Resources: no timing on record for this step. Per set: iterative LSI at one thread (discovery
# setting), two reference transfers at eight threads, and for the main set kNN clustering and the
# gene score matrix; then donor sums from the Arrow files. Expect about 3 to 5 hours for both sets;
# 18 hours requested. Reads the discovery peak set only; writes nothing to the discovery project.
#
# HOLDOUT ONLY.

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
Rscript "$SCARLET_ROOT/hpc/holdout_sundaram/stepC2_tests.R"
echo "done : $(date)"
