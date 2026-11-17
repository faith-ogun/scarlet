#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --job-name=holdout_stepC1_peaks
#SBATCH --output=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepC1_peakmatrix_%j.out
#SBATCH --error=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepC1_peakmatrix_%j.err

# Step C1 of the Sundaram TCGA breast holdout: count holdout fragments in the 627,812 discovery
# Regions (addPeakSet + addPeakMatrix) in both Step B projects. Quantification only; the three
# pre-specified tests are Step C2, written after their definitions are fixed.
# Wrapper copied from stepB_projects.sh.
#
# Resources: no timing on record for this step. 16 Arrow files per project, about 50,500 and 67,900
# nuclei. Expect about 1 to 2 hours; 12 hours requested. Reads the discovery project, writes nothing to it.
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
Rscript "$SCARLET_ROOT/hpc/holdout_sundaram/stepC1_peakmatrix.R"
echo "done : $(date)"
