#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --job-name=holdout_stepD1_pseudobulk
#SBATCH --output=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepD1_pseudobulk_%j.out
#SBATCH --error=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepD1_pseudobulk_%j.err

# Step D1 of the Sundaram TCGA breast holdout: pseudobulk count matrices for the post hoc follow-ups to
# Wrapper copied from stepC2_tests.sh.
#
# Resources: C2 summed 46,968 holdout nuclei from the Arrow files in about 6 minutes; discovery is about
# Ten times larger, so expect 1 to 2 hours in all. 12 hours requested. Reads the discovery project only;
# writes nothing to it.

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
Rscript "$SCARLET_ROOT/hpc/holdout_sundaram/stepD1_pseudobulk.R"
echo "done : $(date)"
