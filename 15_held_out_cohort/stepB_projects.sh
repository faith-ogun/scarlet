#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --job-name=holdout_stepB_projects
#SBATCH --output=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepB_projects_%j.out
#SBATCH --error=/path/to/project/scarlet/hpc/holdout_sundaram/logs/stepB_projects_%j.err

# Step B of the Sundaram TCGA breast holdout: two ArchR projects from the Step A Arrow files,
# The authors' nuclei matched by barcode (main) and the first-pass gate (sensitivity), each with
# sample metadata, author labels and doublet removal at the discovery parameters.
# stepA_arrows.sh.
#
# Resources: no timing on record. Each project copies the 26.8 GB of Arrow files, then runs a
# per-library LSI, UMAP and doublet simulation on at most 10,706 nuclei; discovery scored 88
# samples in 30 to 60 minutes on one thread. Resubmitted 18 Oct on one thread after job 5351818 hung
# for its full 12 h at 8 threads. Expect 2 to 4 hours single-threaded; 12 hours requested. Writes about 55 GB.
#
# HOLDOUT ONLY. These projects must never be passed to a discovery project.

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
Rscript "$SCARLET_ROOT/hpc/holdout_sundaram/stepB_projects.R"
echo "done : $(date)"
