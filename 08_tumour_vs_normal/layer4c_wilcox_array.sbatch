#!/bin/bash -l
#SBATCH --job-name=scarlet_l4c_wilcox
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --array=1-12
#SBATCH --output=%x_%A_%a.log

set -euo pipefail
module load env/release/2025.1
module load R/4.5.1
# /project quota-full; run from $HOME so logs + ArchRLogs + outputs land in $HOME (atlas read-only).
cd "$HOME/scarlet_epshift"
echo "host: $(hostname)  task: ${SLURM_ARRAY_TASK_ID}  start: $(date)"
Rscript "$HOME/scarlet_epshift/layer4c_wilcox_array.R"
echo "done task ${SLURM_ARRAY_TASK_ID}: $(date)"
