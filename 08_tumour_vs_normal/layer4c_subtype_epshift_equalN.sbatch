#!/bin/bash -l
#SBATCH --job-name=scarlet_l4c_epshift
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
module load env/release/2025.1
module load R/4.5.1
# /project is quota-full; run from $HOME so logs + ArchRLogs + outputs land in $HOME (atlas read-only).
cd "$HOME/scarlet_epshift"
echo "host: $(hostname)  start: $(date)  cwd: $(pwd)"
Rscript "$HOME/scarlet_epshift/layer4c_subtype_epshift_equalN.R"
echo "done: $(date)"
