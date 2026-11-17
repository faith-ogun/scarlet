#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT -p gpu -q default -t 12:00:00 -N1 -G1 -c16 -J reint_peakvi
#SBATCH -o /path/to/home/scarlet_reintegration/logs/peakvi_%j.out
set -e
module load env/release/2024.1
module load PyTorch/2.3.0-foss-2024a-CUDA-12.6.0
source $HOME/scvienv/bin/activate
python /path/to/home/scarlet_reintegration/scripts/peakvi.py
