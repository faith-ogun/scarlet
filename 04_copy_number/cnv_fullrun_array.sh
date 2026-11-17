#!/bin/bash -l
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=default
#SBATCH --time=02:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --job-name=cnv_full
#SBATCH --array=1-52%12
#SBATCH --output=/path/to/project/scarlet/analysis/cnv_malignancy/logs/cnv_full_%A_%a.out
#SBATCH --error=/path/to/project/scarlet/analysis/cnv_malignancy/logs/cnv_full_%A_%a.err

module load env/release/2025.1
module load R/4.5.1-gfbf-2025a
module load Python/3.13.1-GCCcore-14.2.0
export SCARLET_ROOT=/path/to/project/scarlet

SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SCARLET_ROOT/analysis/cnv_malignancy/scripts/cnv_samples.txt")
echo "Array task ${SLURM_ARRAY_TASK_ID} -> sample $SAMPLE"
Rscript "$SCARLET_ROOT/analysis/cnv_malignancy/scripts/cnv_fullrun.R" "$SAMPLE"
