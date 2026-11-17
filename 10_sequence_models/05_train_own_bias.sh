#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p gpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --gres=gpu:1
#SBATCH --mem=220G          # 120G for the job + ~62G of node-local tmpfs scratch + margin
#SBATCH -t 30:00:00
#SBATCH -J l2b_ownbias
#SBATCH -o /path/to/project/layer2b/logs/05_ownbias_%j.out
#SBATCH -e /path/to/project/layer2b/logs/05_ownbias_%j.err
exec 2>&1
set -euo pipefail

# Layer 2b step 5: train a BREAST bias model from the atlas itself, in the background.
#
#   CELLTYPE=Luminal sbatch 05_train_own_bias.sh
#
# WHY, GIVEN STEP 3 SAID THE PRE-TRAINED ONES TRANSFER. Because "good enough" and "ours" are
# Different, and this costs nothing but queue time that is running anyway. The two candidates are
# trained on a leukaemia line (K562) and on skin fibroblasts. Neither has ever seen breast chromatin.
# The footprint test says neither has absorbed breast TF grammar, which is the thing that would
# ruin the arm, and that is enough to proceed. It is not enough to stop asking.
#
# swap it in when it lands. Same pattern as NCypher, where the fetal/OPC ChromBPNet is a placeholder
# for a breast-trained one.
#
# `chrombpnet bias pipeline` trains on the NON-PEAK regions, where signal should be enzyme bias and
# not regulatory grammar. -b here is the bias THRESHOLD FACTOR, not a model path: it caps how much
# signal a non-peak region may carry before it is dropped as probably-a-real-peak. 0.5 is the
# documented ATAC default and is left alone.

module --force purge
module load env/release/2025.1
module load micromamba/1.5.7
export MAMBA_ROOT_PREFIX=/path/to/project/FERR/envs/mamba_root
eval "$(micromamba shell hook --shell bash)"
micromamba activate /path/to/project/layer2b/envs/chrombpnet

# THE GPU DOES NOT WORK WITHOUT THIS LINE. Verified by job 5226856 on 19 September, which ran the
# same probe twice on one node: without the env's lib directory on LD_LIBRARY_PATH TensorFlow found
# 0 GPUs and put a matmul on the CPU; with it, 4 GPUs and the matmul on GPU:0. `micromamba activate`
# alone does NOT export it, so installing cudatoolkit and cudnn into the env is necessary and not
# sufficient. Without this the job trains on CPU at ~34 s/batch, which is the 48 node-hours lost on
# 19 September. It must come BEFORE the preflight so the gate tests the runtime the job will use.
export LD_LIBRARY_PATH="/path/to/project/layer2b/envs/chrombpnet/lib:${LD_LIBRARY_PATH:-}"

F=/path/to/project
L2B=$F/layer2b
CT=${CELLTYPE:-Luminal}
W=$L2B/work/$CT
REF=$L2B/ref
OUT=$W/bias_own${BIAS_TAG:-}
# SCRATCH GOES NODE-LOCAL, 18 September. This line used to read
#   export TMPDIR=$L2B/work/_tmp
# which put every temporary file on /project, the QUOTA-LIMITED shared filesystem. One chrombpnet
# run spills about 62 GB here (measured: four separate 14 GB `sort` temp files). Three jobs started
# within seven minutes of each other on 18 September, wanted ~187 GB between them, and two died:
#   sort: cannot create temporary file in '.../work/_tmp': Disk quota exceeded  -> BrokenPipeError
# It looked like a chrombpnet bug in auto_shift_detect and it was not. The compute nodes carry a
# 252 GB tmpfs with ~249 GB free at 2.7 GB/s, on no quota at all, so the scratch never needed to be
# on /project. Verified on mel2196 and mel0224 before this change. The trap matters: tmpfs is
# RAM-backed, so anything left behind is leaked node memory rather than disk.
export TMPDIR=/tmp/l2b_${SLURM_JOB_ID:-$$}
mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT
df -h /tmp | tail -1 | sed "s/^/  node-local scratch: /"

FRAG=$W/${CT}_fragments.sorted.tsv.gz
PEAKS=$W/${CT}_peaks.narrowPeak
NONPEAKS=$(ls $W/${CT}*negatives.bed 2>/dev/null | head -1 || true)
FOLD=$(find $REF/folds -name "fold_0.json" | head -1)

echo "################ Layer 2b step 5: breast bias model, $CT ################"
date; echo "node=$(hostname)"; nvidia-smi --query-gpu=name --format=csv,noheader || true
for p in "$FRAG" "$PEAKS" "$NONPEAKS" "$FOLD" "$REF/hg38.fa"; do
  [ -n "$p" ] && [ -s "$p" ] || { echo "MISSING: '$p'"; exit 1; }
done
[ -d "$OUT" ] && { echo "$OUT already exists. Move or remove it before rerunning."; exit 1; }
mkdir -p "$OUT"

# ---- REFERENCE PREFLIGHT, a hard gate -----------------------------------------------------
# Added 18 September after three failure rounds in one day cost about thirty GPU-hours, none of
# them a modelling error: scratch on a quota-limited filesystem, then chrom.sizes disagreeing with
# its own FASTA about chrY, then the same bug again because the fix went to the wrong file. Each
# was found only after the job had run for hours. This costs seconds and refuses to start the run
# if the reference is inconsistent with itself or with the data.
python3 "$L2B/scripts/00_preflight_reference.py" --celltype "$CT" || {
  echo "PREFLIGHT FAILED. Not submitting work to the GPU."; exit 1; }


chrombpnet bias pipeline \
  -ifrag "$FRAG" \
  -d ATAC \
  -g $REF/hg38.fa \
  -c $REF/hg38.chrom.sizes \
  -p "$PEAKS" \
  -n "$NONPEAKS" \
  -fl "$FOLD" \
  -b "${BIAS_THRESHOLD:-0.5}" \
  -o "$OUT"

date
ls -la "$OUT"/models 2>/dev/null || ls -la "$OUT"
echo
echo "NEXT: put it through the SAME footprint test the borrowed models passed, then compare."
echo "  CELLTYPE=$CT sbatch 03_bias_transfer_check.sh   # after adding it to the candidate glob"
echo "DONE_L2B_STEP5_OWNBIAS_$CT"
