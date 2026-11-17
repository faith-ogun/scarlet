#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p gpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --gres=gpu:1
#SBATCH --mem=220G          # 120G for the job + ~62G of node-local tmpfs scratch + margin
#SBATCH -t 20:00:00
#SBATCH -J l2b_train
#SBATCH -o /path/to/project/layer2b/logs/04_train_%j.out
#SBATCH -e /path/to/project/layer2b/logs/04_train_%j.err
exec 2>&1
set -euo pipefail

# Layer 2b step 4: train ChromBPNet on one cell type with ONE named bias model.
#
#   CELLTYPE=Luminal BIAS=k562      sbatch 04_train_chrombpnet.sh
#   CELLTYPE=Luminal BIAS=fibroblast sbatch 04_train_chrombpnet.sh
#   CELLTYPE=Luminal BIAS=own        sbatch 04_train_chrombpnet.sh   # after 05 finishes
#
# RUN IT TWICE, ON PURPOSE. Step 3 said both pre-trained bias models pass the negative control, and
# Picked K562 on the headline Tn5/TF ratio (22.6x against 19.2x). But that ratio is driven by K562's
# STRONGER Tn5 response, and on the three transcription factors that actually matter here the
# fibroblast model is the cleaner one:
#
#                     FOXA1   GATA3   ESR1    TP63    CTCF
#   K562 (ENCSR868FGK) 0.84    2.10    3.12    1.85    4.19
#   scATAC fibroblast  0.87    1.10    2.60    2.04    3.28
#
# GATA3 is the number to watch. K562 is an erythroleukaemia line driven by GATA1, GATA1 and GATA3
# share the WGATAR core, and GATA3 is one of the three master luminal factors in this atlas. So a
# K562 bias model plausibly carries GATA grammar that would be subtracted from real GATA3 signal.
# Rather than argue about it, train both and compare what TF-MoDISco returns. That is hours of
# comparison against a question that would otherwise sit unresolved under every downstream result.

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
BIAS=${BIAS:-k562}
W=$L2B/work/$CT
REF=$L2B/ref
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

case "$BIAS" in
  k562)       BM=$(ls $REF/bias_models/*/ATAC/ENCSR868FGK_bias_fold_0.h5 | head -1) ;;
  fibroblast) BM=$(ls $REF/bias_models/*/ATAC/scATAC_dermal_fibroblast.h5 | head -1) ;;
  own)        BM=$L2B/work/$CT/bias_own/models/bias.h5 ;;
  # own12 is the one to use. `own` points at the threshold-0.5 build, which for Luminal gave a
  # counts pearsonr in peaks of -0.447, nearly the -0.5 hard fail; threshold 1.2 gave +0.121 and is
  # what the released Luminal arm, chrombpnet_own12, was trained on. Every per-cell-type bias job
  # from 24 September writes bias_own_thr12, so this is the case they need and `own` would either
  # miss the file or silently pick a worse model.
  own12)      BM=$L2B/work/$CT/bias_own_thr12/models/bias.h5 ;;
  # own10 exists because bias_threshold_factor is chosen PER CELL TYPE by a fixed rule:
  # the counts pearsonr in peaks closest to zero. 1.2 wins for Luminal at +0.121; seven
  # cell types came out between +0.305 and +0.456 at 1.2 and are swept at 1.0 as well.
  own10)      BM=$L2B/work/$CT/bias_own_thr10/models/bias.h5 ;;
  own8)       BM=$L2B/work/$CT/bias_own_thr08/models/bias.h5 ;;
  own14)      BM=$L2B/work/$CT/bias_own_thr14/models/bias.h5 ;;
  own16)      BM=$L2B/work/$CT/bias_own_thr16/models/bias.h5 ;;
  *) echo "BIAS must be k562, fibroblast, own, own8, own10, own12, own14 or own16; got '$BIAS'"; exit 1 ;;
esac

OUT=$W/chrombpnet_$BIAS
FRAG=$W/${CT}_fragments.sorted.tsv.gz
PEAKS=$W/${CT}_peaks.narrowPeak
NONPEAKS=$(ls $W/${CT}*negatives.bed 2>/dev/null | head -1 || true)
FOLD=$(find $REF/folds -name "fold_0.json" | head -1)

echo "################ Layer 2b step 4: $CT, bias=$BIAS ################"
date; echo "node=$(hostname)"; nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
for p in "$BM" "$FRAG" "$PEAKS" "$NONPEAKS" "$FOLD" "$REF/hg38.fa"; do
  [ -n "$p" ] && [ -s "$p" ] || { echo "MISSING: '$p'"; exit 1; }
done
echo "  bias model $BM"
echo "  peaks      $(wc -l < $PEAKS)"
echo "  nonpeaks   $(wc -l < $NONPEAKS)"
echo "  output     $OUT"
echo
# Not overwritten if a previous attempt got partway: chrombpnet resumes badly into a dirty dir.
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


chrombpnet pipeline \
  -ifrag "$FRAG" \
  -d ATAC \
  -g $REF/hg38.fa \
  -c $REF/hg38.chrom.sizes \
  -p "$PEAKS" \
  -n "$NONPEAKS" \
  -fl "$FOLD" \
  -b "$BM" \
  -o "$OUT"

date
echo "outputs:"; ls -la "$OUT" | head -20
echo "DONE_L2B_STEP4_${CT}_${BIAS}"
