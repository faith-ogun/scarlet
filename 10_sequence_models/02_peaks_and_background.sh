#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --mem=180G
#SBATCH -t 12:00:00
#SBATCH -J l2b_peaks
#SBATCH -o /path/to/project/layer2b/logs/02_peaks_%j.out
#SBATCH -e /path/to/project/layer2b/logs/02_peaks_%j.err
exec 2>&1
set -euo pipefail

# Layer 2b step 2: sort, call peaks on THIS cell type, and build the GC-matched background.
#
#   CELLTYPE=Luminal sbatch 02_peaks_and_background.sh
#
# PER-CELL-TYPE PEAKS, DECIDED 17 SEPTEMBER. ChromBPNet wants peaks called on the cell type it is
# About to model, and its own preprocessing page prescribes relaxed MACS2 at p <= 0.01 followed by
# blacklist removal. The alternative was to reuse the atlas's 627,812 fixed-width consensus peaks,
# preference over commensurability, so that is what this does. The atlas set is not touched.
#
# SORTING, AND WHY IT IS A SEPARATE CONCERN. Step 1 wrote one sample at a time, so the file is
# sorted within a sample and not across the 75 of them: 2,108 out-of-order rows in the first
# 400,000. MACS2 tolerates that; bedtools genomecov and the bigwig conversion do not. So it is
# sorted once, here, and the unsorted copy is replaced rather than kept, because the filesystem is
# at 97%.

module --force purge
module load env/release/2025.1
module load micromamba/1.5.7
export MAMBA_ROOT_PREFIX=/path/to/project/FERR/envs/mamba_root
eval "$(micromamba shell hook --shell bash)"
micromamba activate /path/to/project/layer2b/envs/chrombpnet

F=/path/to/project
L2B=$F/layer2b
CT=${CELLTYPE:-Luminal}
W=$L2B/work/$CT
FRAG=$W/${CT}_fragments.tsv.gz
REF=$L2B/ref
# PER-JOB SCRATCH, and this is not a style preference. Until 22 Sept every job shared
# $L2B/work/_tmp and line 172 ran `rm -rf $TMPDIR/sort*`, so the first job to finish deleted the
# sort spill files of every job still running. Submitting 21 cell types at once killed the three
# largest (Basal_like_EMT, Normal_Epithelium_Mixed, Stromal_CAF) at 12:41:52, within one second of
# each other, with "sort: open failed ... No such file or directory". Nothing was wrong with the
# data. Same fix as cnv_normal_array.sbatch: own directory, trap on exit.
export TMPDIR=$L2B/work/_tmp/job_${SLURM_JOB_ID:-$$}; mkdir -p $TMPDIR
trap 'rm -rf "$TMPDIR"' EXIT
export MAMBA_NO_BANNER=1

echo "################ Layer 2b step 2: $CT ################"
date; echo "node=$(hostname)"
echo "disk before:"; df -h /path/to/project_root | tail -1
[ -s "$FRAG" ] || { echo "no fragment file at $FRAG; run step 1 first"; exit 1; }
echo "fragments in: $(du -h $FRAG | cut -f1)"
echo

########################################################################
echo "==== 0. tools ===="
########################################################################
# A corrupted bioconda solv file killed job 5218958 nine seconds in: micromamba failed, and
# pipefail turned that into an immediate exit. So the cache is cleared first, the install is not
# allowed to abort the script, and pip is the fallback. Neither path is allowed to be silent:
# the verification below exits if no caller ended up on PATH.
if ! command -v macs2 >/dev/null && ! command -v macs3 >/dev/null; then
  echo "  no peak caller present"
  micromamba clean --index-cache -y >/dev/null 2>&1 || true
  set +e
  micromamba install -y -p $L2B/envs/chrombpnet -c conda-forge -c bioconda macs2 >$TMPDIR/macs_install.log 2>&1
  rc=$?
  set -e
  echo "  micromamba install exit $rc"; tail -3 $TMPDIR/macs_install.log || true
  if ! command -v macs2 >/dev/null && ! command -v macs3 >/dev/null; then
    echo "  falling back to pip MACS3"
    set +e; pip install --no-cache-dir MACS3 >$TMPDIR/macs_pip.log 2>&1; rc=$?; set -e
    echo "  pip exit $rc"; tail -3 $TMPDIR/macs_pip.log || true
  fi
fi
PEAKCALL=$(command -v macs2 || command -v macs3 || true)
if [ -z "$PEAKCALL" ]; then
  echo "  NO PEAK CALLER AVAILABLE after both routes. Nothing below can run."
  echo "  Install it on the login node, then resubmit; the sort and the peaks are both guarded"
  echo "  so a rerun costs only what it has not already done."
  exit 1
fi
echo "  peak caller   $PEAKCALL"
for x in bedtools sort awk; do printf "  %-13s %s\n" $x "$(command -v $x || echo MISSING)"; done
command -v bedtools >/dev/null || { echo "bedtools is required"; exit 1; }
echo

########################################################################
echo "==== 1. the ENCODE hg38 blacklist ===="
########################################################################
# ChromBPNet excludes blacklisted regions from peaks AND from the background. This is the ENCODE
# exclusion list, which is not the same object as the atlas's own recurrent-loci blacklist and
# must not be substituted for it.
BL=$REF/hg38.blacklist.bed
if [ -s "$BL" ]; then
  echo "  already here, $(wc -l < $BL) regions"
else
  curl -sL -o $BL.gz https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz \
    && gunzip -f $BL.gz && echo "  fetched, $(wc -l < $BL) regions"
fi
echo

########################################################################
echo "==== 2. coordinate sort ===="
########################################################################
SORTED=$W/${CT}_fragments.sorted.tsv.gz
# ATOMIC RENAME, added 22 Sept after this cache shipped a wrong answer.
# The guard used to be `[ -s "$SORTED" ]`, existence and non-empty. When the 22 Sept scratch race
# killed three sorts mid-write, each left a 4 KB file behind. An empty gzip stream is VALID, so
# even `gzip -t` passes it. The resubmit then said "exists, reusing", fed 0 rows to MACS2 and
# called 0 peaks without erroring. Had the file been truncated rather than empty it would have
# shipped a silently WRONG peak set. So: sort to a .partial name and rename only on success, so a
# killed job can never leave something the next run will reuse. The row check is belt and braces.
# NEVER write `zcat f | head -1 | grep -q .` under `set -o pipefail`. head closes the pipe, zcat
# takes SIGPIPE, the pipeline returns 141 and the test reads as FALSE on a perfectly good file.
# That guard threw away three sorts of 1 to 2.5 hours each on 22 Sept. Command substitution does
# not propagate the pipeline status, so `[ -n "$(...)" ]` is the safe form.
firstline(){ [ -s "$1" ] && [ -n "$(zcat "$1" 2>/dev/null | head -1)" ]; }
# A .partial left by an earlier run is finished data whose guard failed, or a truncated write.
# Test it: if it reads, promote it rather than spending the hours again.
if [ ! -s "$SORTED" ] && firstline "$SORTED.partial"; then
  echo "  recovering $SORTED.partial from an earlier run"
  mv -f "$SORTED.partial" "$SORTED"
fi
if firstline "$SORTED"; then
  echo "  $SORTED exists and is non-empty, reusing"
else
  rm -f "$SORTED" "$SORTED.partial"
  date
  zcat $FRAG | sort -k1,1 -k2,2n -S 120G --parallel=32 -T $TMPDIR --compress-program=gzip \
    | gzip -1 > "$SORTED.partial"
  firstline "$SORTED.partial" || { echo "  SORT PRODUCED NO ROWS, stopping"; exit 1; }
  mv -f "$SORTED.partial" "$SORTED"
  date
  echo "  sorted, $(du -h $SORTED | cut -f1)"
  # keep exactly one copy: the filesystem is at 98%
  rm -f $FRAG && echo "  unsorted copy removed"
fi
echo "  rows: $(zcat $SORTED | wc -l)"
echo

########################################################################
echo "==== 3. peaks on this cell type ===="
########################################################################
# --nomodel with a Tn5 shift is the standard ATAC invocation; -p 0.01 is the relaxed threshold the
# ChromBPNet preprocessing page asks for, because the model wants generous regions rather than a
# conservative call set.
date
$PEAKCALL callpeak -t <(zcat $SORTED) -f BED -n $CT --outdir $W/macs2 \
  -g hs -p 0.01 --nomodel --shift -75 --extsize 150 --keep-dup all --call-summits 2>&1 | tail -8
date
RAW=$W/macs2/${CT}_peaks.narrowPeak
echo "  raw peaks: $(wc -l < $RAW)"
echo

########################################################################
echo "==== 4. blacklist removal and summit centring ===="
########################################################################
# ChromBPNet reads a 10-column narrowPeak whose 10th column is the summit offset, and it builds its
# training window around start+offset. MACS2 --call-summits already writes that offset, so the
# columns are kept as they are and only blacklisted regions are dropped.
FINAL=$W/${CT}_peaks.narrowPeak
bedtools intersect -v -a $RAW -b $BL > $FINAL
echo "  after blacklist: $(wc -l < $FINAL)  (dropped $(( $(wc -l < $RAW) - $(wc -l < $FINAL) )))"
echo "  head:"; head -2 $FINAL
echo

########################################################################
echo "==== 5. GC-matched background ===="
########################################################################
# the Zenodo zip unpacks a nested folds/folds/, so search rather than assume a depth
FOLD=$(find $REF/folds -name "fold_0.json" 2>/dev/null | head -1 || true)
if [ -z "$FOLD" ]; then
  echo "  no fold_0.json under $REF/folds; listing what is there:"; find $REF/folds 2>/dev/null | head
  echo "  cannot build the background without a fold definition"; exit 1
fi
echo "  fold: $FOLD"
# `chrombpnet prep nonpeaks` calls os.makedirs(..._auxiliary/, exist_ok=False) and dies with
# FileExistsError if the directory is already there. Any earlier run that reached this step and
# failed leaves one behind holding a partial genomewide_gc.bed, so the NEXT run cannot start.
# That cost three jobs on 22 Sept after they had already called peaks successfully. Clear it.
AUX="$W/${CT}_auxiliary"   # must match the -o argument to prep nonpeaks below
[ -d "$AUX" ] && { echo "  clearing stale $AUX"; rm -rf "$AUX"; }
date
chrombpnet prep nonpeaks -g $REF/hg38.fa -p $FINAL -c $REF/hg38.chrom.sizes \
  -fl $FOLD -br $BL -o $W/${CT} 2>&1 | tail -6
date
NEG=$(ls $W/${CT}*negatives.bed 2>/dev/null | head -1 || true)
[ -n "$NEG" ] && echo "  background: $(wc -l < $NEG) regions in $(basename $NEG)" || echo "  NO BACKGROUND FILE PRODUCED"
echo

echo "==== ready for step 3 ===="
for p in "$SORTED" "$FINAL" "$NEG" "$REF/hg38.fa" "$REF/hg38.chrom.sizes" "$FOLD"; do
  [ -n "$p" ] && [ -e "$p" ] && echo "  ok      $p" || echo "  MISSING $p"
done
echo
echo "disk after:"; df -h /path/to/project_root | tail -1
# the EXIT trap removes this job's own scratch; never glob across other jobs' files
date
echo "DONE_L2B_STEP2_$CT"
