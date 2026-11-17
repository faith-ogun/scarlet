#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 04:00:00
#SBATCH -J l2b_setup
#SBATCH -o /path/to/project/layer2b/logs/00_setup_%j.out
#SBATCH -e /path/to/project/layer2b/logs/00_setup_%j.err
exec 2>&1
set -euo pipefail

# LAYER 2b STEP 0: environment and inputs.
#
# CPU partition on purpose. This step installs and downloads; nothing here needs a GPU, and
# Holding a GPU node for an hour of pip and wget would be waste. Step 0b checks the GPU
# separately, briefly, on the gpu partition.
#
# WHAT IT LEAVES BEHIND
#   envs/chrombpnet      micromamba env, python 3.8, chrombpnet + samtools/bedtools/meme
#   ref/hg38.fa(.fai)    the reference ChromBPNet needs and the cluster does not have
#   ref/hg38.chrom.sizes copied from the FERR reference so both projects use one file
#   ref/bias/            candidate pre-trained ATAC bias models from Zenodo 7443683
#
# WHY A PRE-TRAINED BIAS MODEL IS FETCHED RATHER THAN TRAINED. The ChromBPNet wiki states bias
# models transfer across experiments done under similar settings. That is a claim to CHECK, not to
# assume, and step 5 does the checking: the model must have learned Tn5 bias and NOT
# transcription-factor motifs, and GC composition must match between peaks and non-peaks. If it
# fails that check we train our own. Fetching it now costs minutes and decides whether step 5 is
# two days or eight.

module --force purge
module load env/release/2025.1
module load micromamba/1.5.7

F=/path/to/project
L2B=$F/layer2b
export MAMBA_ROOT_PREFIX=$F/FERR/envs/mamba_root
eval "$(micromamba shell hook --shell bash)"

mkdir -p $L2B/{envs,ref,logs,work,scripts}
mkdir -p $L2B/ref/bias

echo "################ Layer 2b step 0: setup ################"
date; echo "node=$(hostname)"
echo "disk before:"; df -h /path/to/project_root | tail -1
echo

########################################################################
echo "==== 1. micromamba environment ===="
########################################################################
ENV=$L2B/envs/chrombpnet
if [ -d "$ENV" ]; then
  echo "  $ENV exists, reusing"
else
  micromamba create -y -p $ENV -c conda-forge -c bioconda \
    python=3.8 samtools bedtools ucsc-bedgraphtobigwig pybigwig meme
  echo "  base env created"
fi
micromamba activate $ENV
python -V
pip install --no-cache-dir chrombpnet 2>&1 | tail -3
echo

echo "  what landed:"
python - <<'PYEOF'
import importlib, subprocess, shutil
for m in ("chrombpnet", "tensorflow", "numpy", "pandas", "pyBigWig", "deepdish"):
    try:
        mod = importlib.import_module(m)
        print(f"    {m:<14} {getattr(mod, '__version__', 'ok')}")
    except Exception as e:
        print(f"    {m:<14} NOT IMPORTABLE  {type(e).__name__}")
for exe in ("chrombpnet", "samtools", "bedtools", "bedGraphToBigWig"):
    print(f"    {exe:<14} {shutil.which(exe) or 'NOT ON PATH'}")
PYEOF
echo

########################################################################
echo "==== 2. reference genome ===="
########################################################################
cd $L2B/ref
if [ -s hg38.fa ]; then
  echo "  hg38.fa exists, $(du -h hg38.fa | cut -f1)"
else
  echo "  downloading hg38 from UCSC"
  wget -q --show-progress -O hg38.fa.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
  gunzip hg38.fa.gz
  echo "  unzipped, $(du -h hg38.fa | cut -f1)"
fi
[ -s hg38.fa.fai ] || samtools faidx hg38.fa
echo "  contigs indexed: $(wc -l < hg38.fa.fai)"

# One chrom.sizes for both projects rather than two that can drift apart.
if [ ! -s hg38.chrom.sizes ]; then
  cp $F/FERR/ref/hg38_main.chrom.sizes hg38.chrom.sizes
  echo "  chrom.sizes copied from FERR/ref (the main contigs only)"
fi
echo "  chromosomes in chrom.sizes: $(wc -l < hg38.chrom.sizes)"
echo "  NOTE the atlas uses chr-prefixed names; hg38.fa from UCSC does too, so no prefix"
echo "  translation is needed here. The Yost .hic files are the Ensembl-style exception."
echo

########################################################################
echo "==== 3. candidate pre-trained ATAC bias model ===="
########################################################################
cd $L2B/ref/bias
if ls *.h5 >/dev/null 2>&1; then
  echo "  bias model already present:"; ls -la *.h5
else
  echo "  fetching the Zenodo 7443683 record listing"
  curl -sL "https://zenodo.org/api/records/7443683" -o record.json || true
  if [ -s record.json ]; then
    python - <<'PYEOF'
import json, sys
try:
    r = json.load(open("record.json"))
except Exception as e:
    sys.exit(f"  could not parse the record: {e}")
fs = r.get("files", [])
print(f"  {len(fs)} files in the record")
for f in fs[:40]:
    k = f.get("key", "?")
    mb = f.get("size", 0) / 1e6
    print(f"    {mb:>9.1f} MB  {k}")
with open("filelist.txt", "w") as out:
    for f in fs:
        out.write(f"{f.get('key','')}\t{f.get('links',{}).get('self','')}\n")
PYEOF
    echo
    echo "  file list written to filelist.txt. ATAC bias models are downloaded in step 0b once"
    echo "  the right one is identified by name; this step does not guess which to take."
  else
    echo "  could not reach Zenodo from the compute node. Fetch on the login node instead."
  fi
fi
echo

echo "==== what step 1 will need, checked now rather than discovered later ===="
for p in "$L2B/ref/hg38.fa" "$L2B/ref/hg38.fa.fai" "$L2B/ref/hg38.chrom.sizes" \
         "$F/scarlet/build/SCARLET_Atlas_full/ArrowFiles"; do
  [ -e "$p" ] && echo "  ok      $p" || echo "  MISSING $p"
done
echo
echo "disk after:"; df -h /path/to/project_root | tail -1
date
echo "DONE_L2B_SETUP"
