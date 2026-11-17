#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 04:00:00
#SBATCH -J ldsc_install
#SBATCH -o /path/to/project/sldsc/logs/install_%j.out
exec 2>&1
set -euo pipefail
#
# P105 infrastructure: stand up stratified LD score regression.
#
# WHY THIS IS A JOB AND NOT A ONE-LINER. Nothing of S-LDSC exists in this project: no software, no
# Baseline model, no LD scores, no HapMap3 list. All of it has to be fetched before the trait panel
# can be run, and `module` is undefined in a non-interactive ssh shell, so it goes through sbatch.
#
# THE HISTORICAL DOWNLOAD LOCATIONS ARE DEAD. Every canonical Alkes-group URL 404s as of
# 3 October 2026, checked from this cluster:
#     alkesgroup.broadinstitute.org/LDSCORE/{,GRCh37/}1000G_Phase3_baselineLD_v2.2_ldscores.tgz
#     storage.googleapis.com/broad-alkesgroup-public/LDSCORE/...
#     storage.googleapis.com/broad-alkesgroup-public/sumstats_formatted/w_hm3.snplist.bz2
# Every tutorial and most papers still cite those paths. The reference set is now on Zenodo as
# **10.5281/zenodo.10515792, "S-LDSC reference files"**, which is what this uses.
#
# GRCh38.tgz IS FETCHED DELIBERATELY. SCARLET's peaks are GRCh38 and the standard LDSC reference is
# GRCh37, which would otherwise force a liftover of the annotations. If that archive carries GRCh38
# LD scores and plink files, the liftover is avoidable. Checked after download, not assumed.
#
# SOFTWARE. `bulik/ldsc` is Python 2.7. Bioconda is tried first because it ships a working
# environment; the git clone is the fallback and is recorded either way so the provenance is clear.
module --force purge; module load env/release/2025.1; module load micromamba/1.5.7
export MAMBA_ROOT_PREFIX=/path/to/project/FERR/envs/mamba_root
B=/path/to/project/sldsc
mkdir -p "$B"/{logs,ref,src}
cd "$B"

echo "==== STEP 1: reference files from Zenodo 10.5281/zenodo.10515792 ===="
Z=https://zenodo.org/records/10515792/files
for F in 1000G_Phase3_baselineLD_v2.2_ldscores.tgz \
         1000G_Phase3_weights_hm3_no_MHC.tgz \
         1000G_Phase3_plinkfiles.tgz \
         1000G_Phase3_frq.tgz \
         hm3_no_MHC.list.txt \
         GRCh38.tgz ; do
  if [ -s "ref/$F" ]; then echo "  have   $F"; continue; fi
  echo "  fetch  $F"
  curl -sfL --retry 3 --max-time 3600 -o "ref/$F.part" "$Z/$F?download=1"
  mv "ref/$F.part" "ref/$F"
  echo "         $(du -h "ref/$F" | cut -f1)"
done

echo
echo "==== STEP 2: unpack ===="
cd ref
for F in *.tgz; do
  d="${F%.tgz}"
  [ -d "$d" ] || { mkdir -p "$d"; tar xzf "$F" -C "$d" --strip-components=0; echo "  unpacked $F"; }
done
cd "$B"

echo
echo "==== STEP 3: what GRCh38.tgz actually contains, since the build decision turns on it ===="
find ref/GRCh38 -maxdepth 2 | head -25
echo "  GRCh38 ldscore files: $(find ref/GRCh38 -name '*.l2.ldscore.gz' 2>/dev/null | wc -l)"
echo "  GRCh38 plink beds:    $(find ref/GRCh38 -name '*.bed' 2>/dev/null | wc -l)"

echo
echo "==== STEP 4: the software ===="
if [ ! -d src/ldsc ]; then
  git clone --depth 1 https://github.com/bulik/ldsc.git src/ldsc
fi
echo "  ldsc at $(cd src/ldsc && git rev-parse --short HEAD)"
head -3 src/ldsc/environment.yml 2>/dev/null || true

if [ ! -d envs/ldsc ]; then
  echo "  creating env from the repo's own environment.yml (python 2.7 pinned there)"
  micromamba create -y -p "$B/envs/ldsc" -f src/ldsc/environment.yml 2>&1 | tail -5 \
    || micromamba create -y -p "$B/envs/ldsc" -c conda-forge -c bioconda \
         python=2.7 numpy=1.16 scipy=1.2 pandas=0.25 bitarray=1.2 pybedtools nose 2>&1 | tail -5
fi
micromamba run -p "$B/envs/ldsc" python src/ldsc/ldsc.py -h 2>&1 | head -4
micromamba run -p "$B/envs/ldsc" python src/ldsc/munge_sumstats.py -h 2>&1 | head -4

echo
echo "==== STEP 5: footprint ===="
du -sh "$B"/ref "$B"/src "$B"/envs 2>/dev/null
echo "  files added: $(find "$B" -type f 2>/dev/null | wc -l)"
