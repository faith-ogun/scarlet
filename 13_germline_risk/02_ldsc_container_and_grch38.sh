#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 02:00:00
#SBATCH -J ldsc_container
#SBATCH -o /path/to/project/sldsc/logs/container_%j.out
exec 2>&1
# NOTE, and it cost a failed job (5285314, exit 141 = SIGPIPE). `set -euo pipefail` combined with
# `| head` aborts the script: head closes the pipe, the writer gets SIGPIPE, and pipefail
# Propagates the 141. Every `| head` below is therefore guarded with `|| true`.
set -euo pipefail
#
# P105 infrastructure, part 2. Finishes what 01_install_ldsc.sh could not.
#
# WHY THE CONDA ROUTE FAILED, recorded so nobody retries it. LDSC is Python 2.7 only: the upstream
# `environment.yml` pins it and bioconda's `ldsc 1.0.1` declares `python <3`. **Python 2.7 is no
# longer solvable from conda-forge or bioconda**, so both the repo environment and a hand-built
# fallback failed with "python 2.7** does not exist (perhaps a typo or a missing channel)".
#
# THE ROUTE THAT WORKS. Bioconda recipes are mirrored automatically as BioContainers, so a frozen
# image with Python 2.7 and every pinned dependency already exists:
#     quay.io/biocontainers/ldsc:1.0.1--py_0   (10 July 2024, 128 MB)
# MeluXina ships `Apptainer/1.4.2-GCCcore-14.2.0`. This is more reproducible than a hand-built
# environment, not less: the image is immutable and version-stamped.
#
# (The system `/usr/bin/python2` is 2.7.18 and a virtualenv plus legacy pip would also work. It is
# NOT used, because pinning numpy/scipy/pandas by hand against a 2026 system libc is exactly the
# kind of silent-version-drift the container removes.)
#
# ALSO FIXES THE GRCh38 UNPACK, which decides whether SCARLET's peaks need lifting. `GRCh38.tgz`
# from Zenodo 10.5281/zenodo.10515792 contains NESTED tarballs, so the first unpack left four
# unopened archives and reported zero ldscore files. If GRCh38 baselineLD, plink files and weights
# are all in there, **the GRCh38 peaks can be used as they are and no liftover is needed.**
module --force purge
module load env/release/2025.1
module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
mkdir -p "$B"/{img,logs}
cd "$B"
export APPTAINER_CACHEDIR="$B/.apptainer_cache"

echo "==== STEP 1: pull the LDSC container ===="
apptainer --version
IMG="$B/img/ldsc_1.0.1.sif"
if [ -s "$IMG" ]; then
  echo "  have $IMG"
else
  apptainer pull "$IMG" docker://quay.io/biocontainers/ldsc:1.0.1--py_0
fi
ls -lh "$IMG"

echo
echo "==== STEP 2: does it actually run? ===="
apptainer exec "$IMG" python --version 2>&1 | head -1 || true
apptainer exec "$IMG" ldsc.py -h 2>&1 | head -6 || true
echo "  ---"
apptainer exec "$IMG" munge_sumstats.py -h 2>&1 | head -6 || true

echo
echo "==== STEP 3: unpack the nested GRCh38 archives ===="
cd "$B/ref/GRCh38/GRCh38"
ls -lh
for F in *.tgz; do
  d="${F%.tgz}"
  if [ -d "$d" ]; then echo "  have $d"; else
    mkdir -p "$d" && tar xzf "$F" -C "$d" && echo "  unpacked $F"
  fi
done

echo
echo "==== STEP 4: THE BUILD DECISION ===="
cd "$B/ref"
for g in GRCh37 GRCh38; do
  if [ "$g" = GRCh37 ]; then root="$B/ref"; else root="$B/ref/GRCh38/GRCh38"; fi
  echo "  $g:"
  echo "    baselineLD ldscore files : $(find $root -path '*baselineLD*' -name '*.l2.ldscore.gz' 2>/dev/null | wc -l)"
  echo "    regression weight files  : $(find $root -path '*weight*' -name '*.l2.ldscore.gz' 2>/dev/null | wc -l)"
  echo "    plink .bim files         : $(find $root -name '*.bim' 2>/dev/null | wc -l)"
done
echo
echo "  If GRCh38 shows 22 baselineLD and 22 weight files plus plink .bim files, the annotations"
echo "  can stay on GRCh38 and SCARLET's peaks do NOT need lifting to GRCh37."

echo
echo "==== STEP 5: footprint ===="
du -sh "$B"/ref "$B"/img "$B"/src 2>/dev/null
echo "  files under $B: $(find "$B" -type f | wc -l)"
