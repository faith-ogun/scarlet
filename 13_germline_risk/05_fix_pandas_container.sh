#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1 -c 8 --mem=48G -t 02:00:00
#SBATCH -J ldsc_pandas
#SBATCH -o /path/to/project/sldsc/logs/pandas_%j.out
exec 2>&1
set -euo pipefail
#
# P105: the munge failure is a PANDAS VERSION problem, not a data problem.
#
# All twelve traits failed identically inside LDSC's own code with
#   KeyError: None of [Int64Index([-2, -2, -2, ...], length=1189841)] are in the [index]
# Raised from pandas/core/indexing.py::_validate_read_indexer. LDSC 1.0.1 calls `.loc[]` with an
# indexer that contains -1 (not found) and -2 (non-unique) sentinels. Pandas 0.20 tolerated that
# and fell back to positional indexing; pandas 0.21 and later raise. LDSC's own environment.yml
# pins `pandas==0.20`, and the 2024 BioContainer build ships something newer.
#
# The merge-alleles file was ruled out first: 1,189,841 SNPs, no duplicate rsIDs, exactly three
# tab-separated fields, no empty or multi-character alleles, and LDSC reads it with
# delim_whitespace=True so tabs are fine. The sumstats were ruled out too: the ER-positive file has
# 9,560,551 rows and 9,560,551 distinct rsIDs, zero duplicates, and still fails.
#
# So: try the 2021 BioContainer builds, which predate the pandas bump.
module --force purge; module load env/release/2025.1; module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
export APPTAINER_CACHEDIR="$B/.apptainer_cache"
mkdir -p "$B/img"

echo "==== pandas version in each candidate image ===="
for TAG in 1.0.1--py_0 1.0.1--pyhdfd78af_2 1.0.1--pyhdfd78af_1; do
  SIF="$B/img/ldsc_${TAG//[:\/]/_}.sif"
  [ -s "$SIF" ] || apptainer pull "$SIF" "docker://quay.io/biocontainers/ldsc:${TAG}" >/dev/null 2>&1 || {
    echo "  $TAG : pull failed"; continue; }
  V=$(apptainer exec "$SIF" python -c "import pandas,numpy,scipy;print(pandas.__version__, numpy.__version__, scipy.__version__)" 2>/dev/null || echo "?")
  echo "  $TAG : pandas/numpy/scipy = $V"
done

echo
echo "==== smoke test: one trait through each image that has pandas 0.20.x ===="
SRC="$B/munge_ready/E_bmi_GCST002783.tsv.gz"
HM3="$B/ref/w_hm3_grch38.snplist"
mkdir -p "$B/smoke"
for TAG in 1.0.1--pyhdfd78af_2 1.0.1--pyhdfd78af_1 1.0.1--py_0; do
  SIF="$B/img/ldsc_${TAG//[:\/]/_}.sif"
  [ -s "$SIF" ] || continue
  V=$(apptainer exec "$SIF" python -c "import pandas;print(pandas.__version__)" 2>/dev/null || echo "?")
  echo "--- $TAG (pandas $V)"
  rm -f "$B/smoke/bmi_$TAG"*
  if apptainer exec -B "$B":"$B" "$SIF" munge_sumstats.py \
       --sumstats "$SRC" --merge-alleles "$HM3" --out "$B/smoke/bmi_$TAG" \
       --N 238944 --chunksize 500000 >"$B/smoke/log_$TAG.txt" 2>&1; then
    n=$(( $(gzip -dc "$B/smoke/bmi_$TAG.sumstats.gz" | wc -l) - 1 ))
    echo "    SUCCESS: $n SNPs"
    echo "$TAG" > "$B/WORKING_LDSC_TAG"
    break
  else
    echo "    FAILED: $(grep -m1 -E 'Error|error|KeyError' "$B/smoke/log_$TAG.txt" | cut -c1-110)"
  fi
done

echo
if [ -s "$B/WORKING_LDSC_TAG" ]; then
  echo "  WORKING IMAGE: $(cat "$B/WORKING_LDSC_TAG")"
  echo "  Recorded at $B/WORKING_LDSC_TAG for the munge job to read."
else
  echo "  NO IMAGE WORKED. The next option is to build an env from LDSC's own environment.yml"
  echo "  with pip (pandas==0.20 is on PyPI for py2.7), since conda can no longer solve python 2.7."
fi
