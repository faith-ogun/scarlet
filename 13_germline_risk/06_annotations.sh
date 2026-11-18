#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=120G
#SBATCH -t 04:00:00
#SBATCH -J ldsc_annot
#SBATCH -o /path/to/project/sldsc/logs/annot_%j.out
exec 2>&1
# S-LDSC step 6: build the 23 per-cell-type annotations and the union of all 627,812 peaks on GRCh38.
set -euo pipefail
module --force purge
module load env/release/2025.1
module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
A=/path/to/project/FERR/atlas_export
PLINK=$B/ref/GRCh38/GRCh38/plink_files/plink_files
BEDS=$B/annot_beds; ANN=$B/annot
mkdir -p "$BEDS" "$ANN"

for f in "$A/peak_activity_by_celltype_v3_CPM.tsv.gz" "$PLINK/1000G.EUR.hg38.22.bim"; do
  [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }
done

echo "=== 1. per-cell-type openness BEDs, by each cell type's own median ==="
python3 - "$A/peak_activity_by_celltype_v3_CPM.tsv.gz" "$BEDS" <<'PY'
import csv, gzip, sys, statistics
src, out = sys.argv[1], sys.argv[2]
with gzip.open(src, "rt") as fh:
    rdr = csv.reader(fh, delimiter="\t")
    cts = next(rdr)[1:]
    keys, M = [], []
    for row in rdr:
        keys.append(row[0]); M.append([float(x) for x in row[1:]])
print(f"  {len(keys):,} peaks x {len(cts)} cell types")
med = [statistics.median(col) for col in zip(*M)]
fh_all = open(f"{out}/UNION_all_peaks.bed", "w")
fhs = {c: open(f"{out}/{c}.bed", "w") for c in cts}
n = {c: 0 for c in cts}
for k, row in zip(keys, M):
    c_, se = k.split(":"); s, e = se.split("-")
    line = f"{c_}\t{int(s)-1}\t{e}\n"          # the keys are 1-based; BED is 0-based half-open
    fh_all.write(line)
    for i, c in enumerate(cts):
        if row[i] > med[i]:
            fhs[c].write(line); n[c] += 1
fh_all.close()
for f in fhs.values(): f.close()
print(f"  UNION_all_peaks.bed  {len(keys):,}")
for c in cts: print(f"    {c:<26} {n[c]:>8,}")
PY

echo
echo "=== 2. one thin-annot file per chromosome, all tracks as columns ==="
python3 - "$BEDS" "$PLINK" "$ANN" <<'PY'
import glob, gzip, os, sys
beds, plink, out = sys.argv[1], sys.argv[2], sys.argv[3]
names = ["UNION_all_peaks"] + sorted(
    os.path.basename(f)[:-4] for f in glob.glob(f"{beds}/*.bed")
    if os.path.basename(f) != "UNION_all_peaks.bed")
iv = {n: {} for n in names}
for n in names:
    for ln in open(f"{beds}/{n}.bed"):
        c, s, e = ln.split()
        iv[n].setdefault(c, []).append((int(s), int(e)))
    for c in iv[n]: iv[n][c].sort()
print(f"  {len(names)} annotations")
import bisect
for chrom in range(1, 23):
    bim = f"{plink}/1000G.EUR.hg38.{chrom}.bim"
    pos = [int(l.split("\t")[3]) for l in open(bim)]
    cols = []
    for n in names:
        lo = iv[n].get(f"chr{chrom}", [])
        starts = [a for a, _ in lo]; ends = [b for _, b in lo]
        # a SNP is in the annotation if it falls inside the last interval starting at or before it
        v = []
        for p in pos:
            j = bisect.bisect_right(starts, p-1) - 1
            v.append(1 if (j >= 0 and ends[j] >= p) else 0)
        cols.append(v)
    with gzip.open(f"{out}/scarlet.{chrom}.annot.gz", "wt") as fh:
        fh.write("\t".join(names) + "\n")
        for i in range(len(pos)):
            fh.write("\t".join(str(c[i]) for c in cols) + "\n")
    tot = [sum(c) for c in cols]
    print(f"    chr{chrom:<3} {len(pos):>8,} SNPs   union {tot[0]:>7,}   "
          f"min/max per cell type {min(tot[1:]):>6,} / {max(tot[1:]):>6,}")
open(f"{out}/annot_names.txt", "w").write("\n".join(names) + "\n")
PY
echo
echo "DONE. Next: sbatch 07_ldscores.sh"
