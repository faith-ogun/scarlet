#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=60G
#SBATCH -t 02:00:00
#SBATCH -J cts_split
#SBATCH -o /path/to/project/sldsc/logs/cts_split_%j.out
exec 2>&1
# S-LDSC step 9: split the annotations into one file per cell type for --h2-cts.
set -euo pipefail
module --force purge; module load env/release/2025.1; module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
OUT=$B/annot_cts; mkdir -p "$OUT"

python3 - "$B/annot" "$OUT" <<'PY'
import gzip, os, sys
src, out = sys.argv[1], sys.argv[2]
names = [l.strip() for l in open(f"{src}/annot_names.txt")]
print(f"  {len(names)} annotations to split")
for chrom in range(1, 23):
    with gzip.open(f"{src}/scarlet.{chrom}.annot.gz", "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        cols = [[] for _ in hdr]
        for ln in fh:
            for i, v in enumerate(ln.rstrip("\n").split("\t")):
                cols[i].append(v)
    for i, n in enumerate(hdr):
        d = f"{out}/{n}"; os.makedirs(d, exist_ok=True)
        with gzip.open(f"{d}/{n}.{chrom}.annot.gz", "wt") as fh:
            fh.write(n + "\n")
            fh.write("\n".join(cols[i]) + "\n")
    print(f"    chr{chrom:<3} {len(cols[0]):>8,} SNPs -> {len(hdr)} files")
open(f"{out}/names.txt", "w").write("\n".join(names) + "\n")
PY
echo "DONE. Next: sbatch 10_cts_ldscores.sh"
