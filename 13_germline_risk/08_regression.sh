#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=60G
#SBATCH -t 04:00:00
#SBATCH -J ldsc_h2
#SBATCH -o /path/to/project/sldsc/logs/h2_%j.out
exec 2>&1
# S-LDSC step 8: joint partitioned heritability for 12 traits against baselineLD v2.2.
set -euo pipefail
module --force purge
module load env/release/2025.1
module load Apptainer/1.4.2-GCCcore-14.2.0
B=/path/to/project/sldsc
G=$B/ref/GRCh38/GRCh38
TAG=$(cat "$B/WORKING_LDSC_TAG" 2>/dev/null || echo "1.0.1--pyhdfd78af_2")
IMG="$B/img/ldsc_${TAG//[:\/]/_}.sif"
RES=$B/results; mkdir -p "$RES"
FAILED=0

n=$(ls "$B"/ldscores/scarlet.*.l2.ldscore.gz 2>/dev/null | wc -l)
[ "$n" -eq 22 ] || { echo "expected 22 LD score files, found $n. Run 07 first." >&2; exit 1; }

# --overlap-annot READS THE .annot.gz FILES FROM THE --ref-ld-chr DIRECTORY, not from wherever
# stage 3 happened to write them. The first run of this script failed all 12 traits on
# "Could not open .../ldscores/scarlet.1.annot" because the annotations were in annot/ and the LD
# scores in ldscores/. The reference bundles keep baselineLD.1.annot.gz beside
# baselineLD.1.l2.ldscore.gz for exactly this reason. Symlink rather than copy: 22 files, ~2 GB.
for c in $(seq 1 22); do
  ln -sf "../annot/scarlet.${c}.annot.gz" "$B/ldscores/scarlet.${c}.annot.gz"
done
na=$(ls "$B"/ldscores/scarlet.*.annot.gz 2>/dev/null | wc -l)
[ "$na" -eq 22 ] || { echo "annot files are not beside the LD scores: found $na of 22" >&2; exit 1; }
echo "  22 chromosomes of LD scores, with their annotations alongside"

for f in "$B"/munged/*.sumstats.gz; do
  t=$(basename "$f" .sumstats.gz)
  echo; echo "=== $t ==="
  apptainer exec -B /project:/project "$IMG" ldsc.py \
    --h2 "$f" \
    --ref-ld-chr "$G/baselineLD_v2.2/baselineLD_v2.2/baselineLD.,$B/ldscores/scarlet." \
    --w-ld-chr "$G/weights/weights/weights.hm3_noMHC." \
    --frqfile-chr "$G/plink_files/plink_files/1000G.EUR.hg38." \
    --overlap-annot \
    --print-coefficients \
    --out "$RES/$t" || { echo "  FAILED: $t"; FAILED=$((FAILED+1)); continue; }
  grep -E "Total Observed scale h2|Lambda GC|Mean Chi" "$RES/$t.log" | sed 's/^/    /'
done

# A SWALLOWED FAILURE IS WORSE THAN A CRASH. The first run of this script exited 0 with every
# trait failed, because `|| continue` hid the error and the summary table printed empty headers.
[ "${FAILED:-0}" -eq 0 ] || { echo; echo "$FAILED of 12 traits FAILED. See the .log files in $RES." >&2; exit 1; }
nres=$(ls "$RES"/*.results 2>/dev/null | wc -l)
[ "$nres" -eq 12 ] || { echo "expected 12 .results files, found $nres" >&2; exit 1; }
echo; echo "  12 of 12 traits produced results"

echo; echo "=== the table that answers the question ==="
python3 - "$RES" "$B/annot/annot_names.txt" <<'PY'
import glob, os, sys
res, namef = sys.argv[1], sys.argv[2]
names = [l.strip() for l in open(namef)]
rows = {}
for f in sorted(glob.glob(f"{res}/*.results")):
    t = os.path.basename(f)[:-8]
    d = {}
    for ln in open(f).read().splitlines()[1:]:
        p = ln.split("\t")
        if p[0].rstrip("L2_0") in names or p[0] in names:
            d[p[0]] = (float(p[4]), float(p[5]), float(p[7]))   # enrich, se, coef z
    rows[t] = d
hdr = f"  {'trait':<46}" + "".join(f"{n[:13]:>15}" for n in names[:5])
print(hdr); print("  " + "-"*(46+15*5))
for t, d in sorted(rows.items()):
    line = f"  {t:<46}"
    for n in names[:5]:
        k = next((k for k in d if k.startswith(n)), None)
        line += f"{(f'{d[k][0]:.2f} z{d[k][2]:+.1f}' if k else 'NA'):>15}"
    print(line)
print("\n  full per-annotation results in", res)
print("  READ Coefficient_z-score, not Enrichment: it is the contribution OVER baselineLD v2.2.")
PY
