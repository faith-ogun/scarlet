#!/bin/bash -l
#SBATCH --job-name=sundaram_holdout_dl
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=cpu
#SBATCH --qos=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=20:00:00
#SBATCH --output=/path/to/project/scarlet/hpc/holdout_sundaram/logs/dl_%j.out
#SBATCH --error=/path/to/project/scarlet/hpc/holdout_sundaram/logs/dl_%j.err

# Stage the Sundaram / Granja et al. Science 2024 TCGA scATAC BRCA fragments.
# DOI 10.1126/science.adk9217
# GDC publication page: https://gdc.cancer.gov/about-data/publications/TCGA-ATAC-Seq-2024
# STAGING ONLY. No ArchR, no Arrow files, no QC.

set -uo pipefail

BASE=/path/to/project/scarlet/build/holdout_sundaram_tcga
RAW=$BASE/raw
FRAG=$RAW/fragments
PARTS=$RAW/.parts
PROV=$RAW/provenance

export URL="https://api.gdc.cancer.gov/data/a7765b5f-a606-4657-94ed-4c2a85bf3f39"
export TOTAL=143610689268
export EXPECTED_MD5=996814dcc63c6a99ddd2000754866302
export CHUNK=2147483648          # 2 GiB
export PARTS
ARCHIVE=$RAW/Cancer_scATACseq_data.tar.gz

mkdir -p "$RAW" "$FRAG" "$PARTS" "$PROV"

say() { echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] $*"; }

say "host=$(hostname) job=${SLURM_JOB_ID:-none}"
say "target=$ARCHIVE total=$TOTAL bytes"

# ---------------------------------------------------------------- 0. reachability
say "STEP 0: outbound connectivity check from compute node"
if ! curl -sS --max-time 90 -o /dev/null -r 0-1023 -w 'http=%{http_code}\n' "$URL"; then
    say "FATAL: compute node cannot reach api.gdc.cancer.gov"
    exit 2
fi
say "STEP 0 ok"

# ---------------------------------------------------------------- 1. download
NCHUNK=$(( (TOTAL + CHUNK - 1) / CHUNK ))
say "STEP 1: downloading in $NCHUNK chunks of $CHUNK bytes, 8 parallel streams"

dl_chunk() {
    local i=$1
    local st=$(( i * CHUNK ))
    local en=$(( st + CHUNK - 1 ))
    [ "$en" -ge "$TOTAL" ] && en=$(( TOTAL - 1 ))
    local want=$(( en - st + 1 ))
    local f
    f="$PARTS/part.$(printf '%04d' "$i")"
    local a have
    for a in 1 2 3 4 5 6; do
        have=$(stat -c %s "$f" 2>/dev/null || echo 0)
        [ "$have" -eq "$want" ] && return 0
        curl -sS --fail --max-time 5400 --retry 3 --retry-delay 20 \
             --speed-limit 51200 --speed-time 180 \
             -r "${st}-${en}" "$URL" -o "$f"
        sleep 5
    done
    have=$(stat -c %s "$f" 2>/dev/null || echo 0)
    [ "$have" -eq "$want" ]
}
export -f dl_chunk

if [ ! -s "$ARCHIVE" ] || [ "$(stat -c %s "$ARCHIVE" 2>/dev/null || echo 0)" -ne "$TOTAL" ]; then
    seq 0 $(( NCHUNK - 1 )) | xargs -P 8 -I{} bash -c 'dl_chunk {} || echo "CHUNKFAIL {}"'

    # verify every part before assembling
    missing=0
    for i in $(seq 0 $(( NCHUNK - 1 ))); do
        st=$(( i * CHUNK )); en=$(( st + CHUNK - 1 ))
        [ "$en" -ge "$TOTAL" ] && en=$(( TOTAL - 1 ))
        want=$(( en - st + 1 ))
        f="$PARTS/part.$(printf '%04d' "$i")"
        have=$(stat -c %s "$f" 2>/dev/null || echo 0)
        if [ "$have" -ne "$want" ]; then
            say "  part $i incomplete: have=$have want=$want"
            missing=$(( missing + 1 ))
        fi
    done
    if [ "$missing" -gt 0 ]; then
        say "FATAL: $missing chunks incomplete. Parts kept in $PARTS - resubmit to resume."
        exit 3
    fi

    say "STEP 1b: assembling $NCHUNK parts into archive"
    cat "$PARTS"/part.???? > "$ARCHIVE" || { say "FATAL: assembly failed"; exit 4; }
fi

ASZ=$(stat -c %s "$ARCHIVE")
say "STEP 1 done: archive=$ASZ bytes (expected $TOTAL)"
[ "$ASZ" -eq "$TOTAL" ] || { say "FATAL: size mismatch"; exit 5; }

# ---------------------------------------------------------------- 2. checksum
say "STEP 2: md5 verification against GDC published checksum"
GOT_MD5=$(md5sum "$ARCHIVE" | awk '{print $1}')
say "  published=$EXPECTED_MD5"
say "  computed =$GOT_MD5"
if [ "$GOT_MD5" != "$EXPECTED_MD5" ]; then
    say "FATAL: md5 mismatch - archive corrupt, NOT extracting"
    exit 6
fi
say "STEP 2 ok: md5 MATCHES published GDC checksum"
echo "$GOT_MD5  Cancer_scATACseq_data.tar.gz" > "$PROV/archive.md5"

# Parts are intermediate fragments of the file we just built and verified
rm -f "$PARTS"/part.???? && rmdir "$PARTS" 2>/dev/null
say "  intermediate download parts removed (archive verified)"

# ---------------------------------------------------------------- 3. extract BRCA only
say "STEP 3: extracting BRCA members only"
tar --use-compress-program="pigz -d -p 8" \
    -xf "$ARCHIVE" \
    -C "$FRAG" \
    --strip-components=2 \
    --no-same-owner --no-same-permissions \
    --wildcards 'Cancer_scATACseq_data/scATAC_BRCA_*'
TRC=$?
say "STEP 3 tar exit=$TRC"

chmod -R u+rw "$FRAG" 2>/dev/null

# ---------------------------------------------------------------- 4. inventory
say "STEP 4: inventory"
cd "$FRAG" || exit 7
ls -l > "$PROV/fragments_ls.txt"
NGZ=$(ls -1 *.fragments.tsv.gz 2>/dev/null | wc -l)
NTBI=$(ls -1 *.fragments.tsv.gz.tbi 2>/dev/null | wc -l)
TOTB=$(du -sb "$FRAG" | awk '{print $1}')
say "  fragment .tsv.gz files : $NGZ"
say "  tabix .tbi indices     : $NTBI"
say "  total bytes            : $TOTB ($(du -sh "$FRAG" | awk '{print $1}'))"

say "STEP 4b: per-file md5 (this reads ~40 GB, takes a while)"
md5sum *.fragments.tsv.gz > "$PROV/fragments.md5"
say "  wrote $PROV/fragments.md5"

# ---------------------------------------------------------------- 5. genome build
say "STEP 5: genome build check (hg19 vs hg38) on smallest fragment file"
SMALL=$(ls -S *.fragments.tsv.gz | tail -1)
say "  probing: $SMALL"
{
  echo "probe_file: $SMALL"
  echo "--- first 5 data lines ---"
  pigz -dc "$SMALL" | grep -v '^#' | head -5
  echo "--- column count ---"
  pigz -dc "$SMALL" | grep -v '^#' | head -1 | awk '{print NF}'
  echo "--- max end coordinate per chromosome (full pass) ---"
  pigz -dc "$SMALL" | awk '!/^#/ && $1 ~ /^chr/ { if ($3+0 > m[$1]) m[$1]=$3+0 }
                            END { for (c in m) printf "%s\t%d\n", c, m[c] }' | sort -V
} > "$PROV/genome_build_probe.txt" 2>&1

python3 - "$PROV/genome_build_probe.txt" > "$PROV/genome_build_verdict.txt" 2>&1 <<'PY'
import sys, re
hg38 = {"chr1":248956422,"chr2":242193529,"chr8":145138636,"chr21":46709983,"chrX":156040895}
hg19 = {"chr1":249250621,"chr2":243199373,"chr8":146364022,"chr21":48129895,"chrX":155270560}
obs = {}
for line in open(sys.argv[1]):
    m = re.match(r'^(chr[0-9XYM]+)\t(\d+)$', line.strip())
    if m: obs[m.group(1)] = int(m.group(2))
print("chrom      observed_max     hg38_len     hg19_len   fits_hg38  fits_hg19")
v38 = v19 = 0
for c in ["chr1","chr2","chr8","chr21","chrX"]:
    if c not in obs: continue
    o = obs[c]
    f38 = o <= hg38[c]
    f19 = o <= hg19[c]
    # discriminating: exceeds one build's length => cannot be that build
    if f38 and not f19: v38 += 1
    if f19 and not f38: v19 += 1
    print(f"{c:<8} {o:>14} {hg38[c]:>12} {hg19[c]:>12}   {str(f38):>8}  {str(f19):>8}")
# strongest test: chrX is LONGER in hg38, all others are longer in hg19
excl38 = [c for c in obs if c in hg38 and obs[c] > hg38[c]]
excl19 = [c for c in obs if c in hg19 and obs[c] > hg19[c]]
print()
print("chromosomes whose max coordinate EXCEEDS hg38 length (rules out hg38):", excl38 or "none")
print("chromosomes whose max coordinate EXCEEDS hg19 length (rules out hg19):", excl19 or "none")
if not excl38 and excl19:
    print("VERDICT: hg38 / GRCh38")
elif not excl19 and excl38:
    print("VERDICT: hg19 / GRCh37  --- LIFTOVER REQUIRED")
elif not excl38 and not excl19:
    print("VERDICT: INCONCLUSIVE from max-coordinate test alone (both builds possible)")
else:
    print("VERDICT: INCONSISTENT - inspect manually")
PY

say "--- genome build verdict ---"
cat "$PROV/genome_build_verdict.txt"

say "ALL STEPS COMPLETE"
