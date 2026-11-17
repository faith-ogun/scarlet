#!/bin/bash
# Fetch every S-LDSC trait-panel sumstat that is verified downloadable. Part of the SCARLET analysis code (13_germline_risk).
# Paths and the Slurm account are placeholders; see the repository README.
set -euo pipefail
DEST="${1:-analysis/layer5_gwas/sldsc/sumstats}"
BASE="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
mkdir -p "$DEST"

# tier | trait | accession | harmonised filename
PANEL=$(cat <<'EOF'
A|breast_overall|GCST004988|29059683-GCST004988-EFO_0000305.h.tsv.gz
B|rheumatoid_arthritis|GCST002318|24390342-GCST002318-EFO_0000685.h.tsv.gz
B|inflammatory_bowel_disease|GCST004131|28067908-GCST004131-EFO_0003767.h.tsv.gz
C|prostate_cancer|GCST90011808|32887889-GCST90011808-EFO_0001663.h.tsv.gz
C|ovarian_cancer|GCST90011821|32887889-GCST90011821-EFO_0001075.h.tsv.gz
C|endometrial_cancer|GCST90011820|32887889-GCST90011820-EFO_1001512.h.tsv.gz
C|breast_ukb_gera|GCST90011804|32887889-GCST90011804-EFO_0000305.h.tsv.gz
D|alzheimers|GCST90027158|35379992-GCST90027158-MONDO_0004975.h.tsv.gz
D|parkinsons|GCST012431|34064523-GCST012431-EFO_0002508.h.tsv.gz
E|bmi|GCST002783|25673413-GCST002783-EFO_0004340.h.tsv.gz
E|height|GCST90002224|32499652-GCST90002224-EFO_0004339.h.tsv.gz
EOF
)

# the catalogue files sit in thousand-accession ranges, e.g. GCST004001-GCST005000
range() {
  local n=${1#GCST}
  local lo=$(( (10#$n - 1) / 1000 * 1000 + 1 ))
  printf "GCST%06d-GCST%06d" "$lo" "$(( lo + 999 ))"
}

ok=0; fail=0
while IFS='|' read -r tier trait acc file; do
  [ -n "${acc:-}" ] || continue
  out="$DEST/${tier}_${trait}_${acc}.h.tsv.gz"
  if [ -s "$out" ]; then echo "  have   $trait"; ok=$((ok+1)); continue; fi
  url="$BASE/$(range "$acc")/$acc/harmonised/$file"
  printf "  fetch  %-28s %s\n" "$trait" "$acc"
  if curl -sfL --retry 3 --max-time 3600 -o "$out.part" "$url"; then
    mv "$out.part" "$out"; ok=$((ok+1))
  else
    rm -f "$out.part"; echo "         FAILED: $url"; fail=$((fail+1))
  fi
done <<< "$PANEL"

echo
echo "  $ok fetched or already present, $fail failed"
echo "  STILL MISSING BY DESIGN: breast ER-positive, breast ER-negative (see the design note)"
ls -lh "$DEST" 2>/dev/null | tail -n +2 | awk '{printf "    %-62s %s\n", $9, $5}'
