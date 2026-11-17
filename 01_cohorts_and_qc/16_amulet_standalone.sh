#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q default
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=128G
#SBATCH -t 12:00:00
#SBATCH -J amulet
#SBATCH -o /path/to/project/scarlet/analysis/_shared/logs/amulet_%j.out
#SBATCH -e /path/to/project/scarlet/analysis/_shared/logs/amulet_%j.err

# AMULET as a STANDALONE exploration. Nothing here touches the ArchR project or the atlas.
#
# WHY. ArchR's addDoubletScores is simulation-based and its published recall on scATAC is poor
# (~0.24 vs ~0.85 for AMULET, per the M0 curriculum note). It ran once in March 2026 and removed
# 50,579 cells, then DEADLOCKED twice on the rebuilt atlas, so residual doublet content was
# Assessed with a proxy instead: per-cell multi-lineage marker co-activity (Gate2, 2026-06-27).
# AMULET is an orthogonal method with a completely different logic, and it has never been run.
#
# THE LOGIC. A diploid cell has at most two alleles at any locus, so at most two distinct
# fragments should cover a position. A barcode with many loci covered by MORE than two distinct
# fragments is likely more than one cell. AMULET counts those loci per barcode and tests them.
#
# THE FREE INTERNAL VALIDATION. Of the 9,047 annotated I_HT374B1 barcodes, 219 are already
# labelled Low_Quality_Doublet by the Gate2 proxy. AMULET has never seen those labels. If its
# calls enrich for them, two independent methods agree and the proxy is corroborated. If they
# do not overlap, one of the two is wrong and that is worth knowing before submission.
#
# SAMPLE. I_HT374B1, the only sample whose raw fragments survive on disk (1.5 GB, 132.6M
# fragments). It is HER2-enriched: 5,491 of 9,047 cells are HER2_Luminal. Other samples would
# need fragments re-exported from their Arrow files, which is a bigger job.
#
# Reads only from faith/. Writes only to scarlet/analysis/_shared/outputs/amulet/.
# Runtime is dominated by a single Python pass over 132.6M gzipped lines; estimated 1-3 h.

exec 2>&1
set -euo pipefail

module --force purge
module load env/release/2025.1
module load matplotlib/3.10.3-gfbf-2025a
module load scikit-learn/1.7.0-gfbf-2025a

R=/path/to/project/scarlet
TOOLS=/path/to/project/tools
AM=$TOOLS/AMULET
OUT=$R/analysis/_shared/outputs/amulet
VENV=$TOOLS/amulet-env

SAMPLE=I_HT374B1
FRAG=$R/analysis/cnv_malignancy/outputs/$SAMPLE/fragments.tsv.gz
BLACK=$R/analysis/cnv_malignancy/reference/hg38-blacklist.v2.bed
ANN=$R/build/annotation_rna/outputs/cell_annotations.csv

mkdir -p "$OUT" "$R/analysis/_shared/logs"

# statsmodels is not in the module stack; everything else is
if ! python3 -c "import statsmodels" 2>/dev/null; then
  echo "=== creating a venv for statsmodels (inherits module numpy/pandas/scipy) ==="
  [ -d "$VENV" ] || python3 -m venv --system-site-packages "$VENV"
  "$VENV/bin/pip" install -q --no-cache-dir statsmodels
  PY="$VENV/bin/python"
else
  PY=python3
fi
echo "python: $PY"
$PY -c "import numpy,pandas,scipy,statsmodels; print('deps OK')"
date; echo

# ---- 1. build the barcode map -----------------------------------------------------------
# AMULET wants a CSV with 'barcode' and 'is__cell_barcode' (note the double underscore).
# Every annotated barcode for this sample counts as a cell, INCLUDING the 219 the Gate2 proxy
# called Low_Quality_Doublet, because recovering those is the point of the experiment.
echo "=== 1. barcode map ==="
$PY - <<PYEOF
import pandas as pd
ann = pd.read_csv("$ANN", usecols=["cell","celltype_v3"])
s = ann[ann["cell"].str.startswith("$SAMPLE#")].copy()
s["barcode"] = s["cell"]
s["is__cell_barcode"] = 1
s[["barcode","is__cell_barcode"]].to_csv("$OUT/${SAMPLE}_singlecell.csv", index=False)
s[["cell","celltype_v3"]].to_csv("$OUT/${SAMPLE}_celltypes.csv", index=False)
print(f"  {len(s):,} barcodes written")
print(s["celltype_v3"].value_counts().to_string())
PYEOF

# ---- 2. count overlaps -------------------------------------------------------------------
echo; echo "=== 2. FragmentFileOverlapCounter (the long step) ==="; date
$PY "$AM/FragmentFileOverlapCounter.py" \
    "$FRAG" "$OUT/${SAMPLE}_singlecell.csv" "$AM/human_autosomes.txt" "$OUT"
date

# ---- 3. call multiplets -------------------------------------------------------------------
echo; echo "=== 3. AMULET.py ==="
$PY "$AM/AMULET.py" \
    "$OUT/Overlaps.txt" "$OUT/OverlapSummary.txt" "$OUT" \
    --rfilter "$BLACK" --q 0.01
echo; cat "$OUT/MultipletSummary.txt"

# ---- 4. the comparison that makes this worth running --------------------------------------
echo; echo "=== 4. AMULET vs the Gate2 multi-lineage proxy ==="
export OUT_DIR="$OUT"
$PY - <<'PYEOF'
import os, pandas as pd, numpy as np
from scipy.stats import fisher_exact
OUT = os.environ.get("OUT_DIR")
ct = pd.read_csv(f"{OUT}/I_HT374B1_celltypes.csv")
mb = f"{OUT}/MultipletBarcodes_01.txt"
if not os.path.exists(mb):
    raise SystemExit(f"no multiplet barcode file at {mb}")
mult = set(pd.read_csv(mb, header=None)[0].astype(str))
ct["amulet_multiplet"] = ct["cell"].isin(mult)

n, k = len(ct), int(ct.amulet_multiplet.sum())
print(f"AMULET flags {k:,} of {n:,} barcodes ({100*k/n:.2f}%)\n")

tab = (ct.groupby("celltype_v3")
         .agg(n=("cell","size"), amulet=("amulet_multiplet","sum")))
tab["pct"] = (100*tab.amulet/tab.n).round(2)
print(tab.sort_values("pct", ascending=False).to_string())

lq = ct.celltype_v3 == "Low_Quality_Doublet"
a = int((lq & ct.amulet_multiplet).sum()); b = int((lq & ~ct.amulet_multiplet).sum())
c = int((~lq & ct.amulet_multiplet).sum()); d = int((~lq & ~ct.amulet_multiplet).sum())
orr, p = fisher_exact([[a,b],[c,d]], alternative="greater")
print(f"\nDO THE TWO METHODS AGREE?")
print(f"  Low_Quality_Doublet AND AMULET-flagged : {a}")
print(f"  Low_Quality_Doublet, AMULET clean      : {b}")
print(f"  other cell type, AMULET-flagged        : {c}")
print(f"  odds ratio {orr:.2f}, one-sided Fisher p = {p:.3g}")
print("\n  OR well above 1 with small p: two independent methods agree, the proxy is corroborated.")
print("  OR near 1: they are finding different things, and that needs explaining before submission.")
ct.to_csv(f"{OUT}/I_HT374B1_amulet_vs_celltype.csv", index=False)
print(f"\nwrote {OUT}/I_HT374B1_amulet_vs_celltype.csv")
PYEOF

echo; date; echo "done. outputs in $OUT"
