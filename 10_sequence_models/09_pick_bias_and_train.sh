#!/bin/bash -l
#SBATCH -A YOUR_ACCOUNT
#SBATCH -p cpu
#SBATCH -q short
#SBATCH -N 1
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 00:10:00
#SBATCH -J l2b_pick
#SBATCH -o /path/to/project/layer2b/logs/09_pick_%j.out
#SBATCH -e /path/to/project/layer2b/logs/09_pick_%j.err
exec 2>&1
set -euo pipefail

# Layer 2b step 9: choose this cell type's bias model by the FIXED RULE, then submit its
# Accessibility training. Chained afterok on the threshold-1.0 bias job so it can only run once
# both candidate bias models exist.
#
# THE RULE, applied identically to every cell type and reported per cell type:
#   of the thresholds swept, take the one whose COUNTS PEARSONR IN PEAKS IS CLOSEST TO ZERO.
#
# THE SWEEP DIRECTION IS NOT RELIABLY MONOTONE, which is why the rule compares rather than predicts.
# Luminal goes -0.447, -0.216, -0.228, +0.121 across 0.5, 0.8, 1.0, 1.2, so raising the threshold
# mostly raises r. Mast goes the other way, +0.361 at 1.0 against +0.326 at 1.2. So a cell type is
# swept at whatever values its own evidence points to and the rule picks among what exists.
#
# Why per cell type is legitimate. bias_threshold_factor is a data-selection parameter for fitting
# a NUISANCE model: it caps how much signal a background region may carry before it is allowed into
# bias training. It does not enter the accessibility model or any downstream comparison. The bias
# model is already fit per cell type, so its fitting parameter is fit per cell type too. What has to
# be uniform is the SELECTION RULE, not the value it selects, in the same way that one does not
# require every dataset to use the same number of PCs but does require the same criterion for
# choosing them. Cherry-picking would be selecting the threshold that gives the nicest DOWNSTREAM
# result; this selects on a bias-model diagnostic that is blind to the biology.

CT=${CELLTYPE:?set CELLTYPE}
F=/path/to/project
L2B=$F/layer2b
cd "$L2B"

pick=$(python3 - "$CT" <<'PY'
import json, os, sys
ct = sys.argv[1]
best, tag = None, None
for t in ("_thr08", "_thr10", "_thr12", "_thr14", "_thr16"):
    m = f"work/{ct}/bias_own{t}/evaluation/bias_metrics.json"
    h = f"work/{ct}/bias_own{t}/models/bias.h5"
    if not (os.path.exists(m) and os.path.exists(h)): continue
    r = json.load(open(m))["counts_metrics"]["peaks"]["pearsonr"]
    print(f"  {t[1:]:>6}  peaks r {r:+.3f}", file=sys.stderr)
    if best is None or abs(r) < abs(best):
        best, tag = r, t
if tag is None:
    print("NONE"); sys.exit(0)
print(f"{tag}\t{best:+.4f}")
PY
)
echo "  candidates for $CT:"
[ "$pick" = "NONE" ] && { echo "  no bias model with metrics for $CT"; exit 1; }
TAG=$(echo "$pick" | cut -f1); R=$(echo "$pick" | cut -f2)
BIASARG="own${TAG#_thr}"; BIASARG=${BIASARG/own0/own}
echo "  CHOSEN: bias_own$TAG  peaks r $R  -> BIAS=$BIASARG"

OUT=$L2B/work/$CT/chrombpnet_$BIASARG
[ -d "$OUT" ] && { echo "  $OUT already exists, not resubmitting"; exit 0; }
id=$(CELLTYPE=$CT BIAS=$BIASARG sbatch --parsable -J "cbp_$CT" "$L2B/scripts/04_train_chrombpnet.sh")
echo "  submitted accessibility job $id for $CT with BIAS=$BIASARG"
