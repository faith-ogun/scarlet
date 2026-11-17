#!/usr/bin/env python3
"""Copy-gain flag for SECTION 5's four region sets, which had none. Part of the SCARLET analysis code (08_tumour_vs_normal). Paths are placeholders; see the repository README."""
import csv, os, sys
import numpy as np
import pandas as pd

ROOT = "/path/to/scarlet"
CNV = f"{ROOT}/analysis/cnv_malignancy/outputs"
ANN = f"{ROOT}/analysis/layer4_tumour_normal/outputs/annotated"
BIN = 1_000_000
OUT = f"{CNV}/layer4b_copygain_flag.tsv"
CUR = "TissueType_curated__SEE_README_whitelist_is_source_of_truth"


def need(p):
    if not os.path.exists(p): sys.exit(f"missing input: {p}")
    return p


cc = pd.read_csv(need(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"))
meta = pd.read_csv(need(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"))
meta["tissue"] = (meta[CUR].fillna("").str.strip().replace("", pd.NA)
                  .fillna(meta["TissueType"].str.strip()))
cc["tissue"] = cc["Sample"].map(dict(zip(meta.Sample, meta.tissue)))

prof = list(csv.DictReader(open(need(f"{CNV}/cnv_persample_pseudobulk_v4.csv"))))
cols = [c for c in prof[0] if c not in ("coordkey", "seq", "start")]

# THE TUMOUR SAMPLES THAT ACTUALLY CONTRIBUTE EACH ARM, not the subtype label. A Layer4b contrast
# is celltype-by-tissue, so the copy-number reference has to be built from the same samples.
ARMS = {"Luminal": "Luminal", "Normal_Myoepithelial": "Normal_Myoepithelial"}
print("copy-number reference built from the tumour samples contributing each arm\n")
gained, binval, thr = {}, {}, {}
for arm, ct in ARMS.items():
    smp = sorted(set(cc.loc[(cc.celltype_v3 == ct) & (cc.tissue == "Tumour"), "Sample"]))
    cs = [c for c in cols if c in smp]
    keys, vals = [], []
    for r in prof:
        x = [float(r[c]) for c in cs if r[c] not in ("", "NA")]
        if x:
            vals.append(float(np.mean(x))); keys.append((r["seq"], int(r["start"]) // BIN))
    v = np.array(vals)
    med = float(np.median(v)); mad = float(np.median(np.abs(v - med)) * 1.4826)
    thr[arm] = med + 3 * mad
    binval[arm] = dict(zip(keys, vals))
    gained[arm] = {k for k, val in zip(keys, vals) if val > thr[arm]}
    print(f"  {arm:24} {len(cs):>2} of {len(smp)} tumour samples in the pseudobulk   "
          f"median {med:+.4f}  MAD {mad:.4f}  threshold {thr[arm]:+.4f}   "
          f"{len(gained[arm]):>4} of {len(v)} bins gained")

rows = []
print(f"\n{'set':34}{'regions':>9}{'in copy gain':>14}{'':>4}share")
res = {}
for arm in ARMS:
    for direction, fn in (("gained", "Tumour"), ("lost", "Normal")):
        d = pd.read_csv(need(f"{ANN}/Layer4b_{arm}_{fn}_DARs_annotated.csv"))
        k = list(zip(d.seqnames, (d.start // BIN).astype(int)))
        flag = np.array([kk in gained[arm] for kk in k])
        res[(arm, direction)] = (len(d), int(flag.sum()))
        for (c, s), (_, r), f in zip(k, d.iterrows(), flag):
            rows.append((arm, direction, r.seqnames, r.start, r.end, r.get("nearest_gene", ""),
                         f"{binval[arm].get((c, s), float('nan')):.4f}", f"{thr[arm]:.4f}",
                         "TRUE" if f else "FALSE"))
        print(f"{arm + ' ' + direction:34}{len(d):>9,}{int(flag.sum()):>14,}"
              f"{'':>4}{100 * flag.mean():5.1f}%")

with open(OUT, "w") as fh:
    fh.write("# a region is flagged when its 1-Mb bin exceeds that ARM's own genome-wide median + "
             "3 x MAD of the pseudobulk copy-number value, over the tumour samples contributing "
             "that arm\n")
    fh.write("arm\tdirection\tseqnames\tstart\tend\tnearest_gene\tcn_bin_value\tcn_threshold\t"
             "in_copy_gain\n")
    for x in rows: fh.write("\t".join(map(str, x)) + "\n")

print("\nTHE CONTROL: gained against lost, same arm, same samples, same threshold")
from scipy.stats import fisher_exact
for arm in ARMS:
    (ng, fg), (nl, fl) = res[(arm, "gained")], res[(arm, "lost")]
    odds, p = fisher_exact([[fg, ng - fg], [fl, nl - fl]])
    verdict = ("copy gain does NOT explain the gained arm" if p > 0.05 or odds < 1
               else "COPY GAIN IS ENRICHED IN THE GAINED ARM, report it")
    print(f"  {arm:24} gained {100*fg/ng:5.1f}%  lost {100*fl/nl:5.1f}%   "
          f"OR {odds:5.2f}  p {p:.3g}   {verdict}")
print(f"\nwrote {OUT}  ({len(rows):,} rows)")
