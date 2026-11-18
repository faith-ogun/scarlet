#!/usr/bin/env python3
"""Merge per-sample copy-number scores from the main and gap-fill runs into one per-cell table (v5); a per-sample re-run supersedes its earlier rows."""
import csv, glob, os, collections
D = "/path/to/scarlet/analysis/cnv_malignancy/outputs"
FIELDS = ["cell","sample","CellType","group","cnv_score","malignant"]

def canon(s):
    """The 1 Mb re-run labels its rows I_HT374B1_1MB, so a plain sample-name match
    misses it and the rows are added alongside the v4 ones instead of replacing
    them. Strip the suffix so the supersede works."""
    return s[:-4] if s.endswith("_1MB") else s

newer = {}            # sample -> list of rows, from the per-sample runs
prov  = {}            # sample -> which file it came from
for f in sorted(glob.glob(f"{D}/per_cell_cnv_score_gapfill_*.csv")) + \
         sorted(glob.glob(f"{D}/per_cell_cnv_score_rerun1mb_*.csv")):
    for r in csv.DictReader(open(f)):
        r["sample"] = canon(r["sample"])
        newer.setdefault(r["sample"], []).append(r)
        prov[r["sample"]] = os.path.basename(f)

rows = []
v4_samples = set()
superseded = collections.Counter()
for r in csv.DictReader(open(f"{D}/per_cell_cnv_score_v4.csv")):
    v4_samples.add(r["sample"])
    if r["sample"] in newer:
        superseded[r["sample"]] += 1      # drop, the newer run replaces it
        continue
    rows.append(r)
kept_v4 = len(rows)
for s, rs in newer.items():
    rows.extend(rs)

out = f"{D}/per_cell_cnv_score_v5.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=FIELDS); w.writeheader()
    for r in rows: w.writerow({k: r.get(k, "") for k in FIELDS})

samples = {r["sample"] for r in rows}
mal = sum(1 for r in rows if str(r["malignant"]).strip().lower() in ("true","1","yes"))
print(f"v4 samples                : {len(v4_samples)}")
print(f"per-sample runs merged    : {len(newer)}  ({len(newer)-len(superseded)} new, {len(superseded)} superseding v4)")
if superseded:
    for s, n in superseded.items():
        print(f"    superseded {s}: {n:,} v4 rows replaced by {prov[s]}")
print(f"v4 rows kept              : {kept_v4:,}")
print(f"rows from per-sample runs : {sum(len(v) for v in newer.values()):,}")
print(f"----")
print(f"v5 samples                : {len(samples)}")
print(f"v5 cells                  : {len(rows):,}")
print(f"v5 malignant              : {mal:,} ({100*mal/len(rows):.2f}%)")
print(f"written                   : {out}")
