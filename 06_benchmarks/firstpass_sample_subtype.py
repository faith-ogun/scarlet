#!/usr/bin/env python3
"""Assign each sample of the first copy-number pass to one tumour-epithelial subtype: the plurality SubtypeDerived label among its subtype-labelled nuclei. Read by dar_copygain_flag.py and the Figure 2b copy-number track. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv
import os
import sys

import pandas as pd

ROOT = os.environ.get("SCARLET_ROOT", "/path/to/scarlet")
CNV = f"{ROOT}/analysis/cnv_malignancy/outputs"
OUT = f"{CNV}/firstpass_sample_subtype.csv"
SUBS = ["Luminal", "HER2", "Basal", "Luminal_TamR"]
CUR = "TissueType_curated__SEE_README_whitelist_is_source_of_truth"
EXPECT = {"Luminal": 37, "Basal": 10, "HER2": 3, "Luminal_TamR": 3}
MIN_NUCLEI = 100


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def main():
    hdr = next(csv.reader(open(need(f"{CNV}/cnv_persample_pseudobulk_v4.csv"))))
    cols = [c for c in hdr if c not in ("coordkey", "seq", "start")]
    assert len(cols) == 53, f"{len(cols)} first-pass sample columns, not 53"

    cc = pd.read_csv(need(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"),
                     usecols=["Sample", "SubtypeDerived"])
    tab = (cc.dropna(subset=["SubtypeDerived"]).groupby(["Sample", "SubtypeDerived"]).size()
             .unstack(fill_value=0).reindex(columns=SUBS, fill_value=0))
    meta = pd.read_csv(need(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"))
    meta["tissue"] = (meta[CUR].fillna("").str.strip().replace("", pd.NA)
                      .fillna(meta["TissueType"].str.strip()))
    meta = meta.set_index("Sample")

    rows = []
    for s in cols:
        assert s in tab.index, f"{s} has no subtype-labelled nucleus"
        r = tab.loc[s]
        n = int(r.sum())
        assert n >= MIN_NUCLEI, f"{s}: only {n} subtype-labelled nuclei"
        top = r.idxmax()
        assert (r == r.max()).sum() == 1, f"{s}: tied plurality"
        rows.append(dict(sample=s, tissue=meta.loc[s, "tissue"], clinical_subtype=meta.loc[s, "Subtype"],
                         n_subtype_nuclei=n, **{f"n_{g}": int(r[g]) for g in SUBS},
                         subtype=top, plurality_share=round(r.max() / n, 4)))
    d = pd.DataFrame(rows)

    got = d.subtype.value_counts().to_dict()
    for g in SUBS:
        print(f"  {g:14} {got.get(g, 0):>2} samples")
    disc = d[d.clinical_subtype.notna() & (d.clinical_subtype != d.subtype)]
    print(f"\n  differ from the clinical label: {len(disc)}")
    for _, r in disc.iterrows():
        print(f"    {r['sample']:12} clinical {r.clinical_subtype:6} -> {r.subtype:8} "
              f"({100 * r.plurality_share:.1f}% of {r.n_subtype_nuclei:,} nuclei)")
    print(f"  no clinical label: {int(d.clinical_subtype.isna().sum())} "
          f"(tissue {d[d.clinical_subtype.isna()].tissue.value_counts().to_dict()})")

    d.to_csv(OUT + ".part", index=False)
    os.replace(OUT + ".part", OUT)
    print(f"\n  wrote {OUT}")
    if got != EXPECT:
        sys.exit(f"membership {got} differs from the record {EXPECT}")


if __name__ == "__main__":
    main()
