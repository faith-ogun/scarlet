#!/usr/bin/env python3
"""The per-cohort tercile bulge test behind Figure 3, written because nothing committed produced it. Part of the SCARLET analysis code (07_normal_hierarchy). Paths are placeholders; see the repository README."""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = "/path/to/scarlet"
SRC = f"{ROOT}/analysis/layer1_accessibility/outputs/s3_hierarchy/s3_per_nucleus_scores.csv"
DST = f"{ROOT}/analysis/layer1_accessibility/outputs/s3_hierarchy/s3_percohort_tercile_test.csv"
NORMAL_ONLY = True

# Filled in from the first clean run and asserted on every run after it.
RECORDED = {'BhatNakshatri_2024': (0.0466, 4.584e-54), 'ENCODE_2021': (0.1517, 1.374e-80),
            'Fang_2024': (0.0321, 4.526e-07), 'Regner2025': (0.0788, 1.18e-26)}


def main():
    if not os.path.exists(SRC):
        sys.exit(f"missing input: {SRC}")
    d = pd.read_csv(SRC)
    need = {"dataset", "differentiation_axis", "luminal_progenitor"}
    if not need <= set(d.columns):
        sys.exit(f"input lacks {need - set(d.columns)}; has {list(d.columns)}")
    print(f"{len(d):,} nuclei, {d.dataset.nunique()} cohorts\n")

    rows = []
    for coh, g in d.groupby("dataset"):
        g = g.dropna(subset=["differentiation_axis", "luminal_progenitor"])
        if len(g) < 300:
            print(f"  {coh:<24} {len(g):>7,} nuclei, skipped, below the 300-nucleus floor")
            continue
        # terciles of THIS cohort's own axis, so the test cannot borrow another cohort's scale
        lo, hi = np.quantile(g.differentiation_axis, [1 / 3, 2 / 3])
        mid = g[(g.differentiation_axis > lo) & (g.differentiation_axis <= hi)].luminal_progenitor
        ends = g[(g.differentiation_axis <= lo) | (g.differentiation_axis > hi)].luminal_progenitor
        t, p = stats.ttest_ind(mid, ends, equal_var=False)   # Welch
        rows.append(dict(cohort=coh, n=len(g), n_mid=len(mid), n_ends=len(ends),
                         mean_mid=round(float(mid.mean()), 4),
                         mean_ends=round(float(ends.mean()), 4),
                         bulge=round(float(mid.mean() - ends.mean()), 4),
                         t=round(float(t), 3), p=float(f"{p:.4g}")))
        print(f"  {coh:<24} n {len(g):>7,}  middle {mid.mean():+.4f}  ends {ends.mean():+.4f}  "
              f"bulge {mid.mean()-ends.mean():+.4f}  Welch t {t:+.2f}  p {p:.3g}")

    out = pd.DataFrame(rows)
    pos = int((out.bulge > 0).sum())
    print(f"\n  {pos} of {len(out)} cohorts show the interior bulge the hierarchy predicts")
    print("  A two-state model predicts a monotone profile and therefore no bulge in any cohort.")

    got = {r.cohort: (r.bulge, r.p) for r in out.itertuples()}
    if RECORDED:
        bad = {k: (v, got.get(k)) for k, v in RECORDED.items()
               if k not in got or not np.isclose(v[0], got[k][0], rtol=1e-3)}
        if bad:
            sys.exit(f"drift against the recorded result: {bad}")
        print("  matches the recorded result")
    else:
        print(f"\n  NOT YET RECORDED. Paste into RECORDED:\n    "
              + "{" + ", ".join(f"'{k}': ({v[0]}, {v[1]})" for k, v in got.items()) + "}")

    out.to_csv(DST, index=False)
    print(f"\n  wrote {DST}")


if __name__ == "__main__":
    sys.exit(main())
