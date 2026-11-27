#!/usr/bin/env python3
"""One multiple-testing rule for every null in the 528-test screen: recomputes each null's adjusted p across all 528 tests and within trait, writes the across-528 values the figure builders read and the counts behind Table SM14, and stops if a count drifts from the record. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.environ.get("SCARLET_ROOT", "/path/to/scarlet")
L5 = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812"

# name in the files, label in Table SM14
NULLS = [("uniform", "Length only (uniform)"),
         ("shuffled", "Shuffled"),
         ("measured", "Measured accessibility breadth"),
         ("breadth", "Differential-set membership breadth"),
         ("breadth_nr", "Differential-set breadth, without replacement"),
         ("shuffled_breadth", "Shuffled plus differential-set breadth")]

# q < 0.05, (within trait, across 528). Every value but one is the Table SM14 record;
# measured within trait was 25 in the table and recomputes as 24.
EXPECT = {"uniform": (30, 22), "shuffled": (16, 11), "measured": (24, 14),
          "breadth": (4, 3), "breadth_nr": (4, 3), "shuffled_breadth": (4, 3)}


def bh(p):
    """Benjamini-Hochberg, the same step-up as l5_measured_breadth_screen.py bh()."""
    p = np.asarray(p, float)
    n = len(p)
    q = np.empty(n)
    prev = 1.0
    for rank, i in enumerate(np.argsort(p, kind="stable")[::-1], start=1):
        prev = min(prev, p[i] * n / (n - rank + 1))
        q[i] = prev
    return q


def main():
    ex = pd.read_csv(f"{L5}/layer5_exact_v627812.csv")
    me = pd.read_csv(f"{L5}/l5_measured_breadth_screen.csv")
    d = ex.merge(me[["set", "trait", "fold_measured", "p_measured", "padj_measured"]],
                 on=["set", "trait"], how="inner", validate="one_to_one")
    assert len(d) == 528, f"{len(d)} joinable tests, not 528"
    assert d["trait"].nunique() == 8 and d.groupby("trait").size().eq(66).all()

    out = d[["set", "trait"]].copy()
    counts, bad = [], []
    for nm, label in NULLS:
        flat = bh(d[f"p_{nm}"])
        within = d.groupby("trait")[f"p_{nm}"].transform(
            lambda s: pd.Series(bh(s.values), index=s.index)).values
        # The stored adjusted p must be what each producing script says it is.
        stored = d[f"padj_{nm}"].values
        ref = flat if nm == "measured" else within
        assert np.allclose(stored, ref, rtol=0, atol=1e-9), f"stored padj_{nm} is not the rule on record"
        out[f"padj528_{nm}"] = flat
        n_w, n_f = int((within < 0.05).sum()), int((flat < 0.05).sum())
        counts.append(dict(null=nm, label=label, within_trait=n_w, across_528=n_f))
        if (n_w, n_f) != EXPECT[nm]:
            bad.append(f"{nm}: got {(n_w, n_f)}, record {EXPECT[nm]}")
        print(f"  {label:48s} within trait {n_w:3d}   across 528 {n_f:3d}")

    # Every survivor in every bar is an enrichment, not a depletion.
    for nm, _ in NULLS:
        k = out[f"padj528_{nm}"] < 0.05
        assert (d.loc[k, f"fold_{nm}"] > 1).all(), f"{nm}: a survivor with fold <= 1"

    for path, frame in ((f"{L5}/l5_padj_flat528.csv", out),
                        (f"{L5}/l5_null_counts_by_correction.csv", pd.DataFrame(counts))):
        frame.to_csv(path + ".part", index=False)
        os.replace(path + ".part", path)
        print(f"  wrote {path}")

    if bad:
        print("COUNTS DRIFTED FROM THE RECORD:\n  " + "\n  ".join(bad))
        sys.exit(1)
    print("  all counts match the record")


if __name__ == "__main__":
    main()
