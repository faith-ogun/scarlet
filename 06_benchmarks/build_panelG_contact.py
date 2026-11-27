#!/usr/bin/env python3
"""The contact half of the AlphaGenome panel (Fig. S22f): within each distance bin, Spearman rho between the measured HiChIP arms (mean over the three pairs) and between AlphaGenome's predicted contact and each arm (mean over the three arms), written to panelG_contact.json. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README.

    python3 06_benchmarks/build_panelG_contact.py

Links are kept as in analyse_contact.py: a finite prediction, distance and contact in all three arms.
"""
import csv
import itertools
import json
import os

import numpy as np
from scipy.stats import spearmanr

ROOT = os.environ.get("SCARLET_ROOT", "/path/to/scarlet")
OUT = f"{ROOT}/analysis/alphagenome/outputs"
ARMS = ["kr_luminal", "kr_basal", "kr_HER2"]
EDGES = [25e3, 50e3, 100e3, 150e3, 200e3, 260e3]

rows = list(csv.DictReader(open(f"{OUT}/predicted_vs_measured_contact.tsv"), delimiter="\t"))
d = np.array([abs(float(r["dist"])) for r in rows])
ag = np.array([float(r["ag_mean"]) for r in rows])
M = {a: np.array([float(r[a]) if r[a] not in ("", "NA") else np.nan for r in rows]) for a in ARMS}
ok = np.isfinite(ag) & np.isfinite(d) & np.all([np.isfinite(M[a]) for a in ARMS], axis=0)
d, ag = d[ok], ag[ok]
M = {a: v[ok] for a, v in M.items()}
print(f"  {ok.sum():,} links usable of {len(rows):,}")

out = {"bins": [], "ceiling": [], "ag": [], "n": []}
for lo, hi in zip(EDGES[:-1], EDGES[1:]):
    m = (d >= lo) & (d < hi)
    out["bins"].append(f"{int(lo / 1e3)}-{int(hi / 1e3)}")
    out["ceiling"].append(float(np.mean([spearmanr(M[a][m], M[b][m])[0]
                                         for a, b in itertools.combinations(ARMS, 2)])))
    out["ag"].append(float(np.mean([spearmanr(ag[m], M[a][m])[0] for a in ARMS])))
    out["n"].append(int(m.sum()))
    print(f"  {out['bins'][-1]:>8} kb  n {out['n'][-1]:6,}  arms pairwise {out['ceiling'][-1]:.3f}  "
          f"AlphaGenome {out['ag'][-1]:.3f}")
json.dump(out, open(f"{OUT}/panelG_contact.json", "w"))
print(f"  wrote {OUT}/panelG_contact.json")
