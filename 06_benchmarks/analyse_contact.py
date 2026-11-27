#!/usr/bin/env python3
"""Predicted against measured contact, with genomic distance stratified out: pooled, within distance bins and on distance residuals. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv
import numpy as np
from scipy.stats import spearmanr

P = "analysis/alphagenome/outputs/predicted_vs_measured_contact.tsv"
ARMS = ["kr_luminal", "kr_basal", "kr_HER2"]

rows = [r for r in csv.DictReader(open(P), delimiter="\t")]
d = np.array([abs(float(r["dist"])) for r in rows])
ag = np.array([float(r["ag_mean"]) for r in rows])
agsd = np.array([float(r["ag_sd"]) for r in rows])
M = {a: np.array([float(r[a]) if r[a] not in ("", "NA") else np.nan for r in rows]) for a in ARMS}
ok = np.isfinite(ag) & np.isfinite(d) & np.all([np.isfinite(M[a]) for a in ARMS], axis=0)
print(f"  {ok.sum():,} links usable of {len(rows):,}")
d, ag, agsd = d[ok], ag[ok], agsd[ok]
M = {a: v[ok] for a, v in M.items()}
ld = np.log10(np.maximum(d, 1))

print("\n=== 1. POOLED, which is the number not to quote ===")
for a in ARMS:
    r, p = spearmanr(ag, M[a])
    print(f"  {a:12s} Spearman rho {r:+.3f}   p {p:.3g}")

print("\n=== 2. WITHIN DISTANCE BINS, which is the answer ===")
EDGES = [0, 25e3, 50e3, 100e3, 150e3, 200e3, 260e3]
print(f"  {'bin (kb)':14s} {'n':>7s} " + "".join(f"{a.replace('kr_',''):>12s}" for a in ARMS))
for lo, hi in zip(EDGES[:-1], EDGES[1:]):
    m = (d >= lo) & (d < hi)
    if m.sum() < 50: continue
    cells = "".join(f"{spearmanr(ag[m], M[a][m])[0]:+12.3f}" for a in ARMS)
    print(f"  {int(lo/1e3):>4d}-{int(hi/1e3):<8d} {m.sum():7,} {cells}")

print("\n=== 3. DISTANCE-RESIDUAL, both sides residualised on log10 distance ===")
def resid(y):
    b = np.polyfit(ld, y, 2)
    return y - np.polyval(b, ld)
ra = resid(ag)
for a in ARMS:
    r, p = spearmanr(ra, resid(M[a]))
    print(f"  {a:12s} Spearman rho {r:+.3f}   p {p:.3g}")

print("\n=== 4. WHERE DOES IT DISAGREE? ===")
Mst = np.vstack([M[a] for a in ARMS])
arm_cv = Mst.std(0) / np.maximum(np.abs(Mst.mean(0)), 1e-9)      # how much the 3 arms differ
rm = resid(Mst.mean(0))
err = np.abs(ra - (rm - rm.mean()) / (rm.std() or 1) * (ra.std() or 1))
q = np.nanpercentile(arm_cv, [25, 50, 75])
print("  arm disagreement (CV across Luminal/Basal/HER2) quartiles: "
      + ", ".join(f"{x:.3f}" for x in q))
print(f"  {'arm-CV quartile':18s} {'n':>7s} {'rho(pred,measured)':>20s} {'mean |resid err|':>18s}")
lab = ["Q1 arms agree", "Q2", "Q3", "Q4 arms differ"]
bounds = [-np.inf] + list(q) + [np.inf]
for i, (lo, hi) in enumerate(zip(bounds[:-1], bounds[1:])):
    m = (arm_cv >= lo) & (arm_cv < hi)
    if m.sum() < 50: continue
    r = spearmanr(ra[m], resid(Mst.mean(0))[m])[0]
    print(f"  {lab[i]:18s} {m.sum():7,} {r:+20.3f} {float(np.mean(err[m])):18.3f}")

print("\n=== 5. DOES THE MODEL KNOW WHEN IT IS UNSURE? ===")
print("  ag_sd is the spread across its own 28 non-breast tracks: high sd means the model")
print("  thinks this contact is cell-type-variable.")
r, p = spearmanr(agsd, arm_cv)
print(f"  Spearman(model track spread, our arm disagreement) rho {r:+.3f}  p {p:.3g}")
hi = agsd >= np.percentile(agsd, 75); lo = agsd <= np.percentile(agsd, 25)
for nm, m in (("model CONFIDENT (low spread)", lo), ("model UNSURE (high spread)", hi)):
    print(f"  {nm:30s} n {m.sum():6,}  rho(pred,measured) "
          f"{spearmanr(ra[m], resid(Mst.mean(0))[m])[0]:+.3f}")
