#!/usr/bin/env python3
"""THE POSITIVE CONTROL FOR THE BREADTH-MATCHED NULL. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import collections, csv, os, sys
import numpy as np

ROOT = "/path/to/scarlet"
CONS = f"{ROOT}/analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
CHIP = f"{ROOT}/analysis/_shared/chipseq"
OUT = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812/l5_breadth_null_positive_control.csv"
NPERM, SEED = 20000, 1
TFS = ["FOXA1", "GATA3", "TFAP2C", "SOX9", "RELA", "NFKB1"]
ROLE = {"FOXA1": "POSITIVE (luminal master TF)", "GATA3": "POSITIVE (luminal master TF)",
        "TFAP2C": "luminal-associated", "SOX9": "basal-associated",
        "RELA": "NEGATIVE (NF-kB, immune)", "NFKB1": "NEGATIVE (NF-kB, immune)"}

def need(p):
    if not os.path.exists(p): sys.exit(f"missing input: {p}")
    return p

def bh(pv):
    n = len(pv); o = sorted(range(n), key=lambda i: pv[i]); q = [0.0]*n; prev = 1.0
    for rank, i in enumerate(reversed(o), start=1):
        prev = min(prev, pv[i]*n/(n-rank+1)); q[i] = prev
    return q

rng = np.random.default_rng(SEED)
keys, breadth = [], []
for r in csv.DictReader(open(need(BREADTH))):
    keys.append((r["seqnames"], int(r["start"]), int(r["end"]))); breadth.append(int(r["breadth"]))
pos = {k: i for i, k in enumerate(keys)}
npk = len(keys); breadth = np.array(breadth)
strat = np.digitize(breadth, [1, 2, 3, 5, 9, 17])          # identical boundaries
pre = {s: (strat == s) for s in np.unique(strat)}
sn = {s: int(m.sum()) for s, m in pre.items()}
print(f"{npk:,} peaks, measured breadth median {int(np.median(breadth))} of 23, {len(pre)} strata")

fg = collections.defaultdict(set)
for r in csv.DictReader(open(need(CONS))):
    i = pos.get((r["seqnames"], int(r["start"]), int(r["end"])))
    if i is not None: fg[(r["layer"], r["group"], r["direction"])].add(i)
KEEP = [k for k in fg if k[0] == "Layer1a" and k[2] == "opened"
        and k[1] in ("Luminal", "Basal", "HER2", "Luminal_TamR")]
print(f"{len(KEEP)} epithelial opened foregrounds: {sorted(k[1] for k in KEEP)}")

# Vectorised overlap. The original loop is O(chip x peaks-on-chromosome) and was written for a few
# thousand variants; these ChIP tracks carry up to 859,296 intervals. Same overlap rule, by
# searchsorted over sorted peak starts per chromosome. Peaks are fixed width so a single width works.
bychrom = collections.defaultdict(list)
for (c, s, e), i in pos.items(): bychrom[c].append((s, e, i))
arr = {}
for c, v in bychrom.items():
    v.sort()
    arr[c] = (np.array([x[0] for x in v]), np.array([x[1] for x in v]), np.array([x[2] for x in v]))

carry = {}
for tf in TFS:
    m = np.zeros(npk, dtype=bool); nv = 0
    iv = collections.defaultdict(list)
    for line in open(need(f"{CHIP}/{tf}.chip.bed")):
        p = line.split()
        if len(p) < 3 or not p[1].isdigit(): continue
        nv += 1; iv[p[0]].append((int(p[1]), int(p[2])))
    for c, lst in iv.items():
        if c not in arr: continue
        ps_, pe_, pi_ = arr[c]
        vs = np.fromiter((x[0] for x in lst), dtype=np.int64, count=len(lst))
        ve = np.fromiter((x[1] for x in lst), dtype=np.int64, count=len(lst))
        w = int((pe_ - ps_).max())
        lo = np.searchsorted(ps_, vs - w, side="left")
        hi = np.searchsorted(ps_, ve, side="right")
        for a, b, s0, e0 in zip(lo, hi, vs, ve):
            if b <= a: continue
            sl = slice(a, b)
            hit = ((ps_[sl] <= s0) & (s0 < pe_[sl])) | ((ps_[sl] < e0) & (e0 <= pe_[sl]))
            if hit.any(): m[pi_[sl][hit]] = True
    carry[tf] = m
    print(f"  {tf:<8} {nv:>8,} ChIP intervals -> {int(m.sum()):>7,} atlas peaks ({m.mean():.1%})", flush=True)

rows, ps = [], []
for k in sorted(KEEP):
    sm = np.zeros(npk, dtype=bool); sm[list(fg[k])] = True; n = int(sm.sum())
    for tf in TFS:
        hm = carry[tf]; obs = int((sm & hm).sum()); exp = 0.0
        draws = np.zeros(NPERM, dtype=np.int64)
        for s in pre:
            ns = int((pre[s] & sm).sum())
            if ns == 0: continue
            good = int((pre[s] & hm).sum())
            if good == 0: continue
            exp += ns*good/sn[s]
            draws += rng.hypergeometric(good, sn[s]-good, min(ns, sn[s]), size=NPERM)
        p = (1 + int((draws >= obs).sum()))/(NPERM+1)
        # the uniform null, for the same 9-of-10 comparison the headline makes
        gl = int(hm.sum()); exp_u = n*gl/npk
        rows.append(dict(group=k[1], tf=tf, role=ROLE[tf], n_regions=n, observed=obs,
                         exp_uniform=round(exp_u, 1), fold_uniform=round(obs/exp_u, 3) if exp_u else float("nan"),
                         exp_breadth=round(exp, 1), fold_breadth=round(obs/exp, 3) if exp else float("nan"),
                         p_breadth=p))
        ps.append(p)
for r, q in zip(rows, bh(ps)): r["padj_breadth"] = q

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

print("\n" + "="*104)
print("POSITIVE CONTROL FOR THE BREADTH-MATCHED NULL")
print("="*104)
print(f"\n  {'foreground':<16}{'TF':<9}{'role':<30}{'n':>7}{'obs':>7}{'fold_unif':>11}{'fold_brdth':>12}{'padj':>9}")
for r in sorted(rows, key=lambda r: (r["group"], -r["fold_breadth"])):
    star = "  <-- " + ("SURVIVES" if r["padj_breadth"] <= 0.05 else "killed")
    print(f"  {r['group']:<16}{r['tf']:<9}{r['role']:<30}{r['n_regions']:>7,}{r['observed']:>7,}"
          f"{r['fold_uniform']:>11.2f}{r['fold_breadth']:>12.2f}{r['padj_breadth']:>9.4f}{star}")

lum = {r["tf"]: r for r in rows if r["group"] == "Luminal"}
bas = {r["tf"]: r for r in rows if r["group"] == "Basal"}
print("\n  VERDICT")
for tf in ("FOXA1", "GATA3"):
    ok = lum[tf]["padj_breadth"] <= 0.05
    print(f"    {tf:<7} into Luminal-opened: fold {lum[tf]['fold_breadth']:.2f}, padj "
          f"{lum[tf]['padj_breadth']:.4f}  {'RETAINED, the null has power' if ok else 'KILLED, THE NULL IS OVER-CONSERVATIVE'}")
for tf in ("RELA", "NFKB1"):
    print(f"    {tf:<7} into Luminal-opened: fold {lum[tf]['fold_breadth']:.2f}, padj "
          f"{lum[tf]['padj_breadth']:.4f}  {'(unexpectedly survives)' if lum[tf]['padj_breadth']<=0.05 else 'correctly not enriched'}")
print(f"    specificity: FOXA1 Luminal {lum['FOXA1']['fold_breadth']:.2f} vs Basal "
      f"{bas['FOXA1']['fold_breadth']:.2f}   SOX9 Basal {bas['SOX9']['fold_breadth']:.2f} vs Luminal {lum['SOX9']['fold_breadth']:.2f}")
print(f"\n  wrote {OUT}")
