#!/usr/bin/env python3
"""Does section 5's inherited-risk enrichment survive removing copy-gained regions?. Part of the SCARLET analysis code (08_tumour_vs_normal). Paths are placeholders; see the repository README."""
import collections, csv, os, sys
import numpy as np

ROOT = "/path/to/scarlet"
CONS = f"{ROOT}/analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"
BREADTH = f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"
VDIR = f"{ROOT}/analysis/layer5_gwas/data"
CNV = f"{ROOT}/analysis/cnv_malignancy/outputs"
ANN = f"{ROOT}/analysis/layer4_tumour_normal/outputs/annotated"
BIN = 1_000_000
NPERM, SEED = 20000, 1
CUR = "TissueType_curated__SEE_README_whitelist_is_source_of_truth"
TRAITS = {"fachal_overall": "fachal_overall.bed", "fachal_strong": "fachal_strong.bed",
          "fachal_ERpos": "fachal_ERpos.bed", "fachal_ERneg": "fachal_ERneg.bed"}
ARMS = {"Luminal": ("Luminal", "Tumour"), "Normal_Myoepithelial": ("Normal_Myoepithelial", "Tumour")}


def need(p):
    if not os.path.exists(p): sys.exit(f"missing input: {p}")
    return p


rng = np.random.default_rng(SEED)
keys, breadth = [], []
for r in csv.DictReader(open(need(BREADTH))):
    keys.append((r["seqnames"], int(r["start"]), int(r["end"]))); breadth.append(int(r["breadth"]))
pos = {k: i for i, k in enumerate(keys)}
npk = len(keys); breadth = np.array(breadth)
strat = np.digitize(breadth, [1, 2, 3, 5, 9, 17])
print(f"{npk:,} peaks in the breadth table")

# ---- the copy-gain flag, for EVERY peak, per arm -------------------------------------------------
import pandas as pd
cc = pd.read_csv(need(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"))
meta = pd.read_csv(need(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"))
meta["tissue"] = (meta[CUR].fillna("").str.strip().replace("", pd.NA)
                  .fillna(meta["TissueType"].str.strip()))
cc["tissue"] = cc["Sample"].map(dict(zip(meta.Sample, meta.tissue)))
prof = list(csv.DictReader(open(need(f"{CNV}/cnv_persample_pseudobulk_v4.csv"))))
cols = [c for c in prof[0] if c not in ("coordkey", "seq", "start")]
gained = {}
for arm, (ct, ti) in ARMS.items():
    smp = set(cc.loc[(cc.celltype_v3 == ct) & (cc.tissue == ti), "Sample"])
    cs = [c for c in cols if c in smp]
    kk, vv = [], []
    for r in prof:
        x = [float(r[c]) for c in cs if r[c] not in ("", "NA")]
        if x: vv.append(float(np.mean(x))); kk.append((r["seq"], int(r["start"]) // BIN))
    v = np.array(vv); med = float(np.median(v)); mad = float(np.median(np.abs(v - med)) * 1.4826)
    thr = med + 3 * mad
    gained[arm] = {k for k, val in zip(kk, vv) if val > thr}
    peakflag = np.array([(c, s // BIN) in gained[arm] for c, s, _ in keys])
    print(f"  {arm:24} threshold {thr:+.4f}   {len(gained[arm]):>4} gained bins   "
          f"{peakflag.sum():>7,} of {npk:,} peaks flagged ({100*peakflag.mean():.1f}%)")
    gained[arm + "_peakmask"] = peakflag

# ---- foregrounds ---------------------------------------------------------------------------------
fg = {}
for arm in ARMS:
    for direction, fn in (("gained in tumour", "Tumour"), ("lost in tumour", "Normal")):
        d = pd.read_csv(need(f"{ANN}/Layer4b_{arm}_{fn}_DARs_annotated.csv"))
        idx = [pos.get((c, int(s), int(e))) for c, s, e in zip(d.seqnames, d.start, d.end)]
        fg[(arm, direction)] = np.array([i for i in idx if i is not None])

# ---- variants ------------------------------------------------------------------------------------
bystart = collections.defaultdict(list)
for (c, s, e), i in pos.items(): bystart[c].append((s, e, i))
for c in bystart: bystart[c].sort()
carry = {}
for tr, fn in TRAITS.items():
    m = np.zeros(npk, dtype=bool)
    for line in open(need(f"{VDIR}/{fn}")):
        p = line.split()
        if len(p) < 3: continue
        c, vs, ve = p[0], int(p[1]), int(p[2])
        for s, e, i in bystart.get(c, []):
            if s <= vs < e or s < ve <= e: m[i] = True
    carry[tr] = m

# ---- the test, run twice: full universe, then copy-clean universe ---------------------------------
def screen(fgidx, hm, universe):
    sm = np.zeros(npk, dtype=bool); sm[fgidx] = True
    sm &= universe
    obs = int((sm & hm).sum()); exp = 0.0
    draws = np.zeros(NPERM, dtype=np.int64)
    for s in np.unique(strat):
        st = (strat == s) & universe
        ns = int((st & sm).sum())
        if ns == 0: continue
        good = int((st & hm).sum()); tot = int(st.sum())
        if good == 0: continue
        exp += ns * good / tot
        draws += rng.hypergeometric(good, tot - good, min(ns, tot), size=NPERM)
    p = (1 + int((draws >= obs).sum())) / (NPERM + 1)
    return int(sm.sum()), obs, exp, (obs / exp if exp > 0 else float("nan")), p

allp = np.ones(npk, dtype=bool)
print(f"\n{'set':<46}{'trait':<15}{'universe':<12}{'n':>7}{'obs':>5}{'exp':>7}{'fold':>7}{'p':>10}")
for (arm, direction), idx in sorted(fg.items()):
    clean = ~gained[arm + "_peakmask"]
    for tr in TRAITS:
        for lab, uni in (("all peaks", allp), ("copy-clean", clean)):
            n, obs, exp, fold, p = screen(idx, carry[tr], uni)
            if obs == 0 and lab == "all peaks": break
            star = "  <-- headline" if (arm == "Luminal" and direction == "gained in tumour"
                                        and tr in ("fachal_ERpos", "fachal_strong")) else ""
            print(f"{arm + ' | ' + direction:<46}{tr:<15}{lab:<12}{n:>7,}{obs:>5}{exp:>7.2f}"
                  f"{fold:>7.2f}{p:>10.4f}{star}")
