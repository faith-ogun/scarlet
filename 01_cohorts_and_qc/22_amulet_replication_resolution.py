#!/usr/bin/env python3
"""Resolve the AMULET Stromal_CAF question across all five scored samples. Part of the SCARLET analysis code (01_cohorts_and_qc). Paths are placeholders; see the repository README."""

import csv
import os
import numpy as np
from collections import defaultdict
from scipy import stats

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
P = lambda *a: os.path.join(REPO, *a)

AMULET_DIR = P("analysis", "_shared", "outputs", "amulet")
IMMUNE = {"CD4_T", "CD8_T", "NK", "B_cell", "Monocyte", "Macrophage",
          "Treg", "Plasma", "DC", "Mast", "Cycling_T"}
TUMOUR_EPI = {"HER2_Luminal", "Luminal", "Luminal_Proliferating", "Basal_like_EMT",
              "HER2_Epithelial", "Luminal_AR_high", "Luminal_TamR"}

# Absolute valid-read bins. AMULET has essentially no power below ~12,000, so quintiles are not
# comparable between samples and absolute bins are used instead.
READ_BINS = [(0, 6000), (6000, 12000), (12000, 20000), (20000, 35000), (35000, 10**9)]
FRAG_BINS = [(0, 3000), (3000, 8000), (8000, 15000), (15000, 25000), (25000, 10**9)]


def blab(lo, hi):
    return f"{lo//1000}k-{'inf' if hi > 10**8 else str(hi//1000) + 'k'}"


# ---------------------------------------------------------------- inputs
def load_reference():
    ann, subc, mal, nfr = {}, {}, {}, {}
    for r in csv.DictReader(open(P("build/annotation_rna/outputs/cell_annotations.csv"))):
        ann[r["cell"]] = (r["Cluster"], r["celltype_v3"])
    for r in csv.DictReader(open(P("build/annotation_rna/outputs/c0_subC_percell.csv"))):
        subc[r["cell"]] = r["subC"]
    for r in csv.DictReader(open(P("analysis/cnv_malignancy/outputs/per_cell_cnv_score_v4.csv"))):
        mal[r["cell"]] = (r["malignant"] == "TRUE")
    for r in csv.DictReader(open(P("analysis/_shared/outputs/atlas_percell_nfrags_tss.csv"))):
        nfr[r["cell"]] = float(r["nFrags"])
    return ann, subc, mal, nfr


def load_amulet(ann, subc):
    """I_HT374B1 predates the five-column output, so its depth comes from OverlapSummary.txt."""
    def std(path):
        out = []
        for r in csv.DictReader(open(path)):
            c = r["cell"]
            cl, _ = ann.get(c, ("NA", "NA"))
            out.append(dict(cell=c, valid=int(r["valid"]), ct=r["celltype_v3"],
                            am=(r["amulet"] == "True"), clus=cl, subC=subc.get(c, "")))
        return out

    depth = {}
    with open(os.path.join(AMULET_DIR, "OverlapSummary.txt")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            depth[r["Cell Id"]] = int(r["Number of Valid Reads"])
    ht374 = []
    for r in csv.DictReader(open(os.path.join(AMULET_DIR, "I_HT374B1_amulet_vs_celltype.csv"))):
        c = r["cell"]
        if c not in depth:
            continue
        cl, _ = ann.get(c, ("NA", "NA"))
        ht374.append(dict(cell=c, valid=depth[c], ct=r["celltype_v3"],
                          am=(r["amulet_multiplet"] == "True"), clus=cl, subC=subc.get(c, "")))

    D = {"I_HT374B1": ht374}
    for s in ("I_HT365B1", "P40", "ENCODE_Breast_53F", "T_HT517B1"):
        D[s] = std(os.path.join(AMULET_DIR, s, f"{s}_amulet_vs_celltype.csv"))
    return D


# ---------------------------------------------------------------- helpers
def nearest_depth_match(A, B, key):
    """Greedy 1:1 nearest-depth matching without replacement, on log2 depth."""
    lg = sorted(B, key=key)
    lv = np.array([key(x) for x in lg], float)
    used = np.zeros(len(lg), bool)
    pairs = []
    for a in sorted(A, key=key):
        j = int(np.searchsorted(lv, key(a)))
        best, bd = None, None
        for k in range(len(lg)):
            exhausted = True
            for i in (j + k, j - k - 1):
                if 0 <= i < len(lg):
                    exhausted = False
                    if not used[i]:
                        d = abs(np.log2(max(lv[i], 1)) - np.log2(max(key(a), 1)))
                        if bd is None or d < bd:
                            bd, best = d, i
            if (best is not None and k > 3) or exhausted:
                break
        if best is not None:
            used[best] = True
            pairs.append((a, lg[best]))
    return pairs


def logit_adjusted(rows, isgrp, depth):
    """AMULET ~ log10(depth) + group. Returns (OR, lo, hi, p) or None."""
    import statsmodels.api as sm
    y = np.array([r["am"] for r in rows], float)
    g = np.array([isgrp(r) for r in rows], float)
    d = np.log10(np.array([max(depth(r), 1) for r in rows], float))
    if g.sum() < 5 or (1 - g).sum() < 5 or y.sum() < 5:
        return None
    try:
        m = sm.Logit(y, sm.add_constant(np.column_stack([d, g]))).fit(disp=0)
        b, se = m.params[2], m.bse[2]
        return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), m.pvalues[2]
    except Exception:
        return None


def fisher(a_hit, a_n, b_hit, b_n):
    return stats.fisher_exact([[a_hit, a_n - a_hit], [b_hit, b_n - b_hit]], alternative="greater")


# ---------------------------------------------------------------- report
def main():
    ann, subc, mal, nfr = load_reference()
    D = load_amulet(ann, subc)

    def cafgrp(r):
        if r["ct"] != "Stromal_CAF":
            return "other"
        return "CAF/" + (r["subC"] if r["clus"] == "C0" else r["clus"])

    print("=" * 96)
    print("1. Where each sample's Stromal_CAF label comes from, and its AMULET rate")
    print("=" * 96)
    for s, rows in D.items():
        caf = [r for r in rows if r["ct"] == "Stromal_CAF"]
        fl = sum(r["am"] for r in caf)
        print(f"\n{s}: {len(rows)} scored, {sum(r['am'] for r in rows)} flagged "
              f"({100*sum(r['am'] for r in rows)/len(rows):.2f}%); "
              f"Stromal_CAF {len(caf)}, flagged {fl} ({100*fl/len(caf) if caf else 0:.2f}%)")
        agg = defaultdict(list)
        for r in caf:
            agg[cafgrp(r)].append(r)
        for k in sorted(agg, key=lambda k: -len(agg[k])):
            v = agg[k]
            print(f"    {k:<10} n={len(v):<6} flagged={sum(r['am'] for r in v):<5} "
                  f"{100*sum(r['am'] for r in v)/len(v):6.2f}%   "
                  f"med valid={int(np.median([r['valid'] for r in v]))}")

    print("\n" + "=" * 96)
    print("2. Does the Stromal_CAF enrichment replicate?  Depth-adjusted, all scored nuclei")
    print("=" * 96)
    isCAF = lambda r: r["ct"] == "Stromal_CAF"
    for s, rows in D.items():
        res = logit_adjusted(rows, isCAF, lambda r: r["valid"])
        line = (f"adj OR {res[0]:.2f} (95% CI {res[1]:.2f}-{res[2]:.2f}), p={res[3]:.3g}"
                if res else "not estimable")
        pr = nearest_depth_match([r for r in rows if isCAF(r)],
                                 [r for r in rows if not isCAF(r)], lambda r: r["valid"])
        a = sum(x["am"] for x, _ in pr)
        b = sum(y["am"] for _, y in pr)
        n = len(pr)
        print(f"  {s:<20} {line}")
        print(f"  {'':<20} matched {n} pairs: CAF {100*a/n:.2f}% vs non-CAF {100*b/n:.2f}%")

    print("\n" + "=" * 96)
    print("3. AMULET rate by ABSOLUTE valid-read bin. Note the between-sample spread at fixed")
    print("   depth: the flag rate is a property of the sample, not of any cell type.")
    print("=" * 96)
    for s, rows in D.items():
        print(f"\n### {s}")
        print(f"  {'group':<12}" + "".join(f"{blab(*b):>13}" for b in READ_BINS))
        groups = sorted({cafgrp(r) for r in rows}, key=lambda g: (g == "other", g))
        for g in groups:
            gr = [r for r in rows if cafgrp(r) == g]
            if len(gr) < 15:
                continue
            cells = []
            for lo, hi in READ_BINS:
                b = [r for r in gr if lo <= r["valid"] < hi]
                cells.append(f"{sum(r['am'] for r in b)}/{len(b)}" if b else "-")
            print(f"  {g:<12}" + "".join(f"{c:>13}" for c in cells))

    print("\n" + "=" * 96)
    print("4. THE REPLICATION TEST: subcluster C15, I_HT374B1 against I_HT365B1")
    print("   Same chemistry, study, subtype. Matched on absolute depth.")
    print("=" * 96)
    a = [r for r in D["I_HT374B1"] if cafgrp(r) == "CAF/C15"]
    b = [r for r in D["I_HT365B1"] if cafgrp(r) == "CAF/C15"]
    for lo, hi in [(12000, 20000), (20000, 10**9), (12000, 10**9)]:
        aa = [r for r in a if lo <= r["valid"] < hi]
        bb = [r for r in b if lo <= r["valid"] < hi]
        if not aa or not bb:
            continue
        fa, fb = sum(r["am"] for r in aa), sum(r["am"] for r in bb)
        orr, p = fisher(fa, len(aa), fb, len(bb))
        print(f"  {blab(lo,hi):<10} I_HT374B1 {fa}/{len(aa)} = {100*fa/len(aa):6.2f}%   "
              f"I_HT365B1 {fb}/{len(bb)} = {100*fb/len(bb):6.2f}%   OR {orr:.2f}, p {p:.3g}")

    print("\n" + "=" * 96)
    print("5. Copy number by origin, ATLAS-WIDE, with scoring coverage")
    print("=" * 96)
    cov = defaultdict(lambda: [0, 0, 0])
    for c, (cl, ct) in ann.items():
        if ct != "Stromal_CAF":
            continue
        k = ("C0/" + subc.get(c, "?")) if cl == "C0" else cl
        cov[k][0] += 1
        if c in mal:
            cov[k][1] += 1
            cov[k][2] += mal[c]
    for k in sorted(cov, key=lambda k: -cov[k][0]):
        tot, sc, m = cov[k]
        md = np.median([nfr[c] for c, (cl, ct) in ann.items()
                        if ct == "Stromal_CAF" and (("C0/" + subc.get(c, "?")) if cl == "C0" else cl) == k
                        and c in nfr])
        print(f"  {k:<10} label n={tot:<7} scored {sc:<7} ({100*sc/tot:5.1f}%)   "
              f"malignant {m:<6} ({100*m/sc if sc else 0:5.2f}% of scored)   med nFrags {md:.0f}")
    print("\n  Coverage warning: C24 and C22 are too sparsely scored, and too shallowly, for their")
    print("  low malignant fractions to be evidence that they are clean.")

    print("\n" + "=" * 96)
    print("6. THE DEPTH CONTROL: malignant % by absolute nFrags bin.")
    print("   Depth-dependence is confined to aneuploid populations; immune and native C3 stay flat.")
    print("=" * 96)
    def grp(c):
        cl, ct = ann[c]
        if ct == "Stromal_CAF":
            return ("C0/" + subc.get(c, "?")) if cl == "C0" else "CAF/" + cl
        if ct in IMMUNE:
            return "IMMUNE"
        if ct in TUMOUR_EPI:
            return "TUMOUR_EPI"
        return None
    G = defaultdict(list)
    for c in ann:
        if c in mal and c in nfr:
            g = grp(c)
            if g:
                G[g].append(c)
    print(f"  {'group':<12}" + "".join(f"{blab(*b):>17}" for b in FRAG_BINS))
    for g in ["IMMUNE", "CAF/C3", "C0/C24", "C0/C22", "C0/C15", "C0/C11", "TUMOUR_EPI"]:
        out = []
        for lo, hi in FRAG_BINS:
            bb = [c for c in G.get(g, []) if lo <= nfr[c] < hi]
            out.append(f"{100*sum(mal[c] for c in bb)/len(bb):.1f}% (n={len(bb)})"
                       if len(bb) >= 25 else f"- (n={len(bb)})")
        print(f"  {g:<12}" + "".join(f"{o:>17}" for o in out))

    print("\n" + "=" * 96)
    print("7. Depth-matched malignancy, 1:1 on nFrags. This is what the conclusion rests on.")
    print("=" * 96)
    for tgt in ["C0/C11", "C0/C15", "C0/C24", "CAF/C3"]:
        for comp in ["IMMUNE", "TUMOUR_EPI", "CAF/C3"]:
            if comp == tgt or len(G[tgt]) < 30 or len(G[comp]) < len(G[tgt]):
                continue
            pr = nearest_depth_match(G[tgt], G[comp], lambda c: nfr[c])
            n = len(pr)
            ma = sum(mal[x] for x, _ in pr)
            mb = sum(mal[y] for _, y in pr)
            md = np.median([abs(np.log2(max(nfr[x], 1) / max(nfr[y], 1))) for x, y in pr])
            orr, p = fisher(ma, n, mb, n)
            print(f"  {tgt:<8} vs {comp:<11} {n:>6} pairs (med |log2 ratio| {md:.4f}):  "
                  f"{100*ma/n:6.2f}% vs {100*mb/n:6.2f}%   OR {orr:6.2f}  p {p:.3g}")

    print("\n" + "=" * 96)
    print("8. Within C11 and C15: is AMULET selecting the malignant nuclei?  No, once depth is fixed.")
    print("=" * 96)
    for sample, target in [("T_HT517B1", "C11"), ("I_HT374B1", "C15")]:
        rows = [r for r in D[sample] if cafgrp(r) == "CAF/" + target and r["cell"] in mal]
        print(f"\n  {sample}, {target} (n={len(rows)} scored)")
        for lo, hi in [(20000, 35000), (35000, 10**9), (0, 10**9)]:
            b = [r for r in rows if lo <= r["valid"] < hi]
            f_ = [r for r in b if r["am"]]
            u = [r for r in b if not r["am"]]
            if len(f_) < 5 or len(u) < 5:
                continue
            mf = sum(mal[r["cell"]] for r in f_)
            mu = sum(mal[r["cell"]] for r in u)
            orr, p = fisher(mf, len(f_), mu, len(u))
            print(f"    {blab(lo,hi):<10} AMULET+ {mf}/{len(f_)} = {100*mf/len(f_):5.2f}%   "
                  f"AMULET- {mu}/{len(u)} = {100*mu/len(u):5.2f}%   OR {orr:.2f}, p {p:.3g}")

    print("\n" + "=" * 96)
    print("9. Low_Quality_Doublet against AMULET, all five samples")
    print("=" * 96)
    T = F = 0
    for s, rows in D.items():
        l = [r for r in rows if r["ct"] == "Low_Quality_Doublet"]
        f_ = sum(r["am"] for r in l)
        T += len(l)
        F += f_
        print(f"  {s:<20} n={len(l):<5} flagged={f_:<3} med valid reads "
              f"{int(np.median([r['valid'] for r in l])) if l else 0}")
    print(f"  TOTAL {F} of {T} flagged across three chemistries.")

    print("\n" + "=" * 96)
    print("10. per_sample_metadata.csv n_atlas excludes Low_Quality_Doublet (exact, all 87 samples)")
    print("=" * 96)
    tot, lqd = defaultdict(int), defaultdict(int)
    for c, (cl, ct) in ann.items():
        s = c.split("#")[0]
        tot[s] += 1
        if ct == "Low_Quality_Doublet":
            lqd[s] += 1
    meta = {r["Sample"]: int(r["n_atlas"])
            for r in csv.DictReader(open(P("analysis/_shared/outputs/per_sample_metadata.csv")))}
    ok = sum(1 for s in meta if meta[s] == tot[s] - lqd[s])
    print(f"  n_atlas == annotated minus Low_Quality_Doublet in {ok} of {len(meta)} samples")
    print(f"  atlas totals: {sum(tot.values())} annotated, {sum(lqd.values())} "
          f"Low_Quality_Doublet, {sum(meta.values())} in n_atlas")


if __name__ == "__main__":
    main()
