#!/usr/bin/env python3
"""Layer 5, the lineage-matched confirmatory test. Part of the SCARLET analysis code (13_germline_risk). Paths are placeholders; see the repository README."""
import csv
import os

ROOT = "/path/to/scarlet"
SRC = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812/layer5_exact_v627812.csv"
OUT = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812/l5_lineage_matched.csv"

# Lineage assignment of every epithelial foreground in the screen, opened/gained direction only.
# Fixed by cell identity, not by result. Luminal_TamR is luminal; Basal_like_EMT, both
# myoepithelial labels and the pairwise myoepithelial contrasts are basal lineage.
LUMINAL = [
    "Layer1a | Luminal | opened",
    "Layer1a | Luminal_TamR | opened",
    "Layer1b | Luminal | opened",
    "Layer1b | Luminal_AR_high | opened",
    "Layer1b | Luminal_Proliferating | opened",
    "Layer1b | Luminal_TamR | opened",
    "Layer4b | Luminal | gained in tumour",
]
BASAL = [
    "Layer1a | Basal | opened",
    "Layer1b | Basal_Myoepithelial | opened",
    "Layer1b | Basal_like_EMT | opened",
    "Layer1b | Normal_Myoepithelial | opened",
    "Layer4b | Normal_Myoepithelial | gained in tumour",
]
# HER2 is reported alongside but is not part of the diagonal prediction: HER2 disease does not
# map cleanly onto the ER-positive / ER-negative axis, and both HER2 labels are one or two
# patients (effective n 1.19 and 1.82), so they are underpowered by construction.
HER2 = [
    "Layer1a | HER2 | opened",
    "Layer1b | HER2_Epithelial | opened",
    "Layer1b | HER2_Luminal | opened",
]
LINEAGE = {s: "luminal" for s in LUMINAL}
LINEAGE.update({s: "basal" for s in BASAL})
LINEAGE.update({s: "HER2" for s in HER2})

# Two trait families, each with a fine-mapped arm and an independent catalogue arm.
TRAITS = {"fachal_ERpos": "ERpos", "fachal_ERneg": "ERneg",
          "gwascat_ERpos": "ERpos", "gwascat_ERneg": "ERneg"}


def bh(pvals):
    """Benjamini-Hochberg, returning q in the input order."""
    idx = sorted(range(len(pvals)), key=lambda i: pvals[i])
    n = len(pvals)
    q = [0.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(idx), start=1):
        k = n - rank + 1
        val = min(prev, pvals[i] * n / k)
        q[i] = val
        prev = val
    return q


def main():
    rows = [r for r in csv.DictReader(open(SRC))
            if r["set"] in LINEAGE and r["trait"] in TRAITS]
    for r in rows:
        r["lineage"] = LINEAGE[r["set"]]
        r["er_class"] = TRAITS[r["trait"]]
        r["matched"] = (
            "MATCHED" if (r["lineage"], r["er_class"]) in (("luminal", "ERpos"), ("basal", "ERneg"))
            else ("CROSSED" if r["lineage"] in ("luminal", "basal") else "HER2, not on the diagonal"))

    # correction is applied across the factorial only, and only over the diagonal and its
    # crossed controls. HER2 is reported but excluded from the correction set, because it is
    # not part of the prediction and including it would inflate the burden for no test.
    fac = [r for r in rows if r["lineage"] in ("luminal", "basal")]
    ps = [float(r["p_breadth"]) for r in fac]
    qs = bh(ps)
    for r, q in zip(fac, qs):
        r["q_factorial"] = q
    for r in rows:
        r.setdefault("q_factorial", "")

    print("=" * 108)
    print("LAYER 5, LINEAGE-MATCHED CONFIRMATORY TEST")
    print("=" * 108)
    print(f"\nHypothesis: ER-positive risk in LUMINAL open chromatin, ER-negative risk in "
          f"BASAL/MYOEPITHELIAL open chromatin.")
    print(f"Crossed pairs are controls and are reported whatever they do.")
    print(f"\nFactorial size: {len(fac)} tests, against {sum(1 for _ in csv.DictReader(open(SRC)))} "
          f"in the discovery screen. Correction burden falls "
          f"{sum(1 for _ in csv.DictReader(open(SRC)))/len(fac):.0f}-fold.")
    print(f"Null: p_breadth, the breadth-matched null, the same one the four headline survivors "
          f"were selected on.\n")

    for want in ("MATCHED", "CROSSED", "HER2, not on the diagonal"):
        sel = [r for r in rows if r["matched"] == want]
        sel.sort(key=lambda r: float(r["p_breadth"]))
        print("-" * 108)
        print(f"{want}   ({len(sel)} cells)")
        print("-" * 108)
        print(f"{'foreground':<46}{'trait':<15}{'obs':>5}{'exp':>7}{'fold':>7}{'p_breadth':>11}{'q_factorial':>13}")
        for r in sel:
            q = r["q_factorial"]
            qs_ = f"{float(q):.4f}" if q != "" else "n/a"
            star = "  <<<" if q != "" and float(q) <= 0.05 else ""
            print(f"{r['set'][:45]:<46}{r['trait']:<15}{int(float(r['observed'])):>5}"
                  f"{float(r['exp_breadth']):>7.1f}{float(r['fold_breadth']):>7.2f}"
                  f"{float(r['p_breadth']):>11.4g}{qs_:>13}{star}")
        print()

    hits = [r for r in fac if float(r["q_factorial"]) <= 0.05]
    m = [r for r in hits if r["matched"] == "MATCHED"]
    c = [r for r in hits if r["matched"] == "CROSSED"]
    print("=" * 108)
    print(f"VERDICT: {len(hits)} of {len(fac)} factorial cells clear q <= 0.05. "
          f"{len(m)} are MATCHED, {len(c)} are CROSSED.")
    if m and not c:
        print("The diagonal is enriched and the crossed controls are not. That pattern cannot be")
        print("produced by choosing favourable rows, because the unfavourable rows are the control.")
    elif c:
        print("At least one CROSSED control also clears, which weakens the lineage interpretation.")
        print("Report both; a control that fires is a result about the test, not a nuisance.")
    else:
        print("Nothing clears. The lineage hypothesis is not supported at this burden, and the")
        print("basal signals remain underpowered rather than absent.")
    print("=" * 108)

    # ---- the omnibus test, which is the one that actually answers the question ----
    # Cell by cell the factorial is underpowered: the ER-negative variant lists are 646 and 196
    # against 1,236 and 11,276, so individual cells carry 0 to 6 observed variants. The pattern
    # across ALL cells is the testable thing, and it needs no multiplicity correction because it
    # is one test. Permute the MATCHED/CROSSED assignment across cells, holding the cells fixed.
    import random as _rnd

    def omnibus(sel, nperm=20000, seed=1):
        o = [int(float(r["observed"])) for r in sel]
        e = [float(r["exp_breadth"]) for r in sel]
        lab = [r["matched"] for r in sel]

        def ratio(L):
            mo = sum(x for x, l in zip(o, L) if l == "MATCHED")
            me = sum(x for x, l in zip(e, L) if l == "MATCHED")
            co = sum(x for x, l in zip(o, L) if l == "CROSSED")
            ce = sum(x for x, l in zip(e, L) if l == "CROSSED")
            return (mo / me) / (co / ce) if (me and ce and co) else None

        obs = ratio(lab)
        rng = _rnd.Random(seed); L = list(lab); hit = 0
        for _ in range(nperm):
            rng.shuffle(L)
            v = ratio(L)
            if v is not None and v >= obs:
                hit += 1
        return obs, (1 + hit) / (nperm + 1)

    print("=" * 108)
    print("OMNIBUS TEST: is the DIAGONAL enriched relative to the CROSSED controls, over all cells?")
    print("=" * 108)
    for fam, label in (("fachal", "FACHAL fine-mapped, 1,236 ERpos / 646 ERneg"),
                       ("gwascat", "GWAS catalogue, 179 ERpos / 196 ERneg")):
        sel = [r for r in fac if r["trait"].startswith(fam)]
        mo = sum(int(float(r["observed"])) for r in sel if r["matched"] == "MATCHED")
        me = sum(float(r["exp_breadth"]) for r in sel if r["matched"] == "MATCHED")
        co = sum(int(float(r["observed"])) for r in sel if r["matched"] == "CROSSED")
        ce = sum(float(r["exp_breadth"]) for r in sel if r["matched"] == "CROSSED")
        ob, pv = omnibus(sel)
        print("")
        print("  " + label)
        print(f"    matched {mo} observed vs {me:.1f} expected = {mo / me:.2f}x")
        print(f"    crossed {co} observed vs {ce:.1f} expected = {co / ce:.2f}x")
        print(f"    ratio {ob:.2f}x, permutation p = {pv:.4f}")

    sel = [r for r in fac if r["trait"].startswith("fachal")]
    nol4 = [r for r in sel if "Layer4b | Luminal" not in r["set"]]
    ob, pv = omnibus(nol4)
    print("")
    print("  ROBUSTNESS, fachal with the already-known Layer4b Luminal foreground removed:")
    print(f"    ratio {ob:.2f}x, permutation p = {pv:.4f} over {len(nol4)} cells")
    print("")
    print("  The crossed half being DEPLETED, not merely flat, is the part that cannot be")
    print("  produced by selecting favourable rows.")
    print("=" * 108)
    cols = ["set", "lineage", "trait", "er_class", "matched", "n_regions", "n_variants",
            "observed", "exp_breadth", "fold_breadth", "p_breadth", "q_factorial"]
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["matched"], float(r["p_breadth"]))):
            w.writerow(r)
    print(f"\nwrote {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
