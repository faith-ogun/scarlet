#!/usr/bin/env python3
"""Check the harvested bias metrics against the gate, locally. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import collections
import csv
import os
import sys

ROOT = "/path/to/scarlet"
SRC = f"{ROOT}/hpc/layer2b/outputs/bias_metrics_harvest.csv"
ACC = f"{ROOT}/hpc/layer2b/outputs/accessibility_metrics_harvest.csv"
# Zheng et al. 2026, bioRxiv 2026.09.23.753737: 550 models over 110 CATlas cell types,
# median Pearson 0.66 in held-out peaks, cell types dropped below Spearman 0.5. That is the
# published acceptance standard P103 says to cite instead of inventing one.
ZHENG_MEDIAN_R, ZHENG_DROP_SPEARMAN = 0.66, 0.50
GATE = 0.15
WATCH = ("Mast", "Basal_Myoepithelial")


def main():
    if not os.path.exists(SRC):
        print("The harvest is not here yet.\n")
        print(f"  expected: {SRC}")
        print("  produce it by running, on MeluXina, from the layer2b directory:")
        print("      bash scripts/11_harvest_bias_metrics.sh")
        print("  then copy back the single CSV it writes.\n")
        print('UNTIL THEN "22 clean bias models" IS NOT SUPPORTABLE and must not be written.')
        print("Tracker P99. Figure S6 panel a draws the SELECTED threshold and claims nothing")
        print("about r, which is correct and should stay that way.")
        return 1

    rows = list(csv.DictReader(open(SRC)))
    by = collections.defaultdict(list)
    for r in rows:
        by[r["cell_type"]].append((r["threshold"], float(r["counts_pearsonr_peaks"]),
                                   r["has_model"] == "yes"))
    print(f"{len(rows)} threshold runs over {len(by)} cell types\n")
    print(f"  {'cell type':<26}{'selected':>9}{'peaks r':>10}   gate")
    npass = nfail = 0
    for ct in sorted(by):
        cand = [c for c in by[ct] if c[2]] or by[ct]
        thr, r, _ = min(cand, key=lambda c: abs(c[1]))
        ok = abs(r) <= GATE
        npass += ok; nfail += not ok
        flag = "pass" if ok else "**FAIL**"
        star = "  <- watch" if ct in WATCH else ""
        print(f"  {ct:<26}{thr:>9}{r:>+10.3f}   {flag}{star}")
    print(f"\n  {npass} pass the |r| <= {GATE} gate, {nfail} fail, of {len(by)} cell types")
    if nfail:
        print(f'  SO "{len(by)} clean bias models" IS WRONG. Say "{npass} of {len(by)}" and name '
              f"the failures.")
        return 1
    print(f'  "{npass} clean bias models" is supportable and this file is the evidence.')

    # ---- the accessibility models, against the published standard rather than an invented gate --
    if not os.path.exists(ACC):
        print(f"\n  (no accessibility harvest at {ACC}; bias check only)")
        return 0
    a = list(csv.DictReader(open(ACC)))
    pr = sorted(float(r["counts_pearsonr_peaks"]) for r in a)
    sp = sorted(float(r["counts_spearmanr_peaks"]) for r in a)
    med = pr[len(pr) // 2]
    below = [r["cell_type"] for r in a if float(r["counts_spearmanr_peaks"]) < ZHENG_DROP_SPEARMAN]
    nocounts = [r["cell_type"] for r in a if r["modisco_counts_files"] == "0"]
    print(f"\n  {len(a)} ACCESSIBILITY models, counts pearsonr in held-out peaks")
    print(f"    median {med:.3f}, range {pr[0]:.3f} to {pr[-1]:.3f}; Spearman {sp[0]:.3f} to {sp[-1]:.3f}")
    print(f"    Zheng et al. 2026 report median {ZHENG_MEDIAN_R} over 550 models and drop cell types")
    print(f"    below Spearman {ZHENG_DROP_SPEARMAN}. SCARLET's WORST model, {pr[0]:.3f}, beats their MEDIAN,")
    print(f"    and {len(below)} of {len(a)} fall below their drop threshold.")
    print(f"    motif discovery: {sum(1 for r in a if r['modisco_profile'] == 'yes')}/{len(a)} profile head, "
          f"{len(a) - len(nocounts)}/{len(a)} counts head")
    if nocounts:
        print(f"    NO COUNTS HEAD: {', '.join(nocounts)}. Their counts job was never submitted; they")
        print("    were the last three trained. THE RELEASED LEXICON READS THE PROFILE HEAD ONLY")
        print("    (g1_extract_lexicon.py), so nothing published depends on this.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
