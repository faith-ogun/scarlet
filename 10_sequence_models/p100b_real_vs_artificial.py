#!/usr/bin/env python3
"""Part 3: do the real motifs carry more DeepLIFT contribution than the artificial controls?. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import glob
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = "/path/to/scarlet"
OUT = f"{ROOT}/analysis/layer2b_grammar/outputs"
SRC = f"{OUT}/p100_scan"
DST = f"{OUT}/p100_real_vs_artificial.csv"

# Filled in from the first complete run and asserted on every run after it, so a silent change in
# the scan, the library or the attribution cannot pass unnoticed. House rule, 2 October 2026.
RECORDED = {'n_pairs': 234, 'median_diff': 0.1093, 'p_paired': 2.564e-26,
            'p_flank': 0.7921, 'n_favouring': 191, 'retained': 0.4474,
            'retained_balanced': 0.2290, 'n_balanced': 168,
            'p_within_parent': 3.25e-10, 'n_within_parent': 166}


def main():
    files = sorted(glob.glob(f"{SRC}/*.csv"))
    if not files:
        sys.exit(f"no scan output in {SRC}; job 5284155 writes outputs/p100/ on MeluXina, "
                 f"copy it down with\n  scp -r meluxina:/path/to/project/layer2b/"
                 f"outputs/p100/ {SRC}/")
    d = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    cts = sorted(d.cell_type.unique())
    print(f"{len(files)} cell types scored, {len(d):,} motifs "
          f"({(d.kind == 'real').sum():,} real, {(d.kind == 'artificial').sum():,} artificial)")
    if len(cts) < 22:
        print(f"  WARNING: {len(cts)} of 22 cell types present, {sorted(set())}")

    real = d[d.kind == "real"].set_index("motif")
    art = d[d.kind == "artificial"]

    # ---- pair every real motif with the mean of its own artificial children ---------------------
    rows = []
    for parent, g in art.groupby("parent"):
        if parent not in real.index:
            continue
        r = real.loc[parent]
        rows.append(dict(parent=parent, cell_type=r.cell_type, length=int(r.length),
                         n_children=len(g),
                         real=float(r.contrib_z), art=float(g.contrib_z.mean()),
                         real_flank=float(r.contrib_flank_z),
                         art_flank=float(g.contrib_flank_z.mean())))
    p = pd.DataFrame(rows)
    if p.empty:
        sys.exit("no parent has both a real score and an artificial child")
    print(f"{len(p):,} paired comparisons over {p.cell_type.nunique()} cell types, "
          f"{p.n_children.sum():,} artificial motifs\n")

    def paired(a, b, label):
        diff = a - b
        w = stats.wilcoxon(a, b, alternative="greater", zero_method="wilcox")
        print(f"  {label:<28} real {np.median(a):+.3f}  artificial {np.median(b):+.3f}  "
              f"median difference {np.median(diff):+.3f}")
        print(f"  {'':<28} {int((diff > 0).sum())} of {len(diff)} pairs favour the real motif, "
              f"signed-rank p = {w.pvalue:.3g}")
        return float(np.median(diff)), float(w.pvalue), int((diff > 0).sum())

    print("MATCHED WINDOW, the attribution under the motif itself")
    md, mp, mn = paired(p.real.values, p.art.values, "contribution (z)")
    print("\nSHIFTED FLANK, the control on the test")
    fd, fp, fn = paired(p.real_flank.values, p.art_flank.values, "contribution (z)")

    # ---- unpaired, restricted to the covered parents so length is not the thing being measured --
    cov = set(p.parent)
    ru = real.loc[sorted(cov)].contrib_z.values
    au = art[art.parent.isin(cov)].contrib_z.values
    u = stats.mannwhitneyu(ru, au, alternative="greater")
    print(f"\nUNPAIRED, covered parents only: {len(ru)} real against {len(au)} artificial, "
          f"rank-sum p = {u.pvalue:.3g}")

    # ---- how much of the attribution survives scrambling, which is the number that must not be
    # replaced by the word "most". Each side is measured against ITS OWN flank, so the comparison
    # is of enrichment over local background and not of two raw levels.
    er = float(p.real.median() - p.real_flank.median())
    ea = float(p.art.median() - p.art_flank.median())
    retained = ea / er if er > 0 else float("nan")
    print(f"\n  enrichment over the motif's own shifted flank")
    print(f"    real motifs        {p.real.median():+.3f} - {p.real_flank.median():+.3f} "
          f"= {er:+.3f}")
    print(f"    artificial motifs  {p.art.median():+.3f} - {p.art_flank.median():+.3f} "
          f"= {ea:+.3f}")
    print(f"    **a composition-matched fake retains {retained:.1%} of the real enrichment**, so "
          f"column order\n    and orientation account for the other {1-retained:.1%}")

    got = dict(n_pairs=len(p), median_diff=round(md, 4), p_paired=float(f"{mp:.4g}"),
               p_flank=float(f"{fp:.4g}"), n_favouring=mn, retained=round(retained, 4))

    verdict = (f"THE LEXICON IS NOT A COMPOSITION ARTEFACT, BUT COMPOSITION IS NOT NOTHING EITHER.\n"
               f"  Scrambling a motif's column order while holding its length, GC content and\n"
               f"  per-column information content exactly fixed costs it {1-retained:.0%} of its "
               f"enrichment over\n  local background, signed-rank p = {mp:.3g} over {len(p)} pairs, "
               f"{mn} of {len(p)} favouring the real\n  motif. The remaining {retained:.0%} is what "
               f"a reviewer asking the composition question is\n  entitled to, and it is now a "
               f"measured number rather than an unanswered objection."
               if mp < 0.05 else
               f"NO DIFFERENCE DETECTED, p = {mp:.3g}. An artificial motif of the same composition\n"
               f"  attracts as much attribution as the real one, so the lexicon cannot be claimed to\n"
               f"  be reading binding syntax rather than base composition.")
    print(f"\n  {verdict}")
    if fp < 0.05:
        print(f"\n  CAUTION: the shifted flank ALSO separates, p = {fp:.3g}. Some of the matched-window\n"
              f"  difference is regional and not positional, and the headline must be read down.")

    # ---- WHY A FAKE RETAINS ANYTHING AT ALL, which the headline alone does not explain --------
    # A recombinant keeps two INTACT RUNS of its parent's columns. Cut near the edge and one run is
    # almost the whole motif, so the "fake" is barely fake; cut at the centre and the syntax is
    # genuinely destroyed. If that is what drives the residual, retention must fall as the cut
    # becomes more balanced. The prediction follows from the construction, so it could have been
    # stated in advance, but it was NOT pre-registered and is reported as a decomposition of the
    # headline rather than as a replacement for it.
    meta = pd.read_csv(f"{OUT}/p100_artificial_motifs.csv")
    aa = (d[d.kind == "artificial"].drop(columns=["parent"])
          .merge(meta, left_on="motif", right_on="artificial"))
    aa["enrich"] = aa.contrib_z - aa.contrib_flank_z
    aa["balance"] = np.minimum(aa.cut, aa.length_y - aa.cut) / (aa.length_y / 2)
    rr = real.contrib_z - real.contrib_flank_z
    aa["real_enrich"] = aa.parent.map(rr)
    aa["retained"] = aa.enrich / aa.real_enrich
    aa = aa[(aa.real_enrich > 0.05) & np.isfinite(aa.retained)].copy()

    print(f"\n  WHERE THE RETAINED {retained:.0%} COMES FROM, {len(aa)} recombinants")
    print("    balance 0 = cut at the edge, one nearly-intact run survives;  1 = cut dead centre")
    aa["q"] = pd.qcut(aa.balance, 4, labels=False, duplicates="drop")
    for _, g in aa.groupby("q", observed=True):
        print(f"      balance {g.balance.min():.2f}-{g.balance.max():.2f}  n={len(g):>3}  "
              f"median retained {g.retained.median():6.1%}")
    rho = stats.spearmanr(aa.balance, aa.retained)
    print(f"      Spearman rho = {rho.statistic:+.3f}, p = {rho.pvalue:.3g}")

    # within parent, so length, GC and information content are identical by construction
    diffs = []
    for _, g in aa.groupby("parent"):
        if len(g) < 2:
            continue
        g = g.sort_values("balance")
        if g.iloc[-1].balance - g.iloc[0].balance < 0.1:
            continue
        diffs.append(g.iloc[0].retained - g.iloc[-1].retained)
    diffs = np.array(diffs)
    wp = stats.wilcoxon(diffs, alternative="greater")
    print(f"\n    WITHIN PARENT, {len(diffs)} parents whose children differ in cut balance by >0.1")
    print(f"      edge-cut child retains {np.median(diffs):+.1%} more than its own centre-cut sibling")
    print(f"      {int((diffs > 0).sum())} of {len(diffs)} in the predicted direction, "
          f"signed-rank p = {wp.pvalue:.3g}")
    print("      length, GC and information content are identical inside a parent, so this is the")
    print("      cut position alone and nothing else")

    bal = aa[aa.balance >= 0.80]
    rb = float(bal.retained.median())
    print(f"\n    PROPERLY DISRUPTED ONLY, cut within 20% of centre, n = {len(bal)}")
    print(f"      median retained {rb:.1%}, against {aa.retained.median():.1%} over all recombinants")
    print(f"\n    READING. The headline {retained:.0%} is an UPPER BOUND on the composition")
    print(f"    contribution, diluted by recombinants that barely changed anything. On the")
    print(f"    recombinants that genuinely destroy the syntax, composition accounts for about")
    print(f"    {rb:.0%} and column order and orientation for the other {1-rb:.0%}.")
    print("    The control should have required a balanced cut; it did not, and this is the cost.")

    got.update(retained_balanced=round(rb, 4), n_balanced=len(bal),
               p_within_parent=float(f"{wp.pvalue:.3g}"), n_within_parent=len(diffs))

    if RECORDED:
        bad = {k: (v, got.get(k)) for k, v in RECORDED.items()
               if not np.isclose(v, got.get(k, np.nan), rtol=2e-2, atol=1e-6)}
        if bad:
            sys.exit(f"drift against the recorded result: {bad}")
        print("\n  matches the recorded result")
    else:
        print(f"\n  NOT YET RECORDED. Paste into RECORDED at the top of this file:\n    {got}")

    p.to_csv(DST, index=False)
    aa.to_csv(DST.replace(".csv", "_cutbalance.csv"), index=False)
    print(f"\n  wrote {DST}")
    print(f"  wrote {DST.replace('.csv', '_cutbalance.csv')}")


if __name__ == "__main__":
    sys.exit(main())
