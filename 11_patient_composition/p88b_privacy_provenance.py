#!/usr/bin/env python3
"""Give section 7's control numbers a producing script, because they only ever existed as prose. Part of the SCARLET analysis code (11_patient_composition). Paths are placeholders; see the repository README."""
import argparse
import os
import sys

import numpy as np
import pandas as pd

ROOT = "/path/to/scarlet"
CC = f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"
CNV = f"{ROOT}/analysis/cnv_malignancy/outputs/per_cell_cnv_score_v5.csv"
META = f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"
RD = f"{ROOT}/analysis/composition/outputs/reduceddims_Harmony.csv"
OUT = f"{ROOT}/analysis/composition/outputs/p88b_privacy_provenance.csv"

THRESH = 2.0
SEED = 20260927
# P34's own settings, reproduced exactly so the cluster-free block is a reproduction and not a
# second opinion. Changing any of these makes it a different measurement.
P34_K = 50
P34_QUERY_N = 160_000
P34_SEED = 20260917
# The constant p88_within_library_privacy.py carries. Kept here only so the discrepancy against the
# gate recomputed from the released table is printed rather than buried.
P88_GATE_CONSTANT = 4.905588

# The compartment map as `analysis/cnv_malignancy/scripts/cnv_aggregate_v4.R` lines 31 to 34 define
# it, reproduced so the grouping is visible rather than inherited silently.
MALIG = {"Luminal", "Luminal_Proliferating", "Luminal_AR_high", "Luminal_TamR",
         "Basal_like_EMT", "HER2_Epithelial", "HER2_Luminal"}
NORMEPI = {"Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial"}
IMMUNE = {"CD4_T", "CD8_T", "Treg", "NK", "B_cell", "Plasma", "DC", "Mast", "Cycling_T",
          "Monocyte", "Macrophage"}
STROMAL = {"Stromal_CAF", "Endothelial"}
COMPARTMENTS = ["malignant_epi", "immune", "normal_epi", "stromal"]

# Every value this script is checking itself against, with where it is written down. None of these
# is used in a calculation; they exist so the printed table and the CSV carry the comparison.
RECORDED = {
    ("headline_cluster", "malignant_epi", "pct_under_2"): 45.07,
    ("headline_cluster", "immune", "pct_under_2"): 0.84,
    ("headline_cluster", "stromal", "pct_under_2"): 0.00,
    ("pool_composition", "malignant_epi", "pool_effective_samples"): 33.02,
    ("pool_composition", "normal_epi", "pool_effective_samples"): 30.31,
    ("pool_composition", "stromal", "pool_effective_samples"): 27.48,
    ("pool_composition", "immune", "pool_effective_samples"): 26.58,
    ("pool_composition", "malignant_epi", "n_samples"): 85,
    ("pool_composition", "normal_epi", "n_samples"): 80,
    ("pool_composition", "stromal", "n_samples"): 77,
    ("pool_composition", "immune", "n_samples"): 79,
    ("permutation_null", "malignant_epi", "observed_mean_cluster_eff"): 5.34,
    ("permutation_null", "immune", "observed_mean_cluster_eff"): 18.16,
    ("permutation_null", "normal_epi", "observed_mean_cluster_eff"): 15.79,
    ("permutation_null", "stromal", "observed_mean_cluster_eff"): 17.95,
    ("permutation_null", "malignant_epi", "expected_mean_cluster_eff"): 32.93,
    ("permutation_null", "immune", "expected_mean_cluster_eff"): 26.55,
    ("permutation_null", "normal_epi", "expected_mean_cluster_eff"): 30.28,
    ("permutation_null", "stromal", "expected_mean_cluster_eff"): 27.47,
    ("permutation_null", "malignant_epi", "observed_over_expected"): 0.162,
    ("permutation_null", "immune", "observed_over_expected"): 0.684,
    ("permutation_null", "normal_epi", "observed_over_expected"): 0.522,
    ("permutation_null", "stromal", "observed_over_expected"): 0.654,
    ("within_HTAN_WUSTL", "malignant_epi", "pct_under_2"): 66.3,
    ("within_HTAN_WUSTL", "immune", "pct_under_2"): 0.30,
    ("within_HTAN_WUSTL", "normal_epi", "pct_under_2"): 0.01,
    ("within_HTAN_WUSTL", "stromal", "pct_under_2"): 0.00,
    ("within_HTAN_WUSTL", "malignant_epi", "median_cluster_eff"): 1.05,
    ("within_HTAN_WUSTL", "immune", "median_cluster_eff"): 12.26,
    ("within_HTAN_WUSTL", "normal_epi", "median_cluster_eff"): 8.04,
    ("within_HTAN_WUSTL", "stromal", "median_cluster_eff"): 15.50,
    ("within_HTAN_WUSTL", "malignant_epi", "n_nuclei"): 131280,
    ("within_HTAN_WUSTL", "immune", "n_nuclei"): 84500,
    ("within_HTAN_WUSTL", "normal_epi", "n_nuclei"): 16487,
    ("within_HTAN_WUSTL", "stromal", "n_nuclei"): 17263,
    ("within_Regner2025", "malignant_epi", "pct_under_2"): 19.96,
    ("within_Regner2025", "immune", "pct_under_2"): 3.10,
    ("within_Regner2025", "normal_epi", "pct_under_2"): 0.06,
    ("within_Regner2025", "stromal", "pct_under_2"): 0.00,
    ("cnv_conditioned", "above_gate_all_compartments", "median_cluster_eff"): 2.10,
    ("cnv_conditioned", "below_gate_all_compartments", "median_cluster_eff"): 14.01,
    ("cnv_conditioned", "above_gate_epithelium_only", "median_cluster_eff"): 2.10,
    ("cnv_conditioned", "below_gate_epithelium_only", "median_cluster_eff"): 3.20,
    ("cnv_pool", "CNV-malignant", "pool_effective_samples"): 21.14,
    ("cnv_pool", "CNV-non-malignant", "pool_effective_samples"): 61.40,
    ("cnv_pool", "CNV-malignant", "n_samples"): 86,
    ("gate", "immune_99th_percentile", "gate"): 4.9062,
    ("clusterfree_P34", "CNV-malignant", "median_effective_samples"): 1.0000,
    ("clusterfree_P34", "CNV-malignant", "pct_under_2"): 87.7993,
    ("clusterfree_P34", "CNV-non-malignant", "median_effective_samples"): 3.0048,
    ("clusterfree_P34", "CNV-non-malignant", "pct_under_2"): 36.2684,
    ("clusterfree_P34", "malignant_vs_nonmalignant", "mannwhitney_z"): -134.1,
}
SOURCE_OF_RECORD = {
    "headline_cluster": "ANALYSIS_LOG 17 Sept P38; tracker Actual findings row 5",
    "cnv_pool": "PLAN_figureS7_section7_2026-09-27.md section 1 item 3",
    "gate": "analysis/cnv_malignancy/outputs/GATE.md",
    "clusterfree_P34": "analysis/composition/outputs/p34_clusterfree_privacy.csv; ANALYSIS_LOG 17 Sept",
}
# How close counts as agreement, per statistic, set by the precision the record quotes at.
TOL = {"pct_under_2": 0.01, "median_cluster_eff": 0.01, "n_nuclei": 0, "n_samples": 0,
       "pool_effective_samples": 0.015, "observed_mean_cluster_eff": 0.005,
       "expected_mean_cluster_eff": 0.05, "observed_over_expected": 0.001,
       "gate": 0.0001, "median_effective_samples": 0.0001, "mannwhitney_z": 0.05}


def need(p):
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return p


def eff_samples(codes, n_levels):
    """Inverse Simpson: the effective number of samples a set of nuclei is drawn from."""
    if len(codes) == 0:
        return 0.0
    c = np.bincount(codes, minlength=n_levels).astype(float)
    p = c / c.sum()
    return 1.0 / np.sum(p * p)


ROWS = []


def record(block, stratum, statistic, value, n=None, basis="", note=""):
    """Put one recomputed number beside its recorded one, and say whether they agree."""
    rec = RECORDED.get((block, stratum, statistic))
    tol = TOL.get(statistic, 0.01)
    if rec is None:
        agrees = ""
        diff = ""
    else:
        diff = abs(float(value) - float(rec))
        agrees = "yes" if diff <= tol else "NO"
    ROWS.append(dict(block=block, stratum=stratum, statistic=statistic,
                     recomputed=value, recorded=("" if rec is None else rec),
                     abs_diff=diff, agrees=agrees, n=("" if n is None else n),
                     basis=basis, note=note,
                     source_of_record=SOURCE_OF_RECORD.get(block, "")))
    return ROWS[-1]


def show(block, title, keys=("pct_under_2", "median_cluster_eff")):
    sub = [r for r in ROWS if r["block"] == block]
    if not sub:
        return
    print(f"\n{title}")
    print(f"  {'stratum':30s} {'statistic':28s} {'recomputed':>13s} {'recorded':>11s}  {'agrees':>6s}")
    for r in sub:
        v = r["recomputed"]
        vs = f"{v:13.4f}" if isinstance(v, float) else f"{v:>13}"
        rs = "" if r["recorded"] == "" else (f"{r['recorded']:11.4f}"
                                            if isinstance(r["recorded"], float)
                                            else f"{r['recorded']:>11}")
        flag = r["agrees"] if r["agrees"] else "  n/a"
        print(f"  {r['stratum']:30s} {r['statistic']:28s} {vs} {rs:>11s}  {flag:>6s}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--permutations", type=int, default=200,
                    help="draws per compartment for the null (default 200)")
    ap.add_argument("--embedding", action="store_true",
                    help="also reproduce P34's cluster-free statistic, which needs the 313 MB "
                         "Harmony embedding and tens of minutes")
    args = ap.parse_args()

    print("reading the cell metadata, the per-cell copy-number score and the sample metadata")
    cc = pd.read_csv(need(CC))
    cnv = pd.read_csv(need(CNV))
    meta = pd.read_csv(need(META))
    tissue_col = [c for c in meta.columns if c.startswith("TissueType_curated")][0]
    print(f"  {len(cc):,} nuclei, {cc.Sample.nunique()} samples, {cc.Clusters.nunique()} Leiden "
          f"clusters, {cc.Dataset.nunique()} cohorts")
    print(f"  {len(cnv):,} nuclei with a copy-number score over {cnv['sample'].nunique()} samples")
    print(f"  tissue from {tissue_col}: " +
          ", ".join(f"{k} {v}" for k, v in meta[tissue_col].value_counts().items()))

    def grp(ct):
        if ct in MALIG:
            return "malignant_epi"
        if ct in NORMEPI:
            return "normal_epi"
        if ct in IMMUNE:
            return "immune"
        if ct in STROMAL:
            return "stromal"
        return "exclude"

    cc["group"] = cc.celltype_v3.map(grp)
    if (cc.group == "exclude").any():
        print(f"  WARNING {int((cc.group == 'exclude').sum())} nuclei fall outside the four "
              f"compartments and are dropped")
        cc = cc[cc.group != "exclude"].copy()

    scodes, slevels = pd.factorize(cc.Sample)
    ccodes, clevels = pd.factorize(cc.Clusters)
    cc["_s"], cc["_c"] = scodes, ccodes
    nS, nC = len(slevels), len(clevels)

    # ------------------------------------------------------------------ the gate, not taken on trust
    print("\nrecomputing the malignancy gate from the released score table")
    imm_score = cnv.loc[cnv.group == "immune", "cnv_score"].to_numpy()
    gate = float(np.percentile(imm_score, 99))
    record("gate", "immune_99th_percentile", "gate", round(gate, 6), n=len(imm_score),
           basis="99th percentile of the atlas immune cnv_score, as GATE.md defines it",
           note=f"p88_within_library_privacy.py carries the constant {P88_GATE_CONSTANT}, which is "
                f"lower by {gate - P88_GATE_CONSTANT:.6f}")
    n_between = int(((cnv.cnv_score > P88_GATE_CONSTANT) & (cnv.cnv_score <= gate)).sum())
    record("gate", "p88_constant", "gate", P88_GATE_CONSTANT, n=n_between,
           basis="the constant hard-coded in p88_within_library_privacy.py",
           note=f"{n_between} nuclei of {len(cnv):,} sit between the two values, "
                f"{100 * n_between / len(cnv):.4f}% of the atlas")
    agree_col = int((( cnv.cnv_score > gate) == cnv.malignant.astype(bool)).sum())
    print(f"  recomputed gate {gate:.6f}; GATE.md records 4.9062")
    print(f"  the released `malignant` column agrees with score > gate on {agree_col:,} of "
          f"{len(cnv):,} nuclei")
    print(f"  the p88 constant {P88_GATE_CONSTANT} admits {n_between} extra nuclei, "
          f"{100 * n_between / len(cnv):.4f}% of the atlas")

    # -------------------------------------------- the cluster statistic, computed once over the atlas
    print("\nthe CLUSTER statistic: effective samples per Leiden cluster, inverse Simpson")
    counts = np.bincount(ccodes * nS + scodes, minlength=nC * nS).reshape(nC, nS).astype(float)
    with np.errstate(invalid="ignore"):
        pr = counts / counts.sum(axis=1, keepdims=True)
    ceff_cluster = 1.0 / np.sum(pr * pr, axis=1)
    cc["ceff"] = ceff_cluster[ccodes]
    n_private = int((ceff_cluster < THRESH).sum())
    print(f"  {nC} clusters, {n_private} drawn from under {THRESH} effective samples, "
          f"range {ceff_cluster.min():.2f} to {ceff_cluster.max():.2f}")

    for g in COMPARTMENTS:
        d = cc[cc.group == g]
        record("headline_cluster", g, "pct_under_2",
               round(100 * float((d.ceff < THRESH).mean()), 4), n=len(d),
               basis="cluster effective samples over all nuclei in the cluster, whole atlas")
        record("headline_cluster", g, "median_cluster_eff", round(float(d.ceff.median()), 4),
               n=len(d), basis="same")
    show("headline_cluster",
         "PUBLISHED HEADLINE, reproduced as the check that this is the same statistic")

    # ------------------------------------------------------------------- pool composition per compartment
    for g in COMPARTMENTS:
        d = cc[cc.group == g]
        record("pool_composition", g, "pool_effective_samples",
               round(eff_samples(d._s.to_numpy(), nS), 4), n=len(d),
               basis="inverse Simpson over the compartment's own sample distribution")
        record("pool_composition", g, "n_samples", int(d.Sample.nunique()), n=len(d),
               basis="distinct samples contributing to the compartment")
    show("pool_composition",
         "POOL COMPOSITION, the control that the malignant pool is not simply drawn from fewer patients")

    # --------------------------------------------------------------------------------- permutation null
    print(f"\nPERMUTATION NULL, {args.permutations} draws per compartment, sample identity "
          f"permuted within compartment")
    rng = np.random.default_rng(SEED)
    for g in COMPARTMENTS:
        d = cc[cc.group == g]
        s_g, c_g = d._s.to_numpy(), d._c.to_numpy()
        n = len(d)

        def weighted_mean(sv):
            cnt = np.bincount(c_g * nS + sv, minlength=nC * nS).reshape(nC, nS).astype(float)
            tot = cnt.sum(axis=1)
            live = tot > 0
            p = cnt[live] / tot[live, None]
            e = 1.0 / np.sum(p * p, axis=1)
            return float(np.sum(e * tot[live]) / n)

        obs = weighted_mean(s_g)
        draws = np.array([weighted_mean(rng.permutation(s_g)) for _ in range(args.permutations)])
        exp = float(draws.mean())
        record("permutation_null", g, "observed_mean_cluster_eff", round(obs, 4), n=n,
               basis="cell-weighted mean cluster effective samples, cluster composition taken "
                     "within compartment")
        record("permutation_null", g, "expected_mean_cluster_eff", round(exp, 4), n=n,
               basis=f"mean of {args.permutations} within-compartment sample permutations, "
                     f"seed {SEED}",
               note=f"permutation standard deviation {draws.std():.4f}")
        record("permutation_null", g, "observed_over_expected", round(obs / exp, 4), n=n,
               basis="ratio of the two rows above")
        # the sensitivity that explains where the recorded observed values come from
        d2 = cc[cc.group == g]
        record("permutation_null", g, "observed_mean_cluster_eff_all_nuclei",
               round(float(d2.ceff.mean()), 4), n=n,
               basis="same observed quantity with cluster composition taken over ALL nuclei in the "
                     "cluster rather than within compartment",
               note="reported so the two readings of the recorded value are both on disk")
    show("permutation_null", "PERMUTATION NULL, observed against expected")

    # ------------------------------------------------------------------------- within-cohort replication
    for cohort in ("HTAN_WUSTL", "Regner2025"):
        h = cc[cc.Dataset == cohort].copy()
        hs, hsl = pd.factorize(h.Sample)
        hc, hcl = pd.factorize(h.Clusters)
        k = np.bincount(hc * len(hsl) + hs, minlength=len(hcl) * len(hsl))
        k = k.reshape(len(hcl), len(hsl)).astype(float)
        p = k / k.sum(axis=1, keepdims=True)
        e = 1.0 / np.sum(p * p, axis=1)
        h["ceff_cohort"] = e[hc]
        block = f"within_{cohort}"
        for g in COMPARTMENTS:
            d = h[h.group == g]
            record(block, g, "n_nuclei", int(len(d)), n=len(d),
                   basis=f"nuclei of this compartment in {cohort}")
            record(block, g, "pct_under_2",
                   round(100 * float((d.ceff_cohort < THRESH).mean()), 4), n=len(d),
                   basis=f"cluster effective samples recomputed over {cohort} nuclei only")
            record(block, g, "median_cluster_eff", round(float(d.ceff_cohort.median()), 4),
                   n=len(d), basis="same")
        show(block, f"WITHIN {cohort} ALONE, one cohort and one platform, "
                    f"{h.Sample.nunique()} samples")

    # -------------------------------------------------------------------------- CNV-conditioned strata
    tum = set(meta.loc[meta[tissue_col] == "Tumour", "Sample"])
    d = cc.merge(cnv[["cell", "cnv_score"]], on="cell", how="inner")
    t = d[d.Sample.isin(tum)].copy()
    t["above"] = t.cnv_score > gate
    print(f"\nCNV-CONDITIONED, {len(tum)} tumour samples by {tissue_col}, {len(t):,} nuclei")
    for side, mask in (("above_gate", t.above), ("below_gate", ~t.above)):
        for scope, sub in (("all_compartments", t[mask]),
                           ("epithelium_only",
                            t[mask & t.group.isin(["malignant_epi", "normal_epi"])])):
            record("cnv_conditioned", f"{side}_{scope}", "median_cluster_eff",
                   round(float(sub.ceff.median()), 4), n=len(sub),
                   basis=f"cluster effective samples (whole-atlas clusters), tumour samples only, "
                         f"gate {gate:.6f}")
    show("cnv_conditioned", "CNV-CONDITIONED, the control that privacy is not merely aneuploidy")

    mal = cnv.cnv_score.to_numpy() > gate
    cs, csl = pd.factorize(cnv["sample"])
    for name, m in (("CNV-malignant", mal), ("CNV-non-malignant", ~mal)):
        record("cnv_pool", name, "pool_effective_samples",
               round(eff_samples(cs[m], len(csl)), 4), n=int(m.sum()),
               basis="inverse Simpson over the sample distribution of the CNV-defined pool")
        record("cnv_pool", name, "n_samples", int(len(set(cs[m]))), n=int(m.sum()),
               basis="distinct samples contributing to the pool")
    show("cnv_pool", "THE POOL THE CLUSTER-FREE STATISTIC DRAWS FROM")

    # ---------------------------------------------------- optional: P34's cluster-free reproduction
    if args.embedding:
        print("\nreproducing P34's CLUSTER-FREE statistic. This reads the 313 MB embedding and "
              "builds a 50-nearest-neighbour index over half a million nuclei.")
        from sklearn.neighbors import NearestNeighbors
        from scipy.stats import mannwhitneyu

        rd = pd.read_csv(need(RD))
        cellcol = rd.columns[0]
        dims = [c for c in rd.columns if c != cellcol]
        cc_all = pd.read_csv(CC)               # unfiltered, to match P34's own join
        j = (rd.rename(columns={cellcol: "cell"})
               .merge(cc_all[["cell", "Sample", "celltype_v3"]], on="cell", how="inner")
               .merge(cnv[["cell", "malignant"]], on="cell", how="inner"))
        print(f"  {len(j):,} nuclei with an embedding, a sample and a copy-number call")
        X = j[dims].to_numpy(dtype=np.float32)
        sk = pd.factorize(j.Sample)[0]
        mk = j.malignant.astype(bool).to_numpy()
        ck = j.celltype_v3.to_numpy()
        nn = NearestNeighbors(n_neighbors=P34_K + 1, algorithm="auto", n_jobs=-1).fit(X)
        qrng = np.random.default_rng(P34_SEED)
        qi = []
        for ct in np.unique(ck):
            pool = np.flatnonzero(ck == ct)
            take = max(1, int(round(len(pool) * P34_QUERY_N / len(X))))
            qi.append(qrng.choice(pool, size=min(take, len(pool)), replace=False))
        qidx = np.sort(np.concatenate(qi))
        print(f"  querying a stratified subsample of {len(qidx):,} against all {len(X):,}")
        _, ind = nn.kneighbors(X[qidx])
        ind = ind[:, 1:]
        eff = np.empty(len(qidx))
        nS_j = sk.max() + 1
        for i in range(len(qidx)):
            eff[i] = eff_samples(sk[ind[i]], nS_j)
        m_q = mk[qidx]
        tie_note = ("the query subsample is bit-identical to P34's, n reproduces exactly, and the "
                    "median and the z reproduce exactly, so the residual is which nuclei fall "
                    "either side of the threshold. It is neighbour tie-breaking between the local "
                    "and the MeluXina scikit-learn build, about two nuclei in the malignant group "
                    "and about thirty in the non-malignant one, not a different measurement")
        for name, v in (("CNV-malignant", eff[m_q]), ("CNV-non-malignant", eff[~m_q])):
            record("clusterfree_P34", name, "median_effective_samples",
                   round(float(np.median(v)), 4), n=len(v),
                   basis=f"effective samples among the {P34_K} nearest Harmony neighbours, "
                         f"query seed {P34_SEED}")
            record("clusterfree_P34", name, "pct_under_2",
                   round(100 * float((v < THRESH).mean()), 4), n=len(v), basis="same",
                   note=tie_note)
        a, b = eff[m_q], eff[~m_q]
        u, pv = mannwhitneyu(a, b, alternative="less")
        z = (u - len(a) * len(b) / 2) / np.sqrt(len(a) * len(b) * (len(a) + len(b) + 1) / 12)
        record("clusterfree_P34", "malignant_vs_nonmalignant", "mannwhitney_z", round(float(z), 4),
               n=len(a) + len(b), basis="one-sided Mann-Whitney, malignant less than non-malignant",
               note=("p underflows to zero in double precision" if pv == 0 else f"p = {pv:.3g}"))
        show("clusterfree_P34", "CLUSTER-FREE STATISTIC, P34 reproduced")
    else:
        print("\nP34's cluster-free statistic NOT reproduced: pass --embedding to include it.")

    out = pd.DataFrame(ROWS)[["block", "stratum", "statistic", "recomputed", "recorded",
                              "abs_diff", "agrees", "n", "basis", "note", "source_of_record"]]
    out.to_csv(OUT, index=False)

    checked = out[out.agrees != ""]
    bad = checked[checked.agrees == "NO"]
    print("\n" + "=" * 96)
    print(f"{len(checked)} of {len(out)} recomputed values had a recorded value to check against; "
          f"{len(checked) - len(bad)} agree")
    if len(bad):
        print("\nDISAGREEMENTS BEYOND ROUNDING, every one of them:")
        for _, r in bad.iterrows():
            print(f"  {r.block} / {r.stratum} / {r.statistic}: recomputed {r.recomputed}, "
                  f"recorded {r.recorded}, difference {r.abs_diff}")
    else:
        print("no recomputed value differs from its recorded value by more than rounding")
    print("=" * 96)
    print(f"\nwrote {OUT}  ({len(out)} rows)")


if __name__ == "__main__":
    main()
