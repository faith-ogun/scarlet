#!/usr/bin/env python3
"""Split the stromal compartment, because SCARLET's bin is not Regner's. Part of the SCARLET analysis code (11_patient_composition). Paths are placeholders; see the repository README."""
import collections
import csv
import os

CC = "/path/to/scarlet/analysis/composition/outputs/cellcoldata_v511503.csv"
OUT = "/path/to/scarlet/analysis/composition/outputs"
THRESH = 2.0

# The compartment map as the CNV scripts define it, reproduced here so the grouping is visible
# rather than inherited silently.
STROMAL = {"Stromal_CAF", "Endothelial"}
IMMUNE = {"B_cell", "CD4_T", "CD8_T", "Cycling_T", "DC", "Macrophage", "Mast", "Monocyte",
          "NK", "Plasma", "Treg", "Immune_Mixed", "Immune_Proliferating"}
MALIG = {"Luminal", "Luminal_TamR", "Luminal_AR_high", "Luminal_Proliferating",
         "HER2_Luminal", "HER2_Epithelial", "Basal_like_EMT"}


def eff(counter):
    """Inverse Simpson: the effective number of samples a cluster is drawn from."""
    n = sum(counter.values())
    if not n:
        return 0.0
    return 1.0 / sum((v / n) ** 2 for v in counter.values())


def main():
    rows = list(csv.DictReader(open(CC)))
    print(f"{len(rows):,} nuclei\n")

    # effective patients per Leiden cluster, computed once over the whole atlas
    per_cluster = collections.defaultdict(collections.Counter)
    for r in rows:
        per_cluster[r["Clusters"]][r["Sample"]] += 1
    effp = {c: eff(v) for c, v in per_cluster.items()}
    private = {c for c, e in effp.items() if e < THRESH}
    print(f"{len(effp)} Leiden clusters; {len(private)} drawn from under {THRESH} effective samples")
    print(f"  cluster effective-sample range {min(effp.values()):.2f} to {max(effp.values()):.2f}\n")

    by_ct = collections.defaultdict(lambda: [0, 0])      # [in a private cluster, total]
    for r in rows:
        ct = r["celltype_v3"]
        by_ct[ct][1] += 1
        if r["Clusters"] in private:
            by_ct[ct][0] += 1

    def block(title, members):
        pr = sum(by_ct[c][0] for c in members if c in by_ct)
        tot = sum(by_ct[c][1] for c in members if c in by_ct)
        print(f"{title:34s} {tot:9,d} nuclei   {100*pr/max(tot,1):6.2f}% in a private cluster")
        return pr, tot

    print("=" * 92)
    print("COMPARTMENTS, as the CNV scripts define them")
    print("=" * 92)
    block("malignant epithelial", MALIG)
    block("immune", IMMUNE)
    block("stromal (CAF + Endothelial)", STROMAL)

    print("\n" + "=" * 92)
    print("THE STROMAL BIN, SPLIT. This is the comparison Regner 2021 actually makes.")
    print("=" * 92)
    print(f"{'cell type':26s} {'nuclei':>9s} {'samples':>8s} {'private %':>11s} "
          f"{'eff samples of its clusters':>30s}")
    for ct in sorted(STROMAL | {"Macrophage", "CD8_T"}):
        if ct not in by_ct:
            continue
        pr, tot = by_ct[ct]
        cl = collections.Counter(r["Clusters"] for r in rows if r["celltype_v3"] == ct)
        dom = [f"{c}:{effp[c]:.1f}" for c, _ in cl.most_common(3)]
        samples = len({r["Sample"] for r in rows if r["celltype_v3"] == ct})
        print(f"{ct:26s} {tot:9,d} {samples:8d} {100*pr/max(tot,1):10.2f}%   "
              f"{', '.join(dom)}")

    print("\n" + "=" * 92)
    print("EVERY CELL TYPE, ranked by how patient-private it is")
    print("=" * 92)
    ranked = sorted(((100 * v[0] / max(v[1], 1), k, v[1]) for k, v in by_ct.items()), reverse=True)
    for pct, ct, tot in ranked:
        tag = ("malignant" if ct in MALIG else "immune" if ct in IMMUNE
               else "stromal" if ct in STROMAL else "other")
        print(f"  {ct:28s} {tot:9,d}  {pct:6.2f}%   {tag}")

    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/p38_stromal_split.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["celltype_v3", "compartment", "n_nuclei", "n_samples",
                    "pct_in_cluster_under_2_effective_samples"])
        for pct, ct, tot in ranked:
            comp = ("malignant" if ct in MALIG else "immune" if ct in IMMUNE
                    else "stromal" if ct in STROMAL else "other")
            samples = len({r["Sample"] for r in rows if r["celltype_v3"] == ct})
            w.writerow([ct, comp, tot, samples, f"{pct:.4f}"])
    print(f"\nwrote {OUT}/p38_stromal_split.csv")


if __name__ == "__main__":
    main()
