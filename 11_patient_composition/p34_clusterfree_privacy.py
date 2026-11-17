#!/usr/bin/env python3
"""Is malignant chromatin patient-private WITHOUT using the clustering to say so?. Part of the SCARLET analysis code (11_patient_composition). Paths are placeholders; see the repository README."""
import csv
import sys

import numpy as np
from sklearn.neighbors import NearestNeighbors

K = 50
# The REFERENCE set is always every nucleus, because a neighbourhood only means something if it was
# drawn from the whole atlas. Only the QUERY set is subsampled, stratified by cell type, which
# changes how many nuclei are scored and not what any score means. None keeps all of them.
QUERY_N = 160_000
SEED = 20260917


def eff_samples(labels):
    _, c = np.unique(labels, return_counts=True)
    p = c / c.sum()
    return 1.0 / np.sum(p * p)


def main():
    rd_path, cc_path, cnv_path, out_path = sys.argv[1:5]

    print("loading embedding", flush=True)
    cells, X = [], []
    with open(rd_path) as f:
        r = csv.reader(f)
        next(r)
        for row in r:
            cells.append(row[0])
            X.append([float(v) for v in row[1:]])
    X = np.asarray(X, dtype=np.float32)
    print(f"  {X.shape[0]:,} nuclei x {X.shape[1]} dimensions", flush=True)

    idx = {c: i for i, c in enumerate(cells)}
    sample = np.full(len(cells), -1, dtype=np.int32)
    ctype = np.array([""] * len(cells), dtype=object)
    snames = {}
    for r in csv.DictReader(open(cc_path)):
        i = idx.get(r["cell"])
        if i is None:
            continue
        s = r["Sample"]
        sample[i] = snames.setdefault(s, len(snames))
        ctype[i] = r["celltype_v3"]
    print(f"  {len(snames)} samples; {int((sample < 0).sum()):,} nuclei without one", flush=True)

    malig = np.zeros(len(cells), dtype=bool)
    have_cnv = np.zeros(len(cells), dtype=bool)
    for r in csv.DictReader(open(cnv_path)):
        i = idx.get(r["cell"])
        if i is None:
            continue
        have_cnv[i] = True
        malig[i] = str(r["malignant"]).upper() in ("TRUE", "1", "YES")
    print(f"  CNV call for {int(have_cnv.sum()):,} nuclei; "
          f"{int(malig.sum()):,} malignant by copy number", flush=True)

    keep = (sample >= 0) & have_cnv
    print(f"\nscoring {int(keep.sum()):,} nuclei with both a sample and a CNV call", flush=True)
    Xk, sk, mk, ck = X[keep], sample[keep], malig[keep], ctype[keep]

    print(f"building the {K}-nearest-neighbour index on ALL {len(Xk):,} nuclei "
          f"(no clusters anywhere in this)", flush=True)
    nn = NearestNeighbors(n_neighbors=K + 1, algorithm="auto", n_jobs=-1).fit(Xk)

    # stratified query subsample, so every cell type is represented in proportion
    rng = np.random.default_rng(SEED)
    if QUERY_N and QUERY_N < len(Xk):
        qi = []
        for ct in np.unique(ck):
            pool = np.flatnonzero(ck == ct)
            take = max(1, int(round(len(pool) * QUERY_N / len(Xk))))
            qi.append(rng.choice(pool, size=min(take, len(pool)), replace=False))
        qidx = np.sort(np.concatenate(qi))
        print(f"querying a stratified subsample of {len(qidx):,} nuclei against all "
              f"{len(Xk):,} as reference", flush=True)
    else:
        qidx = np.arange(len(Xk))
        print(f"querying all {len(qidx):,} nuclei", flush=True)

    _, ind = nn.kneighbors(Xk[qidx])
    ind = ind[:, 1:]                      # drop self

    print("computing effective samples per neighbourhood", flush=True)
    eff = np.empty(len(qidx), dtype=np.float32)
    for i in range(len(qidx)):
        eff[i] = eff_samples(sk[ind[i]])
    sk, mk, ck = sk[qidx], mk[qidx], ck[qidx]

    def block(name, mask):
        v = eff[mask]
        if not len(v):
            return None
        return (name, len(v), float(np.median(v)), float(np.mean(v)),
                float(100 * (v < 2).mean()))

    print("\n" + "=" * 94)
    print("CLUSTER-FREE. Malignancy from copy number, privacy from the kNN neighbourhood.")
    print("=" * 94)
    print(f"{'group':34s} {'nuclei':>9s} {'median eff':>11s} {'mean eff':>10s} {'% under 2':>11s}")
    rows = [block("CNV-malignant", mk), block("CNV-non-malignant", ~mk)]
    for r_ in rows:
        if r_:
            print(f"{r_[0]:34s} {r_[1]:9,d} {r_[2]:11.2f} {r_[3]:10.2f} {r_[4]:10.1f}%")

    print("\n  by cell type, for reference. These labels DID come from the clustering, so they")
    print("  are context and not the test.")
    per = []
    for ct in sorted(set(ck)):
        m = ck == ct
        b = block(ct, m)
        if b and b[1] >= 200:
            per.append(b)
    for b in sorted(per, key=lambda x: x[2]):
        print(f"  {b[0]:32s} {b[1]:9,d} {b[2]:11.2f} {b[3]:10.2f} {b[4]:10.1f}%")

    mm, nn_ = eff[mk], eff[~mk]
    from scipy.stats import mannwhitneyu
    u, pv = mannwhitneyu(mm, nn_, alternative="less")
    z = (u - len(mm) * len(nn_) / 2) / np.sqrt(len(mm) * len(nn_) * (len(mm) + len(nn_) + 1) / 12)
    print("\n" + "=" * 94)
    print(f"  malignant median {np.median(mm):.2f} effective samples against "
          f"non-malignant {np.median(nn_):.2f}")
    print(f"  Mann-Whitney z = {z:+.1f}, p = {pv:.3g}")
    print("=" * 94)

    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["group", "n", "median_effective_samples", "mean_effective_samples",
                    "pct_under_2_effective", "basis"])
        for r_ in rows:
            if r_:
                w.writerow([r_[0], r_[1], f"{r_[2]:.4f}", f"{r_[3]:.4f}", f"{r_[4]:.4f}",
                            "CNV call, cluster-free"])
        for b in sorted(per, key=lambda x: x[2]):
            w.writerow([b[0], b[1], f"{b[2]:.4f}", f"{b[3]:.4f}", f"{b[4]:.4f}",
                        "celltype_v3 label, cluster-derived, context only"])
    print(f"\nwrote {out_path}")


if __name__ == "__main__":
    main()
