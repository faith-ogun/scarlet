#!/usr/bin/env python3
"""Composition-robust integration metrics, from the scIB framework, on the SCARLET atlas. Part of the SCARLET analysis code (02_integration_and_clustering). Paths are placeholders; see the repository README."""
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression
from sklearn.metrics import silhouette_samples
from sklearn.neighbors import NearestNeighbors

ROOT = os.environ.get("SCARLET_ROOT", "/path/to/project/scarlet")
OUT = f"{ROOT}/analysis/_shared/outputs"

EMB = {
    "unintegrated": f"{ROOT}/reintegration/outputs/full_iterativeLSI.csv",
    "harmony_t2": f"{ROOT}/reintegration/outputs/full_harmony_t2.csv",
    "peakvi": f"{ROOT}/reintegration/outputs/peakvi_latent.csv",
}
ANN = f"{ROOT}/build/annotation_rna/outputs/cell_annotations.csv"
SMETA = f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"

K_GRAPH = 15          # scanpy/scIB default neighbourhood for the connectivity graph
ASW_CAP = 5_000       # per-cell-type cap for the O(n^2) silhouette; fixed seed
SEED = 0
DROP = "Low_Quality_Doublet"
RESOLUTIONS = np.round(np.arange(0.1, 2.01, 0.1), 2)     # Leiden sweep, scIB's range
KMEANS_GRID = [5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 100, 120, 150]

_T0 = time.time()


def log(msg):
    print(f"[{time.time() - _T0:8.1f}s] {msg}", flush=True)


# --------------------------------------------------------------------------------------
# clustering backend for isolated-label F1
# --------------------------------------------------------------------------------------
try:
    import igraph as _ig
    import leidenalg as _la

    BACKEND = "leiden"
except Exception as _e:                                     # noqa: BLE001
    _ig = _la = None
    BACKEND = "minibatch_kmeans"
    print(f"leidenalg unavailable ({_e}); isolated-label F1 will use a "
          f"MiniBatchKMeans granularity sweep instead", flush=True)


def clusterings(X, A):
    """Yield (label_of_sweep_point, cluster assignment) over a granularity sweep."""
    if BACKEND == "leiden":
        src, dst = A.nonzero()
        keep = src < dst                                    # A is symmetric; one edge each
        g = _ig.Graph(n=A.shape[0], edges=list(zip(src[keep].tolist(), dst[keep].tolist())))
        for r in RESOLUTIONS:
            part = _la.find_partition(
                g, _la.RBConfigurationVertexPartition,
                resolution_parameter=float(r), seed=SEED, n_iterations=2,
            )
            yield f"leiden_res_{r}", np.asarray(part.membership)
    else:
        from sklearn.cluster import MiniBatchKMeans
        for k in KMEANS_GRID:
            km = MiniBatchKMeans(n_clusters=k, random_state=SEED, batch_size=10_000,
                                 n_init=3, max_iter=200).fit(X)
            yield f"kmeans_k_{k}", km.labels_


# --------------------------------------------------------------------------------------
# the four metrics
# --------------------------------------------------------------------------------------
def knn_graph(X, k=K_GRAPH):
    """Symmetric binary kNN adjacency, self excluded. Brute force is the predictable choice
    at 30 dimensions: the tree structures degrade well below this dimensionality."""
    nn = NearestNeighbors(n_neighbors=k + 1, algorithm="brute", metric="euclidean",
                          n_jobs=-1).fit(X)
    idx = nn.kneighbors(X, return_distance=False)[:, 1:]
    n = X.shape[0]
    rows = np.repeat(np.arange(n, dtype=np.int32), k)
    A = sp.csr_matrix((np.ones(n * k, dtype=np.int8), (rows, idx.ravel().astype(np.int32))),
                      shape=(n, n))
    return A.maximum(A.T)                                   # union, as scanpy connectivities


def graph_connectivity(A, labels):
    """ScIB: mean over labels of (largest connected component) / (cells with that label)."""
    rows = []
    for lab in np.unique(labels):
        m = np.flatnonzero(labels == lab)
        if len(m) < 2:
            continue
        ncomp, cc = connected_components(A[m][:, m], directed=False, connection="weak")
        counts = np.bincount(cc)
        rows.append(dict(celltype=lab, n_cells=int(len(m)), n_components=int(ncomp),
                         largest_component=int(counts.max()),
                         connectivity=float(counts.max() / counts.sum())))
    tab = pd.DataFrame(rows)
    return float(tab["connectivity"].mean()), tab


def pcr(X, batch):
    """scIB pc_regression: variance-weighted R^2 of one-hot batch across all components.
    Returns the fraction of embedding variance attributable to batch."""
    p = PCA(n_components=X.shape[1], svd_solver="full", random_state=SEED)
    S = p.fit_transform(np.asarray(X, dtype=np.float64))
    var = p.explained_variance_
    D = pd.get_dummies(pd.Series(np.asarray(batch))).to_numpy(dtype=np.float64)
    r2 = np.array([max(0.0, LinearRegression().fit(D, S[:, [i]]).score(D, S[:, [i]]))
                   for i in range(S.shape[1])])
    return float(np.sum(r2 * (var / var.sum())))


def batch_asw(X, labels, batch, cap=ASW_CAP):
    """scIB silhouette_batch: within each cell type, 1 - |silhouette over batch|."""
    rng = np.random.default_rng(SEED)
    rows = []
    for lab in np.unique(labels):
        m = np.flatnonzero(labels == lab)
        if len(np.unique(batch[m])) < 2 or len(m) < 3:
            continue
        sel = rng.choice(m, cap, replace=False) if len(m) > cap else m
        b = batch[sel]
        if len(np.unique(b)) < 2:
            continue
        s = silhouette_samples(np.asarray(X[sel], dtype=np.float64), b, metric="euclidean")
        rows.append(dict(celltype=lab, n_cells=int(len(m)), n_scored=int(len(sel)),
                         n_batches=int(len(np.unique(b))),
                         batch_asw=float(np.mean(1.0 - np.abs(s)))))
    tab = pd.DataFrame(rows)
    return float(tab["batch_asw"].mean()), tab


def isolated_labels_from_presence(labels, batch):
    """scIB get_isolated_labels: the labels present in the fewest distinct batches."""
    pres = (pd.crosstab(pd.Series(labels, name="celltype"),
                        pd.Series(batch, name="dataset")) > 0)
    per_lab = pres.sum(axis=1)
    thr = int(per_lab.min())
    iso = sorted(per_lab[per_lab <= thr].index.tolist())
    tab = pres.astype(int).copy()
    tab["n_datasets"] = per_lab
    tab["is_isolated"] = tab.index.isin(iso)
    return iso, thr, tab.reset_index()


def _max_f1_binary(y_true_mask, clusters):
    """Best F1 of any single cluster taken as the prediction for this label."""
    n_true = int(y_true_mask.sum())
    if n_true == 0:
        return 0.0, None
    codes, uniq = pd.factorize(clusters)
    size = np.bincount(codes, minlength=len(uniq)).astype(np.float64)
    tp = np.bincount(codes[y_true_mask], minlength=len(uniq)).astype(np.float64)
    f1 = 2.0 * tp / (size + n_true)
    j = int(np.argmax(f1))
    return float(f1[j]), uniq[j]


def isolated_label_f1(X, A, labels, iso_labels):
    """scIB isolated_labels(cluster=True): max F1 over a clustering granularity sweep."""
    best = {lab: (0.0, None, None) for lab in iso_labels}
    for tag, cl in clusterings(X, A):
        for lab in iso_labels:
            f1, which = _max_f1_binary(labels == lab, cl)
            if f1 > best[lab][0]:
                best[lab] = (f1, tag, which)
        log(f"    sweep point {tag}: "
            + ", ".join(f"{lab}={best[lab][0]:.3f}" for lab in iso_labels))
    tab = pd.DataFrame([dict(celltype=lab, isolated_label_f1=round(v[0], 4),
                             best_sweep_point=v[1], best_cluster=str(v[2]),
                             backend=BACKEND)
                        for lab, v in best.items()]).sort_values("celltype")
    return float(tab["isolated_label_f1"].mean()), tab


# --------------------------------------------------------------------------------------
# result accumulation, rewritten after every metric so a kill leaves partials on disk
# --------------------------------------------------------------------------------------
RESULTS = []
RES_CSV = f"{OUT}/integration_scib_metrics.csv"


def emit(stage, arm, n_cells, metric, value, note=""):
    RESULTS.append(dict(stage=stage, arm=arm, n_cells=int(n_cells), metric=metric,
                        value=None if value is None else round(float(value), 5), note=note))
    pd.DataFrame(RESULTS).to_csv(RES_CSV, index=False)
    log(f"  {stage:8s} {arm:12s} {metric:24s} = "
        + ("NA" if value is None else f"{value:.4f}") + (f"   ({note})" if note else ""))


# --------------------------------------------------------------------------------------
# load
# --------------------------------------------------------------------------------------
log("loading labels and batch table")
ann = pd.read_csv(ANN, usecols=["cell", "celltype_v3"]).set_index("cell")["celltype_v3"]
smeta = (pd.read_csv(SMETA)[["Sample", "Dataset"]].drop_duplicates()
         .set_index("Sample")["Dataset"])
log(f"  {len(ann):,} annotated cells, {len(smeta)} samples, "
    f"{smeta.nunique()} datasets, {ann.nunique()} celltype_v3 values")


def load_embedding(path):
    X = pd.read_csv(path, index_col=0)
    X.index = X.index.astype(str)
    return X


log("loading embeddings")
E = {}
for arm, path in EMB.items():
    E[arm] = load_embedding(path)
    log(f"  {arm:12s} {E[arm].shape[0]:,} x {E[arm].shape[1]}")

# the reference cell set is the Harmony embedding: it is the atlas analysis set
ref_index = E["harmony_t2"].index
ct_all = ann.reindex(ref_index)
ds_all = pd.Series(pd.Index(ref_index).str.split("#").str[0].map(smeta).to_numpy(),
                   index=ref_index)

keep = ct_all.notna() & ds_all.notna() & (ct_all != DROP)
log(f"  {int((~ct_all.notna()).sum()):,} without a v3 label, "
    f"{int((~ds_all.notna()).sum()):,} whose sample is absent from per_sample_metadata, "
    f"{int((ct_all == DROP).sum()):,} {DROP}")
ref_index = ref_index[keep.to_numpy()]
ct_all = ct_all[keep]
ds_all = ds_all[keep]
log(f"  analysis set: {len(ref_index):,} nuclei, {ct_all.nunique()} cell types, "
    f"{ds_all.nunique()} datasets")

# --------------------------------------------------------------------------------------
# stages
# --------------------------------------------------------------------------------------
STAGES = [
    ("stage2", ["unintegrated", "harmony_t2", "peakvi"],
     E["peakvi"].index.intersection(ref_index)),
    ("stage1", ["unintegrated", "harmony_t2"], ref_index),
]

gc_tabs, asw_tabs, iso_tabs, pres_tabs = [], [], [], []

for stage, arms, index in STAGES:
    index = pd.Index(index)
    labels = ct_all.reindex(index).to_numpy()
    batch = ds_all.reindex(index).to_numpy()
    log("")
    log(f"===== {stage}: {len(index):,} nuclei, arms {arms} =====")

    iso, thr, pres = isolated_labels_from_presence(labels, batch)
    pres.insert(0, "stage", stage)
    pres_tabs.append(pres)
    log(f"  isolated labels (present in <= {thr} dataset(s)): {iso}")

    pcr_raw = {}
    for arm in arms:
        X = E[arm].reindex(index).to_numpy(dtype=np.float32)
        assert not np.isnan(X).any(), f"{arm} has cells missing from {stage}"
        log(f"  --- {stage} / {arm}: {X.shape[0]:,} x {X.shape[1]}")

        log("    PCR batch")
        v = pcr(X, batch)
        pcr_raw[arm] = v
        emit(stage, arm, len(index), "pcr_batch_variance_fraction", v,
             f"{X.shape[1]} components, batch = Dataset")

        log("    batch ASW")
        v, tab = batch_asw(X, labels, batch)
        tab.insert(0, "arm", arm)
        tab.insert(0, "stage", stage)
        asw_tabs.append(tab)
        emit(stage, arm, len(index), "batch_asw", v,
             f"mean over {len(tab)} cell types, <= {ASW_CAP} nuclei each")

        log(f"    kNN graph, k={K_GRAPH}")
        A = knn_graph(X)

        log("    graph connectivity")
        v, tab = graph_connectivity(A, labels)
        tab.insert(0, "arm", arm)
        tab.insert(0, "stage", stage)
        gc_tabs.append(tab)
        emit(stage, arm, len(index), "graph_connectivity", v,
             f"mean over {len(tab)} cell types, k={K_GRAPH}")

        log(f"    isolated-label F1, backend {BACKEND}")
        v, tab = isolated_label_f1(X, A, labels, iso)
        tab.insert(0, "arm", arm)
        tab.insert(0, "stage", stage)
        iso_tabs.append(tab)
        emit(stage, arm, len(index), "isolated_label_f1", v,
             f"{BACKEND}, {len(iso)} isolated label(s) at <= {thr} dataset(s)")

        del A, X

    base = pcr_raw.get("unintegrated")
    for arm in arms:
        if arm == "unintegrated" or base is None or base <= 0:
            continue
        emit(stage, arm, len(index), "pcr_comparison_vs_unintegrated",
             max(0.0, (base - pcr_raw[arm]) / base),
             "scIB (PCR_pre - PCR_post) / PCR_pre; 1 = all batch variance removed")

# --------------------------------------------------------------------------------------
# write the per-cell-type detail
# --------------------------------------------------------------------------------------
pd.concat(gc_tabs).to_csv(f"{OUT}/integration_scib_graphconn_by_celltype.csv", index=False)
pd.concat(asw_tabs).to_csv(f"{OUT}/integration_scib_batchasw_by_celltype.csv", index=False)
pd.concat(iso_tabs).to_csv(f"{OUT}/integration_scib_isolabel_f1.csv", index=False)
pd.concat(pres_tabs).to_csv(f"{OUT}/integration_scib_label_batch_presence.csv", index=False)

log("")
log("FINAL TABLE")
print(pd.DataFrame(RESULTS).to_string(index=False), flush=True)
log("")
log(f"clustering backend for isolated-label F1: {BACKEND}")
log("wrote:")
for f in ["integration_scib_metrics.csv",
          "integration_scib_graphconn_by_celltype.csv",
          "integration_scib_batchasw_by_celltype.csv",
          "integration_scib_isolabel_f1.csv",
          "integration_scib_label_batch_presence.csv"]:
    log(f"  {OUT}/{f}")
log("")
log("READ IT THIS WAY. graph connectivity, batch ASW and PCR comparison are batch-removal")
log("scores: higher is better mixing, and the unintegrated arm is the reference against")
log("which the other arms are judged. isolated-label F1 is a bio-conservation score: higher")
log("means the labels carried by fewest cohorts survive as recoverable clusters. If Harmony")
log("sits far above unintegrated on the batch scores, the iLISI of 1.000 is a LISI artefact")
log("under this composition. If Harmony sits near unintegrated and PeakVI above it, the")
log("iLISI is reporting real method underperformance.")
