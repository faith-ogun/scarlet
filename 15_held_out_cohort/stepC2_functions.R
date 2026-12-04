# Functions for Step C2 of the Sundaram et al. 2024 TCGA breast holdout: the three pre-specified tests. Part of the SCARLET analysis code (15_held_out_cohort).
# Paths and the Slurm account are placeholders; see the repository README.

# ---- Test 1: crosswalks to the authors' categories, fixed in the pre-specification ----------------
AUTH_CAT <- c("Tumour" = "Tumour", "Fibroblast" = "Fibroblast", "Endothelial cells" = "Endothelial",
              "Macrophages" = "Myeloid", "Microglia" = "Myeloid", "T cells" = "T", "B cells" = "B",
              "Plasma cells" = "Plasma")
HTAN_CAT <- c("Tumor" = "Tumour", "Luminal mature" = "Tumour", "Luminal progenitor" = "Tumour",
              "Basal progenitor" = "Tumour", "Fibroblasts" = "Fibroblast", "Pericytes" = "Perivascular",
              "Endothelial" = "Endothelial", "Macrophages" = "Myeloid", "DC" = "Myeloid", "T-cells" = "T",
              "B-cells" = "B", "Plasma" = "Plasma", "Mast" = "Mast")
WU_CAT   <- c("Cancer Epithelial" = "Tumour", "Normal Epithelial" = "Tumour", "CAFs" = "Fibroblast",
              "PVL" = "Perivascular", "Endothelial" = "Endothelial", "Myeloid" = "Myeloid", "T-cells" = "T",
              "B-cells" = "B", "Plasmablasts" = "Plasma")
MARK_CAT <- c(basal_myoepithelial = "Tumour", luminal = "Tumour", HER2_enriched = "Tumour",
              luminal_AR = "Tumour", epithelial = "Tumour", fibroblast = "Fibroblast",
              endothelial = "Endothelial", myeloid = "Myeloid", T_cell = "T", B_cell = "B_or_Plasma",
              Unassigned = "Unassigned")

# Sensitivity set: a nucleus counts as epithelial when BOTH references call it epithelial.
EPI_HTAN <- c("Tumor", "Luminal mature", "Luminal progenitor", "Basal progenitor")
EPI_WU   <- c("Cancer Epithelial", "Normal Epithelial")

# The 24-gene canonical adjudication panel, Table SM42.
PANEL <- list(basal_myoepithelial = c("KRT5", "TP63", "KRT14", "ACTA2"), luminal = c("GATA3", "ESR1", "KRT18"),
              HER2_enriched = c("ERBB2", "GRB7"), luminal_AR = "AR", proliferation = c("MKI67", "TOP2A"),
              myeloid = c("CD68", "CD163"), T_cell = c("CD3D", "CD3E"), B_cell = c("CD79A", "MS4A1"),
              endothelial = c("VWF", "PECAM1", "CLDN5"), fibroblast = c("FAP", "PDGFRB"), epithelial = "EPCAM")
stopifnot(length(unlist(PANEL)) == 24L, !anyDuplicated(unlist(PANEL)))

to_cat <- function(x, map) {
  bad <- setdiff(unique(x), names(map))
  if (length(bad)) stop("label(s) outside the fixed crosswalk: ", paste(bad, collapse = ", "))
  unname(map[x])
}

# Perivascular agrees with Fibroblast or Endothelial; the marker B-cell compartment with B or Plasma.
resolve_pred <- function(pred, auth) {
  out <- pred
  pv <- pred == "Perivascular"
  out[pv] <- ifelse(auth[pv] %in% c("Fibroblast", "Endothelial"), auth[pv], "Perivascular")
  bp <- pred == "B_or_Plasma"
  out[bp] <- ifelse(auth[bp] %in% c("B", "Plasma"), auth[bp], "B")
  out
}

cohen_kappa <- function(a, p) {
  lv <- union(a, p)
  t  <- table(factor(a, lv), factor(p, lv))
  n  <- sum(t); po <- sum(diag(t)) / n; pe <- sum(rowSums(t) * colSums(t)) / n^2
  (po - pe) / (1 - pe)
}

score_agreement <- function(auth, pred, arm) {
  pr <- resolve_pred(pred, auth)
  summ <- data.frame(arm = arm, nuclei = length(auth), agreement = mean(pr == auth),
                     kappa = cohen_kappa(auth, pr))
  rec <- do.call(rbind, lapply(sort(unique(auth)), function(k)
    data.frame(arm = arm, author_category = k, nuclei = sum(auth == k), recall = mean(pr[auth == k] == k))))
  conf <- as.data.frame(table(author = auth, predicted = pr), stringsAsFactors = FALSE)
  conf <- conf[conf$Freq > 0, ]; conf$arm <- arm
  list(summary = summ, recall = rec, confusion = conf)
}

# Marker-gene arm: per-cluster mean gene activity, z-scored across clusters per marker; a cluster takes
# The compartment with the highest mean z; a proliferation-led call takes the next-highest; clusters
# under 5 nuclei (SnapATAC2's minimum cluster size) are Unassigned.
marker_calls <- function(gs, genes, cluster, min_size = 5L) {
  # gs: genes x cells (any matrix), rownames = gene symbols; cluster: one id per cell
  miss <- setdiff(unlist(PANEL), genes)
  if (length(miss)) stop("panel genes missing from the GeneScoreMatrix: ", paste(miss, collapse = ", "))
  cl  <- as.character(cluster); ids <- sort(unique(cl))
  sub <- as.matrix(gs[match(unlist(PANEL), genes), , drop = FALSE]); rownames(sub) <- unlist(PANEL)
  mean_by <- sapply(ids, function(k) rowMeans(sub[, cl == k, drop = FALSE]))   # markers x clusters
  if (is.null(dim(mean_by))) mean_by <- matrix(mean_by, ncol = length(ids), dimnames = list(unlist(PANEL), ids))
  z <- t(apply(mean_by, 1, function(v) { s <- sd(v); if (!is.finite(s) || s == 0) v * 0 else (v - mean(v)) / s }))
  comp <- sapply(PANEL, function(g) colMeans(z[g, , drop = FALSE]))              # clusters x compartments
  if (is.null(dim(comp))) comp <- matrix(comp, nrow = 1, dimnames = list(ids, names(PANEL)))
  call <- apply(comp, 1, function(v) { o <- names(sort(v, decreasing = TRUE)); if (o[1] == "proliferation") o[2] else o[1] })
  size <- table(factor(cl, ids))
  call[as.integer(size[ids]) < min_size] <- "Unassigned"
  list(per_cluster = data.frame(cluster = ids, nuclei = as.integer(size[ids]), call = unname(call[ids])),
       per_cell = unname(call[cl]), z = comp)
}

# ---- Tests 2 and 3: donor-level log2(CPM + 1) ---------------------------------------------------
log_cpm <- function(cnt) log2(t(t(cnt) / colSums(cnt)) * 1e6 + 1)

TOL <- 1e-12   # an effect within 1e-12 of zero counts as not concordant (floating-point zero)

# All 3,003 ways of choosing a subtype's five donors from 15. A subtype's effect depends only on which
# five donors are its own (mean of its five minus mean of the other ten), so each set's null over all
# 756,756 three-way splits is its distribution over these 3,003 subsets, each appearing 252 times.
subset_weights <- function(n_donor = 15L, k = 5L) {
  comb <- combn(n_donor, k)
  W <- matrix(-1 / (n_donor - k), n_donor, ncol(comb))
  for (j in seq_len(ncol(comb))) W[comb[, j], j] <- 1 / k
  list(comb = comb, W = W, mask = colSums(matrix(2^(comb - 1), nrow = k)))
}

concordance_over_subsets <- function(L_set, W, direction) {
  E <- L_set %*% W
  if (direction == "opened") colSums(E > TOL) else colSums(E < -TOL)
}

# The permutation statistic is the summed signed effect (positive = the discovery direction), not the
# concordant count. Found on made-up data on 18 Oct, before any holdout statistic existed: the count
# saturates: on a strong effect, any five donors holding three or more of the true group (501 of 3,003
# subsets) also reach near-full concordance, and a planted effect returned a permutation p of 0.15. The
# signed effect shrinks as (3k - 5) / 10 with k true donors of 5, so the true split can be the unique
# maximum; the same planted effect returned 1/3,003.
signed_effect_over_subsets <- function(L_set, W, direction) {
  E <- L_set %*% W
  if (direction == "opened") colSums(E) else -colSums(E)
}

perm_p <- function(null, obs) mean(null >= obs - 1e-9)

observed_subset <- function(sw, donor_idx) {
  m <- sum(2^(sort(donor_idx) - 1)); j <- which(sw$mask == m); stopifnot(length(j) == 1L); j
}

# Pooled null over all 756,756 labelled splits (Basal, HER2, Luminal; five donors each).
pooled_null <- function(sw, tot_basal, tot_her2, tot_luminal, n_donor = 15L, k = 5L) {
  pos <- integer(2^n_donor); pos[sw$mask + 1] <- seq_along(sw$mask)
  full <- 2^n_donor - 1
  out <- numeric(choose(n_donor, k) * choose(n_donor - k, k)); at <- 0L
  for (a in seq_len(ncol(sw$comb))) {
    rem <- setdiff(seq_len(n_donor), sw$comb[, a])
    cb  <- combn(rem, k); mb <- colSums(matrix(2^(cb - 1), nrow = k)); mc <- full - sw$mask[a] - mb
    out[at + seq_along(mb)] <- tot_basal[a] + tot_her2[pos[mb + 1]] + tot_luminal[pos[mc + 1]]
    at <- at + length(mb)
  }
  stopifnot(at == length(out))
  out
}
