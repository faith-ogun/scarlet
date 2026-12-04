.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(Seurat); library(data.table); library(Matrix); library(igraph); library(RANN)})
# One thread for iterative LSI, as discovery ran it (Notebook 2 cell 22, threads = 1); eight for the
# Reference transfer, as discovery ran it (stageD1_transfer.R, threads = 8).
addArchRThreads(1); addArchRGenome("hg38"); set.seed(1)
ROOT <- Sys.getenv("SCARLET_ROOT"); if (!nzchar(ROOT)) stop("SCARLET_ROOT is not set")

# Step C2 of the Sundaram et al. 2024 TCGA breast holdout: the three pre-specified tests.
# Test logic in stepC2_functions.R, checked locally on made-up data by stepC2_functions_check.R.
#
# Test 1 (main set only): the atlas's labelling applied to the holdout, against the authors' labels.
#   primary   : reference transfer from HTAN WUSTL (cell_type) and Wu et al. 2021 (celltype_major), the
#               discovery settings of stageD1_transfer.R, on the holdout's own iterative LSI (discovery
#               Notebook 2 cell 22 settings, no Harmony: the holdout is one cohort)
#   secondary : the 24-gene canonical panel (Table SM42) on holdout clusters (kNN k = 20 cosine, Leiden
#               modularity at resolution 0.4, Table SM3), by a mechanical rule
# Test 2: Layer1a SubtypeDerived opened and closed sets (Basal, HER2, Luminal), donor-level holdout
#   effect over 15 donors in tumour nuclei; one-sided exact binomial against 0.5, per set and pooled;
#   donor-label permutation over all 756,756 splits on the summed signed effect.
# Test 3: ER-positive-only against ER-negative-only Fachal risk peaks, donor-level log2(luminal/basal)
#   accessibility in tumour nuclei, one-sided Mann-Whitney, ER-positive greater.
# Tumour nuclei: main set, the authors' Tumour label; sensitivity set, nuclei both references call
#   epithelial.
#
# Inputs : build/holdout_sundaram_archr/Project_authors_gate, Project_first_pass_gate (Steps B, C1)
#          build/holdout_sundaram_archr/discovery_peakset_627812.rds (Step C1)
#          build/rna_reference/reference_htan_seurat.rds, reference_wu_seurat.rds (discovery references)
#          hpc/holdout_sundaram/inputs/stepC2_subtype_sets.csv   (md5 2dd65acdbdc002ad9c57d5ad6732ba62)
#          hpc/holdout_sundaram/inputs/stepC2_er_only_peaks.csv  (md5 6ffa22d5b88cdf78810ad3bc19eca9e5)
# Outputs, under build/holdout_sundaram_archr/stepC2/:
#   stepC2_cells_<set>.csv.gz   per nucleus: reference calls and scores, cluster, marker call (written
#                               first, so the expensive part is on disk before any test runs)
#   stepC2_test1_*.csv, stepC2_test2.csv, stepC2_test3.csv, stepC2_test3_elements_<set>.csv,
#   stepC2_donors_<set>.csv, STEPC2_DONE (written last, one level up)
#
# HOLDOUT ONLY. Nothing here defines a region, and nothing is written to the discovery project.

source(file.path(ROOT, "hpc", "holdout_sundaram", "stepC2_functions.R"))

B    <- file.path(ROOT, "build")
OUT  <- normalizePath(file.path(B, "holdout_sundaram_archr"), mustWork = TRUE)
C2   <- file.path(OUT, "stepC2"); dir.create(C2, showWarnings = FALSE)
INP  <- file.path(ROOT, "hpc", "holdout_sundaram", "inputs")
REF  <- file.path(B, "rna_reference")
DONE <- file.path(OUT, "STEPC2_DONE")
SETS <- c(authors_gate = "Project_authors_gate", first_pass_gate = "Project_first_pass_gate")
N_AFTER <- c(authors_gate = 50514L, first_pass_gate = 67927L)    # Step B, job 5353497

cat("R      :", R.version.string, "\n")
for (p in c("ArchR", "Seurat", "SeuratObject", "igraph", "RANN", "irlba"))
  cat(sprintf("%-7s:", p), as.character(packageVersion(p)), "\n")
stopifnot(file.exists(file.path(OUT, "STEPC1_DONE")))
if (file.exists(DONE)) stop("STEPC2_DONE exists; Step C2 already finished")
md5 <- function(f) unname(as.character(tools::md5sum(f)))
stopifnot(md5(file.path(INP, "stepC2_subtype_sets.csv")) == "2dd65acdbdc002ad9c57d5ad6732ba62",
          md5(file.path(INP, "stepC2_er_only_peaks.csv")) == "6ffa22d5b88cdf78810ad3bc19eca9e5")
setwd(OUT)

ps <- readRDS(file.path(OUT, "discovery_peakset_627812.rds"))
PEAK_KEYS <- paste0(seqnames(ps), ":", start(ps), "-", end(ps))
stopifnot(length(PEAK_KEYS) == 627812L, !anyDuplicated(PEAK_KEYS))
sets <- fread(file.path(INP, "stepC2_subtype_sets.csv"))
er   <- fread(file.path(INP, "stepC2_er_only_peaks.csv"))
stopifnot(all(sets$peak %in% PEAK_KEYS), all(er$peak %in% PEAK_KEYS),
          sum(er$class == "ERpos_only") == 186L, sum(er$class == "ERneg_only") == 84L)
print(sets[, .N, by = .(subtype, direction)])

# ---- 1. Embedding, reference transfer and (main set) marker calls; persisted before any test ------
downsample <- function(se, grp, cap = 3000) {      # copied from stageD1_transfer.R
  set.seed(1); g <- as.character(se@meta.data[[grp]]); idx <- unlist(lapply(split(seq_along(g), g),
    function(ix) if (length(ix) > cap) sample(ix, cap) else ix), use.names = FALSE)
  se[, idx]
}
run_transfer <- function(proj, se, grp, tag) {
  se2 <- downsample(se, grp, 3000)
  se2 <- se2[, !is.na(se2@meta.data[[grp]])]
  cat("== transfer", tag, "== ref cells:", ncol(se2), "groups:", length(unique(se2@meta.data[[grp]])), "\n")
  addGeneIntegrationMatrix(proj, useMatrix = "GeneScoreMatrix", matrixName = paste0("GIM_", tag),
    reducedDims = "IterativeLSI", seRNA = se2, addToArrow = FALSE, groupRNA = grp,
    nameCell = paste0("predCell_", tag), nameGroup = paste0("predGroup_", tag),
    nameScore = paste0("predScore_", tag), force = TRUE, threads = 8)
}

leiden_clusters <- function(X, k = 20L, resolution = 0.4) {
  Xn <- X / sqrt(rowSums(X^2))                     # cosine distance as Euclidean on unit vectors
  nn <- RANN::nn2(Xn, k = k + 1L)$nn.idx
  nb <- t(vapply(seq_len(nrow(nn)), function(i) { r <- nn[i, ]; r <- r[r != i]; r[seq_len(k)] }, integer(k)))
  g  <- igraph::simplify(igraph::make_graph(rbind(rep(seq_len(nrow(nb)), each = k), as.vector(t(nb))),
                                            n = nrow(nb), directed = FALSE))
  set.seed(0)
  args <- list(g, objective_function = "modularity", n_iterations = -1)
  args[[if ("resolution" %in% names(formals(igraph::cluster_leiden))) "resolution" else "resolution_parameter"]] <- resolution
  paste0("h", igraph::membership(do.call(igraph::cluster_leiden, args)))
}

cells_file <- function(set) file.path(C2, paste0("stepC2_cells_", set, ".csv.gz"))
projs <- list()
for (set in names(SETS)) {
  proj <- loadArchRProject(file.path(OUT, SETS[[set]]), showLogo = FALSE)
  stopifnot(nCells(proj) == N_AFTER[[set]])
  projs[[set]] <- proj
  if (file.exists(cells_file(set))) { cat(set, ": cell table exists, reusing it\n"); next }
  cat("\n==========", set, ":", nCells(proj), "nuclei ==========\n"); t0 <- Sys.time()

  proj <- addIterativeLSI(ArchRProj = proj, useMatrix = "TileMatrix", name = "IterativeLSI", iterations = 2,
    threads = 1, clusterParams = list(resolution = c(0.2), sampleCells = 10000, n.start = 10),
    varFeatures = 25000, dimsToUse = 1:30, force = TRUE)
  X <- getReducedDims(proj, "IterativeLSI")
  saveRDS(X, file.path(C2, paste0("stepC2_lsi_", set, ".rds")))
  cat(set, ": iterative LSI", ncol(X), "dimensions,", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

  htan <- readRDS(file.path(REF, "reference_htan_seurat.rds"))
  proj <- run_transfer(proj, htan, "cell_type", "HTAN"); rm(htan); invisible(gc())
  wu <- readRDS(file.path(REF, "reference_wu_seurat.rds"))
  proj <- run_transfer(proj, wu, "celltype_major", "WuMaj"); rm(wu); invisible(gc())
  cat(set, ": transfer done,", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

  cd <- getCellColData(proj)
  tab <- data.table(cellName = rownames(cd), Sample = cd$Sample, Donor = cd$Donor, Subtype = cd$Subtype,
                    AuthorLabel = cd$AuthorLabel,
                    predGroup_HTAN = cd$predGroup_HTAN, predScore_HTAN = cd$predScore_HTAN,
                    predGroup_WuMaj = cd$predGroup_WuMaj, predScore_WuMaj = cd$predScore_WuMaj)
  stopifnot(identical(tab$cellName, rownames(X)) || setequal(tab$cellName, rownames(X)))

  if (set == "authors_gate") {
    tab$Cluster <- leiden_clusters(X[tab$cellName, , drop = FALSE])
    cat(set, ": holdout clusters", length(unique(tab$Cluster)), "\n")
    gs <- getMatrixFromProject(proj, useMatrix = "GeneScoreMatrix")
    gnames <- rowData(gs)$name
    keep <- match(unlist(PANEL), gnames)
    if (anyNA(keep)) stop("panel genes missing: ", paste(unlist(PANEL)[is.na(keep)], collapse = ", "))
    gm <- assay(gs)[keep, tab$cellName, drop = FALSE]; rm(gs); invisible(gc())
    mc <- marker_calls(gm, unlist(PANEL), tab$Cluster)
    tab$MarkerCall <- mc$per_cell
    fwrite(mc$per_cluster, file.path(C2, "stepC2_test1_marker_clusters.csv"))
    fwrite(as.data.table(mc$z, keep.rownames = "cluster"), file.path(C2, "stepC2_test1_marker_zscores.csv"))
  } else {
    tab$Cluster <- NA_character_; tab$MarkerCall <- NA_character_
  }
  fwrite(tab, cells_file(set))
  cat(set, ": cell table written,", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
}

# ---- 2. Test 1, main set ------------------------------------------------------------------------
tab <- fread(cells_file("authors_gate"))
stopifnot(nrow(tab) == 50514L, !anyNA(tab$AuthorLabel))
auth <- to_cat(tab$AuthorLabel, AUTH_CAT)
t1 <- list(score_agreement(auth, to_cat(tab$predGroup_HTAN, HTAN_CAT), "reference_HTAN"),
           score_agreement(auth, to_cat(tab$predGroup_WuMaj, WU_CAT), "reference_Wu"),
           score_agreement(auth, to_cat(tab$MarkerCall, MARK_CAT), "marker_genes"))
fwrite(rbindlist(lapply(t1, `[[`, "summary")), file.path(C2, "stepC2_test1_summary.csv"))
fwrite(rbindlist(lapply(t1, `[[`, "recall")), file.path(C2, "stepC2_test1_recall.csv"))
fwrite(rbindlist(lapply(t1, `[[`, "confusion")), file.path(C2, "stepC2_test1_confusion.csv"))
cat("\n=== Test 1: agreement with the authors' labels, main set ===\n")
print(rbindlist(lapply(t1, `[[`, "summary"))); print(rbindlist(lapply(t1, `[[`, "recall")))

# ---- 3. Tests 2 and 3, each set -----------------------------------------------------------------
row_keys <- function(se) {
  rr <- tryCatch(rowRanges(se), error = function(e) NULL)
  if (!is.null(rr) && length(rr) == nrow(se) && inherits(rr, "GRanges"))
    return(paste0(seqnames(rr), ":", start(rr), "-", end(rr)))
  rd <- rowData(se); paste0(rd$seqnames, ":", rd$start, "-", rd$end)
}
donor_counts <- function(proj, cells, donor_of_cell) {
  arrows <- getArrowFiles(proj); smp <- sub("#.*$", "", cells)
  donors <- sort(unique(donor_of_cell)); cnt <- matrix(0, length(PEAK_KEYS), length(donors),
                                                      dimnames = list(PEAK_KEYS, donors))
  for (s in names(arrows)) {
    cs <- cells[smp == s]; if (!length(cs)) next
    se <- getMatrixFromArrow(ArrowFile = arrows[[s]], useMatrix = "PeakMatrix", cellNames = cs,
                             ArchRProj = proj, binarize = FALSE, verbose = FALSE)
    k <- row_keys(se); m <- match(k, PEAK_KEYS)
    if (anyNA(m) || length(k) != length(PEAK_KEYS)) stop(s, ": PeakMatrix rows do not match the 627,812 regions")
    a <- assays(se)[[1]]; d <- donor_of_cell[match(colnames(a), cells)]
    for (dn in unique(d)) cnt[m, dn] <- cnt[m, dn] + Matrix::rowSums(a[, d == dn, drop = FALSE])
    rm(se, a); invisible(gc())
  }
  cnt
}

sw <- subset_weights()
t2_all <- list(); t3_all <- list()
for (set in names(SETS)) {
  proj <- projs[[set]]; tab <- fread(cells_file(set))
  tum <- if (set == "authors_gate") tab$AuthorLabel == "Tumour" else
    tab$predGroup_HTAN %in% EPI_HTAN & tab$predGroup_WuMaj %in% EPI_WU
  tt <- tab[tum]
  dsub <- unique(tt[, .(Donor, Subtype)])
  stopifnot(!anyDuplicated(dsub$Donor), nrow(dsub) == 15L, all(table(dsub$Subtype) == 5L))
  cat("\n==========", set, ": tumour nuclei", nrow(tt), "of", nrow(tab), "==========\n")
  cnt <- donor_counts(proj, tt$cellName, tt$Donor)
  donors <- colnames(cnt); dsub <- dsub[match(donors, dsub$Donor)]
  stopifnot(all(colSums(cnt) > 0))
  fwrite(data.table(Donor = donors, Subtype = dsub$Subtype, tumour_nuclei = as.integer(table(tt$Donor)[donors]),
                    reads_in_regions = colSums(cnt)), file.path(C2, paste0("stepC2_donors_", set, ".csv")))
  L <- log_cpm(cnt); rm(cnt); invisible(gc())

  # Test 2
  obs <- sapply(c("Basal", "HER2", "Luminal"), function(s) observed_subset(sw, which(dsub$Subtype == s)))
  tot <- list(); rows <- list()
  for (s in c("Basal", "HER2", "Luminal")) {
    tot[[s]] <- 0
    for (dir in c("opened", "closed")) {
      pk <- sets[subtype == s & direction == dir, peak]
      Ls <- L[pk, , drop = FALSE]
      conc <- concordance_over_subsets(Ls, sw$W, dir)
      sig  <- signed_effect_over_subsets(Ls, sw$W, dir)
      tot[[s]] <- tot[[s]] + sig
      k <- conc[obs[[s]]]; n <- length(pk)
      rows[[length(rows) + 1]] <- data.table(set = set, subtype = s, direction = dir, regions = n,
        concordant = k, fraction = k / n,
        p_binomial = binom.test(k, n, 0.5, alternative = "greater")$p.value,
        mean_signed_effect = sig[obs[[s]]] / n, p_permutation = perm_p(sig, sig[obs[[s]]]))
    }
  }
  t2 <- rbindlist(rows)
  pn <- pooled_null(sw, tot$Basal, tot$HER2, tot$Luminal)
  pobs <- tot$Basal[obs[["Basal"]]] + tot$HER2[obs[["HER2"]]] + tot$Luminal[obs[["Luminal"]]]
  t2 <- rbind(t2, data.table(set = set, subtype = "pooled", direction = "all six", regions = sum(t2$regions),
    concordant = sum(t2$concordant), fraction = sum(t2$concordant) / sum(t2$regions),
    p_binomial = binom.test(sum(t2$concordant), sum(t2$regions), 0.5, alternative = "greater")$p.value,
    mean_signed_effect = pobs / sum(t2$regions), p_permutation = perm_p(pn, pobs)))
  t2_all[[set]] <- t2
  cat("=== Test 2:", set, "===\n"); print(t2)

  # Test 3
  lum <- donors[dsub$Subtype == "Luminal"]; bas <- donors[dsub$Subtype == "Basal"]
  x <- rowMeans(L[er$peak, lum, drop = FALSE]) - rowMeans(L[er$peak, bas, drop = FALSE])
  xp <- x[er$class == "ERpos_only"]; xn <- x[er$class == "ERneg_only"]
  wt <- wilcox.test(xp, xn, alternative = "greater")
  t3_all[[set]] <- data.table(set = set, ERpos_only = length(xp), ERneg_only = length(xn),
    median_ERpos = median(xp), median_ERneg = median(xn), W = unname(wt$statistic), p_mann_whitney = wt$p.value)
  fwrite(data.table(peak = er$peak, class = er$class, log2_luminal_over_basal = x),
         file.path(C2, paste0("stepC2_test3_elements_", set, ".csv")))
  cat("=== Test 3:", set, "===\n"); print(t3_all[[set]])
}
fwrite(rbindlist(t2_all), file.path(C2, "stepC2_test2.csv"))
fwrite(rbindlist(t3_all), file.path(C2, "stepC2_test3.csv"))

writeLines(c(format(Sys.time()), "pre-specification: the project notes"), DONE)
cat("DONE_MARKER\n")
