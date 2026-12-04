.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(Seurat); library(data.table); library(Matrix)})
# One thread for iterative LSI, as discovery and Step C2 ran it; eight for reference transfer.
addArchRThreads(1); addArchRGenome("hg38"); set.seed(1)
ROOT <- Sys.getenv("SCARLET_ROOT"); if (!nzchar(ROOT)) stop("SCARLET_ROOT is not set")

# Step D2 of the Sundaram et al. 2024 TCGA breast holdout: the atlas's cell states applied to the holdout,
# For the post hoc follow-ups to Step C2. Plan, fixed before this ran:
#
# A. All 23 states. The atlas's celltype_v3 is transferred to every holdout nucleus with
#    addGeneIntegrationMatrix(), the machinery of Step C2 test 1, on each set's own iterative LSI at the
#    C2 settings. The reference is the discovery GeneScoreMatrix, at most 3,000 nuclei per state at
#    set.seed(1). Cycling_T (911 nuclei) is one of the 23 atlas states and is in the reference; it is
#    excluded only from Layer 2b.
# B. Immune and stromal subclustering, as the atlas did it (build/annotation_rna/scripts/
#    stageH_immune_fineTransfer.R), main set only. The immune subset is every C2 cluster whose marker
#    call is T_cell, B_cell or myeloid; the stromal subset every cluster called fibroblast or endothelial.
#    Each is re-embedded alone (addIterativeLSI on the TileMatrix, 25,000 features, 30 dimensions, two
#    iterations, as stageH) and clustered with addClusters at resolution 2.0, as stageH. No Harmony: the
#    holdout is one cohort (as C2). The immune subset also gets stageH's fine transfer of HTAN
#    cell_type_specific2 (at most 1,500 cells per category, set.seed(1)) and stageH's collapse to 11 types.
#    The 24-gene panel (Table SM42) is applied per subcluster locally, from the per-nucleus panel scores
#    saved here, by the C2 rule.
# C. Pseudobulk at the 627,812 regions: donor x transferred state (both sets), donor x refined cluster
#    (main set: C2 clusters, with the immune and stromal clusters replaced by their subclusters).
#
# Inputs : build/holdout_sundaram_archr/Project_authors_gate, Project_first_pass_gate (Steps B, C1)
#          build/holdout_sundaram_archr/stepC2/ (cell tables, LSI, marker cluster calls)
#          build/holdout_sundaram_archr/discovery_peakset_627812.rds (Step C1)
#          build/SCARLET_Atlas_full (discovery, read only: cellColData, GeneScoreMatrix)
#          build/rna_reference/reference_htan_fine.rds (the stageH reference)
# Outputs, under build/holdout_sundaram_archr/stepD2/:
#   stepD2_reference_celltype_v3.rds          the discovery reference, reused if present
#   stepD2_cells_<set>.csv.gz                 per nucleus: transferred state, score, matched cell
#   stepD2_subclusters_authors_gate.csv.gz    per nucleus of the two subsets: subcluster, fine immune call
#   stepD2_panel_scores_authors_gate.csv.gz   per nucleus: the 24 panel genes' gene scores
#   stepD2_<name>_counts.rds, _groups.csv     pseudobulk, as in Step D1
#   STEPD2_DONE (one level up), written last
#
# DRYRUN=1 caps the reference at 30 nuclei per state, the main set at 3,000 nuclei, skips the
# sensitivity set, and writes to stepD2_dryrun/.
#
# HOLDOUT AND DISCOVERY ARE NEVER MERGED. Nothing is written to the discovery project or to the Arrow files.

source(file.path(ROOT, "hpc", "holdout_sundaram", "stepD_functions.R"))
source(file.path(ROOT, "hpc", "holdout_sundaram", "stepC2_functions.R"))     # PANEL

DRY  <- nzchar(Sys.getenv("DRYRUN"))
B    <- file.path(ROOT, "build")
DISC <- file.path(B, "SCARLET_Atlas_full")
OUT  <- normalizePath(file.path(B, "holdout_sundaram_archr"), mustWork = TRUE)
C2   <- file.path(OUT, "stepC2")
D2   <- file.path(OUT, if (DRY) "stepD2_dryrun" else "stepD2"); dir.create(D2, showWarnings = FALSE)
REF  <- file.path(B, "rna_reference")
DONE <- file.path(OUT, "STEPD2_DONE")
SETS <- c(authors_gate = "Project_authors_gate", first_pass_gate = "Project_first_pass_gate")
N_AFTER <- c(authors_gate = 50514L, first_pass_gate = 67927L)    # Step B, job 5353497
CAP_V3   <- if (DRY) 30L else 3000L
CAP_FINE <- if (DRY) 30L else 1500L

cat("R      :", R.version.string, "\n")
for (p in c("ArchR", "Seurat", "SeuratObject")) cat(sprintf("%-7s:", p), as.character(packageVersion(p)), "\n")
cat("dry run:", DRY, "\n\n")
stopifnot(file.exists(file.path(OUT, "STEPC2_DONE")))
if (!DRY && file.exists(DONE)) stop("STEPD2_DONE exists; Step D2 already finished")
setwd(OUT)

ps <- readRDS(file.path(OUT, "discovery_peakset_627812.rds"))
PEAK_KEYS <- paste0(seqnames(ps), ":", start(ps), "-", end(ps))
stopifnot(length(PEAK_KEYS) == 627812L, !anyDuplicated(PEAK_KEYS))
mins <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
out_file <- function(x) file.path(D2, x)

# ---- A1. The discovery reference: GeneScoreMatrix, at most 3,000 nuclei per state --------------------
ref_file <- out_file("stepD2_reference_celltype_v3.rds")
if (!file.exists(ref_file)) {
  t0 <- Sys.time()
  disc <- loadArchRProject(DISC, showLogo = FALSE)
  cd <- getCellColData(disc, c("Sample", "celltype_v3"))
  stopifnot(nrow(cd) == 511503L, length(unique(cd$celltype_v3)) == 23L)
  g <- as.character(cd$celltype_v3)
  set.seed(1)                                       # the downsample of stageD1_transfer.R
  idx <- unlist(lapply(split(seq_along(g), g), function(ix) if (length(ix) > CAP_V3) sample(ix, CAP_V3) else ix),
                use.names = FALSE)
  cells <- rownames(cd)[idx]; smp <- sub("#.*$", "", cells); arrows <- getArrowFiles(disc)
  stopifnot(all(smp %in% names(arrows)))
  mats <- list(); genes <- NULL
  for (s in unique(smp)) {
    se <- getMatrixFromArrow(ArrowFile = arrows[[s]], useMatrix = "GeneScoreMatrix", cellNames = cells[smp == s],
                             ArchRProj = disc, verbose = FALSE)
    gn <- rowData(se)$name
    if (is.null(genes)) genes <- gn else stopifnot(identical(genes, gn))
    mats[[s]] <- assays(se)[[1]]; rm(se)
  }
  m <- do.call(cbind, mats); rm(mats, disc); invisible(gc())
  if (anyDuplicated(genes)) cat("duplicated gene names made unique:", sum(duplicated(genes)), "\n")
  rownames(m) <- make.unique(genes)
  meta <- data.frame(celltype_v3 = as.character(cd[colnames(m), "celltype_v3"]), row.names = colnames(m))
  ref <- CreateSeuratObject(counts = m, meta.data = meta)
  save_part(ref, ref_file)
  cat("reference:", ncol(ref), "nuclei,", nrow(ref), "genes,", mins(t0), "min\n")
  print(table(ref$celltype_v3)); rm(ref, m); invisible(gc())
}

transfer_v3 <- function(proj) {
  ref <- readRDS(ref_file)
  stopifnot(length(unique(ref$celltype_v3)) == 23L)
  addGeneIntegrationMatrix(proj, useMatrix = "GeneScoreMatrix", matrixName = "GIM_v3",
    reducedDims = "IterativeLSI", seRNA = ref, addToArrow = FALSE, groupRNA = "celltype_v3",
    nameCell = "predCell_v3", nameGroup = "predGroup_v3", nameScore = "predScore_v3", force = TRUE, threads = 8)
}

c2_lsi <- function(proj, set) {                      # the C2 call, unchanged
  proj <- addIterativeLSI(ArchRProj = proj, useMatrix = "TileMatrix", name = "IterativeLSI", iterations = 2,
    threads = 1, clusterParams = list(resolution = c(0.2), sampleCells = 10000, n.start = 10),
    varFeatures = 25000, dimsToUse = 1:30, force = TRUE)
  X <- getReducedDims(proj, "IterativeLSI"); old <- file.path(C2, paste0("stepC2_lsi_", set, ".rds"))
  if (!DRY && file.exists(old)) {
    Y <- readRDS(old); Y <- Y[rownames(X), , drop = FALSE]
    r <- if (ncol(Y) == ncol(X)) round(abs(diag(cor(X, Y))), 4) else NA
    cat(set, ": LSI against C2's: max |difference|", signif(max(abs(X - Y)), 3), "; per-dimension |r| min",
        min(r), "\n")
  }
  proj
}

load_set <- function(set) {
  proj <- loadArchRProject(file.path(OUT, SETS[[set]]), showLogo = FALSE)
  stopifnot(nCells(proj) == N_AFTER[[set]])
  if (DRY) { set.seed(1); proj <- proj[sort(sample(getCellNames(proj), 3000)), ] }
  proj
}

cells_v3 <- function(set) out_file(paste0("stepD2_cells_", set, ".csv.gz"))
run_set_transfer <- function(set) {
  if (file.exists(cells_v3(set))) { cat(set, ": state table exists, reusing it\n"); return(invisible()) }
  t0 <- Sys.time(); proj <- load_set(set)
  cat("\n==========", set, ":", nCells(proj), "nuclei ==========\n")
  proj <- c2_lsi(proj, set); cat(set, ": iterative LSI,", mins(t0), "min\n")
  proj <- transfer_v3(proj); cat(set, ": transfer,", mins(t0), "min\n")
  cd <- getCellColData(proj)
  tab <- data.table(cellName = rownames(cd), Sample = cd$Sample, Donor = cd$Donor, Subtype = cd$Subtype,
                    AuthorLabel = cd$AuthorLabel, predGroup_v3 = cd$predGroup_v3, predScore_v3 = cd$predScore_v3,
                    predCell_v3 = cd$predCell_v3)
  fwrite(tab, cells_v3(set))
  cat(set, ": state table written,", mins(t0), "min\n"); print(tab[, .N, by = predGroup_v3][order(-N)])
}

# ---- A2. Main set: transfer ---------------------------------------------------------------------------
run_set_transfer("authors_gate")

# ---- B. Main set: immune and stromal subclustering, fine immune transfer, panel scores -----------------
sub_file <- out_file("stepD2_subclusters_authors_gate.csv.gz")
pan_file <- out_file("stepD2_panel_scores_authors_gate.csv.gz")
if (!file.exists(sub_file) || !file.exists(pan_file)) {
  t0 <- Sys.time(); proj <- load_set("authors_gate")
  c2 <- fread(file.path(C2, "stepC2_cells_authors_gate.csv.gz"))[cellName %in% getCellNames(proj)]
  mk <- fread(file.path(C2, "stepC2_test1_marker_clusters.csv"))
  SUBSETS <- list(immune = mk[call %in% c("T_cell", "B_cell", "myeloid"), cluster],
                  stromal = mk[call %in% c("fibroblast", "endothelial"), cluster])
  cat("subsets from the C2 marker calls: immune", paste(SUBSETS$immune, collapse = ", "),
      "| stromal", paste(SUBSETS$stromal, collapse = ", "), "\n")
  if (!DRY) stopifnot(setequal(SUBSETS$immune, c("h2", "h12", "h15")), setequal(SUBSETS$stromal, "h3"))

  coll <- function(x) { x <- as.character(x)        # copied from stageH_immune_fineTransfer.R
    fifelse(grepl("Treg", x), "Treg", fifelse(grepl("^NK|NKT", x), "NK",
    fifelse(grepl("CD4", x) | x == "Mixed_T", "CD4_T", fifelse(grepl("CD8|CTL|exhaust|Exhaust", x), "CD8_T",
    fifelse(grepl("Proliferating_T|proliferating", x), "Cycling_T",
    fifelse(grepl("Macrophage|Mono_Macro", x), "Macrophage", fifelse(x == "Monocyte", "Monocyte",
    fifelse(grepl("DC", x), "DC", fifelse(x == "Mast", "Mast", fifelse(x == "B", "B_cell",
    fifelse(x == "Plasma", "Plasma", "Other_nonimmune"))))))))))) }
  imm_cats <- c("Treg", "NK", "NKT", "CD4_Memory", "CD4_1", "CD4_Tfh", "CD4_T", "CD4_T_activated", "Mixed_T",
    "CD8_Effector_Memory", "CD8_1", "CD8_T", "CD8_CTL", "Exhausted_CD8", "CD8_T_exhausted", "CD8_T_preexhausted_GZMK+",
    "Pre-exhausted_T_IFN_responding", "CD8_T_proliferating", "Proliferating_T", "Monocyte", "Macrophage", "Mono_Macro",
    "cDC1", "cDC2", "pDC", "DC", "Mast", "B", "Plasma")      # stageH, verbatim

  subs <- rbindlist(lapply(names(SUBSETS), function(nm) {
    cells <- c2[Cluster %in% SUBSETS[[nm]], cellName]
    sub <- proj[cells, ]
    sub <- addIterativeLSI(sub, useMatrix = "TileMatrix", name = "LSI_sub", varFeatures = 25000, dimsToUse = 1:30,
                           iterations = 2, threads = 1, force = TRUE)
    sub <- addClusters(sub, reducedDims = "LSI_sub", name = "subC", resolution = 2.0, force = TRUE)
    res <- data.table(cellName = getCellNames(sub), subset = nm, subcluster = paste0(nm, "_", sub$subC),
                      fineSpec = NA_character_, fineScore = NA_real_)
    if (nm == "immune") {
      ref <- readRDS(file.path(REF, "reference_htan_fine.rds"))
      ref <- subset(ref, cells = colnames(ref)[ref$cell_type_specific2 %in% imm_cats])
      g <- as.character(ref$cell_type_specific2); set.seed(1)
      idx <- unlist(lapply(split(seq_along(g), g), function(ix) if (length(ix) > CAP_FINE) sample(ix, CAP_FINE) else ix),
                    use.names = FALSE)
      ref <- subset(ref, cells = colnames(ref)[idx])
      cat("fine immune reference:", ncol(ref), "cells,", length(unique(ref$cell_type_specific2)), "categories\n")
      sub <- addGeneIntegrationMatrix(sub, useMatrix = "GeneScoreMatrix", matrixName = "GIM_fine",
        reducedDims = "LSI_sub", seRNA = ref, addToArrow = FALSE, groupRNA = "cell_type_specific2",
        nameCell = "fc", nameGroup = "fineSpec", nameScore = "fineScore", force = TRUE, threads = 8)
      cd <- getCellColData(sub); res$fineSpec <- cd[res$cellName, "fineSpec"]; res$fineScore <- cd[res$cellName, "fineScore"]
    }
    cat(nm, ":", length(cells), "nuclei,", length(unique(res$subcluster)), "subclusters,", mins(t0), "min\n")
    res
  }))
  subs[, immune_fine := ifelse(is.na(fineSpec), NA_character_, coll(fineSpec))]
  fwrite(subs, sub_file)
  print(subs[, .N, by = .(subset, subcluster)][order(subset, subcluster)])
  print(subs[subset == "immune", .N, by = immune_fine][order(-N)])

  gs <- getMatrixFromProject(proj, useMatrix = "GeneScoreMatrix")
  keep <- match(unlist(PANEL), rowData(gs)$name)
  if (anyNA(keep)) stop("panel genes missing: ", paste(unlist(PANEL)[is.na(keep)], collapse = ", "))
  gm <- as.matrix(assay(gs)[keep, , drop = FALSE]); rownames(gm) <- unlist(PANEL); rm(gs); invisible(gc())
  pan <- data.table(cellName = colnames(gm), t(gm))
  fwrite(pan, pan_file)
  cat("panel scores written:", nrow(pan), "nuclei,", mins(t0), "min\n")
  rm(proj); invisible(gc())
}

# ---- C1. Main set: pseudobulk ------------------------------------------------------------------------
write_pb <- function(cnt, groups, name) {
  # Align by name: base sort() follows the locale and data.table order() does not (dry run 5358931).
  groups <- groups[match(colnames(cnt), groups$group)]
  stopifnot(identical(colnames(cnt), groups$group), identical(rownames(cnt), PEAK_KEYS))
  groups$reads_in_regions <- Matrix::colSums(cnt)
  save_part(cnt, out_file(paste0("stepD2_", name, "_counts.rds")))
  fwrite(groups, out_file(paste0("stepD2_", name, "_groups.csv")))
  cat(name, ":", ncol(cnt), "groups,", sum(groups$nuclei), "nuclei\n")
}
pb_done <- function(name) file.exists(out_file(paste0("stepD2_", name, "_groups.csv")))

if (!pb_done("authors_gate_donor_state") || !pb_done("authors_gate_donor_refined_cluster")) {
  t0 <- Sys.time(); proj <- load_set("authors_gate")
  tab <- fread(cells_v3("authors_gate"))
  tab[, group := paste(Donor, predGroup_v3, sep = "|")]
  cnt <- group_counts(proj, tab$cellName, tab$group, PEAK_KEYS)
  write_pb(cnt, tab[, .(Donor = Donor[1], Subtype = Subtype[1], state = predGroup_v3[1], nuclei = .N), by = group][order(group)],
           "authors_gate_donor_state")
  c2 <- fread(file.path(C2, "stepC2_cells_authors_gate.csv.gz"))[cellName %in% tab$cellName]
  subs <- fread(sub_file)
  c2[subs, Cluster := i.subcluster, on = "cellName"]
  c2[, group := paste(Donor, Cluster, sep = "|")]
  cnt <- group_counts(proj, c2$cellName, c2$group, PEAK_KEYS)
  write_pb(cnt, c2[, .(Donor = Donor[1], Subtype = Subtype[1], refined_cluster = Cluster[1], nuclei = .N), by = group][order(group)],
           "authors_gate_donor_refined_cluster")
  rm(cnt, proj); invisible(gc()); cat("main-set pseudobulk:", mins(t0), "min\n")
}

# ---- A3 and C2. Sensitivity set: transfer and pseudobulk ----------------------------------------------
if (!DRY) {
  run_set_transfer("first_pass_gate")
  if (!pb_done("first_pass_gate_donor_state")) {
    t0 <- Sys.time(); proj <- load_set("first_pass_gate")
    tab <- fread(cells_v3("first_pass_gate"))
    tab[, group := paste(Donor, predGroup_v3, sep = "|")]
    cnt <- group_counts(proj, tab$cellName, tab$group, PEAK_KEYS)
    write_pb(cnt, tab[, .(Donor = Donor[1], Subtype = Subtype[1], state = predGroup_v3[1], nuclei = .N), by = group][order(group)],
             "first_pass_gate_donor_state")
    rm(cnt, proj); invisible(gc()); cat("sensitivity-set pseudobulk:", mins(t0), "min\n")
  }
  writeLines(format(Sys.time()), DONE)
}
cat("DONE_MARKER\n")
