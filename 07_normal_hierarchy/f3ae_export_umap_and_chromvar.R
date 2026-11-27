# The atlas UMAP with cell barcodes (f3a_umap_with_barcodes.csv) and chromVAR deviations by state and along the differentiation axis. Part of the SCARLET analysis code (07_normal_hierarchy).
# Paths and the Slurm account are placeholders; see the repository README.
# Figure 3 panels A and E: the two things the local repo cannot supply.
#
# WHY THIS JOB EXISTS.
#
#   PANEL A, the differentiation axis painted on the normal-epithelial UMAP. The embedding already
#   on disk, analysis/layer1_accessibility/figures/umap_coords_celltype.csv, has columns
#   UMAP1, UMAP2, Cluster, CellType, Label and NO CELL BARCODE. It is 565,253 rows in atlas order
#   and nothing else, so it cannot be joined to s3_per_nucleus_scores.csv. Re-exported here WITH
#   rownames, which is the whole fix.
#
#   PANEL E, TF motif accessibility along the axis. The chromVAR file on disk,
#   chromVAR_markerTFs_celltype_v3.csv, is a per-group MARKER LIST, not a deviation matrix: of 728
#   motifs, ZERO appear in all six hierarchy labels and only four appear in the four well-powered
#   ones, because a motif is listed for a group only if it passed that group's marker test. A blank
#   means "not a marker here", NOT "no deviation here", so filling blanks with zero would fabricate
#   the panel. What is needed is the complete deviations matrix, which getGroupSE returns.
#
# THE TRAP THIS JOB AVOIDS, learned in marker_genescore_celltype_v3.R. getMatrixFromProject on the
# full 511,503-cell project dies with
#     Error in cbind.Matrix : p[length(p)] cannot exceed 2^31-1
# because it materialises the whole per-cell sparse matrix and blows R's 32-bit sparse index.
# getGroupSE aggregates on the fly and never builds it. So the CONTINUOUS version of panel E is
# done by writing an axis-bin column into cellColData and grouping on THAT, which gives motif
# accessibility along the axis without a per-cell matrix ever existing.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(SummarizedExperiment)})
addArchRThreads(16); addArchRGenome("hg38"); set.seed(1)
ROOT <- "/path/to/project/scarlet"
OUT  <- file.path(ROOT, "analysis/layer1_accessibility/outputs/s3_hierarchy")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SCORES <- file.path(OUT, "s3_per_nucleus_scores.csv")
stopifnot(file.exists(SCORES))

proj <- loadArchRProject(file.path(ROOT, "build/SCARLET_Atlas_full"), showLogo = FALSE)
stopifnot(nCells(proj) == 511503L, length(getPeakSet(proj)) == 627812L)
cat(sprintf("guards passed: %s cells, %s peaks\n",
            format(nCells(proj), big.mark=","), format(length(getPeakSet(proj)), big.mark=",")))

## ---------------------------------------------------------------- A, the embedding WITH barcodes
emb <- getEmbedding(proj, embedding = "UMAP", returnDF = TRUE)
stopifnot(!is.null(rownames(emb)), nrow(emb) == nCells(proj))
names(emb) <- c("UMAP1", "UMAP2")
emb$cell <- rownames(emb)
ccd <- getCellColData(proj, c("celltype_v3", "Sample"))
emb$celltype_v3 <- as.character(ccd$celltype_v3)[match(emb$cell, rownames(ccd))]
emb$sample      <- as.character(ccd$Sample)[match(emb$cell, rownames(ccd))]
emb <- emb[, c("cell", "UMAP1", "UMAP2", "celltype_v3", "sample")]
fwrite(emb, file.path(OUT, "f3a_umap_with_barcodes.csv"))
cat(sprintf("A: wrote %s rows WITH barcodes\n", format(nrow(emb), big.mark=",")))

## ------------------------------------------------- the axis, joined back onto the project by cell
sc <- fread(SCORES)
stopifnot(all(c("cell", "differentiation_axis") %in% names(sc)))
hit <- sum(sc$cell %in% getCellNames(proj))
cat(sprintf("axis join: %s of %s scored nuclei match cellNames\n",
            format(hit, big.mark=","), format(nrow(sc), big.mark=",")))
# If this trips, the barcode conventions have diverged and everything below would be silently wrong.
stopifnot(hit > 0.99 * nrow(sc))

NBIN <- 10
qs  <- quantile(sc$differentiation_axis, probs = seq(0, 1, length.out = NBIN + 1))
qs[1] <- -Inf; qs[length(qs)] <- Inf
sc$bin <- cut(sc$differentiation_axis, breaks = qs, labels = sprintf("axis%02d", 1:NBIN))
binvec <- rep(NA_character_, nCells(proj))
names(binvec) <- getCellNames(proj)
binvec[sc$cell] <- as.character(sc$bin)
proj <- addCellColData(proj, data = binvec, name = "f3_axis_bin",
                       cells = getCellNames(proj), force = TRUE)
cat("axis bins written to cellColData:\n"); print(table(binvec, useNA = "ifany"))

## ------------------------------------------------------- E, the COMPLETE deviations, two groupings
stopifnot("MotifMatrix" %in% getAvailableMatrices(proj))

se1 <- getGroupSE(proj, useMatrix = "MotifMatrix", groupBy = "celltype_v3", divideN = TRUE)
m1  <- assays(se1)[[grep("^z$|deviations", names(assays(se1)))[1]]]
d1  <- as.data.table(as.matrix(m1), keep.rownames = "motif")
fwrite(d1, file.path(OUT, "f3e_motif_deviations_by_celltype.csv"))
cat(sprintf("E: by celltype_v3, %d motifs x %d groups, NO missing values\n",
            nrow(d1), ncol(d1) - 1L))

# The continuous version, which is the Regner-equivalent: motif accessibility ALONG the axis.
sub <- proj[!is.na(getCellColData(proj, "f3_axis_bin")[, 1]), ]
se2 <- getGroupSE(sub, useMatrix = "MotifMatrix", groupBy = "f3_axis_bin", divideN = TRUE)
m2  <- assays(se2)[[grep("^z$|deviations", names(assays(se2)))[1]]]
d2  <- as.data.table(as.matrix(m2), keep.rownames = "motif")
fwrite(d2, file.path(OUT, "f3e_motif_deviations_by_axis_bin.csv"))
cat(sprintf("E: by axis bin, %d motifs x %d bins over %s nuclei\n",
            nrow(d2), ncol(d2) - 1L, format(nCells(sub), big.mark=",")))

cat("DONE_F3AE\n")
