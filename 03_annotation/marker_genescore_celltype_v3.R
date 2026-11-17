# Figure 1 panel B: marker gene activity per celltype_v3, the 23 FINAL states. Part of the SCARLET analysis code (03_annotation).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(Matrix); library(SummarizedExperiment)})
addArchRThreads(16); addArchRGenome("hg38"); set.seed(1)
ROOT <- "/path/to/project/scarlet"
OUT  <- file.path(ROOT, "analysis/layer1_accessibility/outputs")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

MARKERS <- list(
  Epithelial = c("EPCAM","KRT8","KRT18"), Basal = c("KRT5","KRT14","TP63"),
  Luminal = c("FOXA1","ESR1","GATA3"),    HER2 = c("ERBB2"), AR = c("AR"),
  Cycling = c("MKI67","TOP2A"),           T = c("CD3D","CD3E","CD8A"),
  Treg = c("FOXP3","IL2RA"),              NK = c("NKG7","GNLY"),
  B = c("CD79A","MS4A1","CD19"),          Plasma = c("MZB1","JCHAIN"),
  Myeloid = c("CD68","LYZ","ITGAX"),      DC = c("CLEC9A","CD1C"),
  Mast = c("TPSAB1","CPA3"),              Endothelial = c("PECAM1","VWF"),
  Fibroblast = c("COL1A1","PDGFRA","LUM")
)
genes <- unlist(MARKERS, use.names = FALSE)

proj <- loadArchRProject(file.path(ROOT, "build/SCARLET_Atlas_full"), showLogo = FALSE)
stopifnot(nCells(proj) == 511503L, length(getPeakSet(proj)) == 627812L)
cat(sprintf("guards passed: %s cells\n", format(nCells(proj), big.mark=",")))

ct <- as.character(getCellColData(proj, "celltype_v3")[,1])
keep <- !is.na(ct) & ct != "" & ct != "Low_Quality_Doublet"
cat(sprintf("cell types: %d, cells used: %s\n", length(unique(ct[keep])),
            format(sum(keep), big.mark=",")))

# GetMatrixFromProject FAILS HERE and the error is not obvious:
#   Error in cbind.Matrix : p[length(p)] cannot exceed 2^31-1
# It materialises the whole 511,503-cell by ~20,000-gene sparse matrix and blows R's 32-bit sparse
# index limit. Only 32 genes aggregated by cell type are needed, so use getGroupSE, which does the
# aggregation on the fly and never builds the per-cell matrix.
proj <- addCellColData(proj, data = ifelse(keep, ct, NA_character_),
                       name = "ct_for_markers", cells = getCellNames(proj), force = TRUE)
gse <- getGroupSE(proj, useMatrix = "GeneScoreMatrix", groupBy = "ct_for_markers",
                  divideN = TRUE, scaleTo = NULL)
rn <- rowData(gse)$name
miss <- setdiff(genes, rn)
if (length(miss)) cat("  markers absent from the matrix:", paste(miss, collapse=", "), "\n")
genes <- intersect(genes, rn)
A <- as.matrix(assay(gse))[match(genes, rn), , drop = FALSE]
rownames(A) <- genes
A <- A[, colnames(A) != "NA", drop = FALSE]          # the excluded Low_Quality_Doublet group
types <- colnames(A)
cat(sprintf("getGroupSE returned %d genes x %d groups\n", nrow(A), ncol(A)))

Z <- t(scale(t(A)))            # z ACROSS cell types, per gene
Z[!is.finite(Z)] <- NA_real_

lin <- rep(names(MARKERS), lengths(MARKERS)); names(lin) <- unlist(MARKERS, use.names = FALSE)
out <- data.table(gene = rep(rownames(Z), times = ncol(Z)),
                  celltype_v3 = rep(colnames(Z), each = nrow(Z)),
                  z = as.vector(Z), mean_activity = as.vector(A),
                  lineage = lin[rep(rownames(Z), times = ncol(Z))])
f <- file.path(OUT, "F1B_marker_genescore_celltype_v3.csv")
fwrite(out, f)
cat(sprintf("\nwrote %s  (%d genes x %d cell types)\n", f, nrow(Z), ncol(Z)))
nc <- table(ct[keep]); print(nc[order(-nc)])
cat("DONE_F1B_MARKERS\n")
