# Task17: rebuild the FULL 565,253-cell, 6-dataset atlas as a proper ArchR project (NON-destructive).
# Inputs: 88 Arrow files + snapatac2 clusters + harmony dims + umap/celltype CSVs. New path only.
.libPaths("/path/to/project/R_libs")
suppressMessages(library(ArchR))
addArchRThreads(8); addArchRGenome("hg38")
B   <- "/path/to/project/scarlet/build"
OUTDIR <- file.path(B,"SCARLET_Atlas_full")
arrows <- list.files(file.path(B,"SCARLET_Atlas/ArrowFiles"), pattern="\\.arrow$", full.names=TRUE)
cat("arrow files:", length(arrows), "\n")

# ---- template reducedDims structure from the existing (partial) project ----
proj0 <- loadArchRProject(file.path(B,"SCARLET_Atlas"), showLogo=FALSE)
rdName <- names(proj0@reducedDims)[1]
template <- proj0@reducedDims[[rdName]]
cat("reducedDims template from:", rdName, "| ncol matDR:", ncol(template$matDR), "\n")
rm(proj0); gc(verbose=FALSE)

# ---- build new project from arrows (do NOT copy 246GB of arrows) ----
proj <- ArchRProject(ArrowFiles=arrows, outputDirectory=OUTDIR, copyArrows=FALSE, showLogo=FALSE)
cat("project cells (pre-subset):", nCells(proj), "\n")

# ---- subset to the 565,253 atlas cells ----
cl  <- read.csv(file.path(B,"snapatac2_io/snapatac2_clusters.csv"), stringsAsFactors=FALSE) # cell,cluster
keep <- intersect(getCellNames(proj), cl$cell)
cat("cells in snapatac2:", nrow(cl), "| matched in arrows:", length(keep), "\n")
proj <- proj[keep, ]
rownames(cl) <- cl$cell; cl <- cl[keep, ]

# ---- cluster -> CellType map (1:1) from umap_coords ----
uc <- read.csv("/path/to/project/scarlet/analysis/layer1_accessibility/Plots/umap_coords_celltype.csv", stringsAsFactors=FALSE)
c2ct <- unique(uc[,c("Cluster","CellType")]); rownames(c2ct) <- c2ct$Cluster
cat("clusters:", nrow(c2ct), "| has Ambiguous:", "Ambiguous" %in% c2ct$CellType, "\n")

# ---- attach metadata ----
proj$Clusters <- cl$cluster
proj$CellType <- c2ct[cl$cluster, "CellType"]
samp <- proj$Sample
ds <- rep(NA_character_, length(samp))
ds[grepl("^ENCODE", samp)]                 <- "ENCODE_2021"
ds[grepl("^Pool",  samp)]                  <- "BhatNakshatri_2024"
ds[grepl("^(NT|PT|RT)_rep", samp)]         <- "Fang_2024"
ds[grepl("^Regner", samp)]                 <- "Regner2025"
ds[grepl("^(T_HT|I_HT)", samp)]            <- "HTAN_WUSTL"
ds[grepl("^P[0-9]", samp)]                 <- "Kumegawa_2022"
proj$Dataset <- ds
plat <- rep(NA_character_, length(samp))
plat[ds=="Kumegawa_2022"] <- "Bio-Rad_ddSEQ"
plat[ds=="ENCODE_2021"]   <- "sci-ATAC"
plat[ds %in% c("Fang_2024","Regner2025","BhatNakshatri_2024","HTAN_WUSTL")] <- "10x_Chromium"
proj$Platform <- plat
cat("\n=== Dataset ===\n"); print(table(proj$Dataset, useNA="ifany"))
cat("\n=== CellType ===\n"); print(sort(table(proj$CellType), decreasing=TRUE))

# ---- attach Harmony reducedDims (full matrix, template structure) ----
hm_dt <- data.table::fread(file.path(B,"snapatac2_io/harmony_matrix.csv"))
hm_cells <- hm_dt[[1]]; hm <- as.matrix(hm_dt[, -1]); rownames(hm) <- hm_cells
hm <- hm[getCellNames(proj), , drop=FALSE]
template$matDR <- hm
proj@reducedDims[["Harmony"]] <- template
cat("\nHarmony reducedDims attached:", nrow(hm), "x", ncol(hm), "\n")

# ---- attach existing UMAP embedding (v1) so we can recolour by v2 later ----
# Umap_coords has no cell id -> align by snapatac2 row order (both same pipeline export); verify via cluster col.
ok <- tryCatch({
  clfull <- read.csv(file.path(B,"snapatac2_io/snapatac2_clusters.csv"), stringsAsFactors=FALSE)
  if(nrow(uc)==nrow(clfull) && identical(uc$Cluster, clfull$cluster)){
    um <- uc[, c("UMAP1","UMAP2")]; rownames(um) <- clfull$cell
    um <- um[getCellNames(proj), , drop=FALSE]; colnames(um) <- c("UMAP_1","UMAP_2")
    proj@embeddings[["UMAP"]] <<- SimpleList(df = as.data.frame(um), params = list())
    TRUE
  } else FALSE
}, error=function(e){cat("UMAP attach error:", conditionMessage(e), "\n"); FALSE})
cat("UMAP embedding attached:", ok, "(if FALSE, recompute later — non-fatal)\n")

cat("\nGeneScoreMatrix present:", "GeneScoreMatrix" %in% getAvailableMatrices(proj), "\n")
saveArchRProject(proj, outputDirectory=OUTDIR, load=FALSE)
cat("SAVED full atlas to", OUTDIR, "| nCells:", nCells(proj), "\nDONE_MARKER\n")
