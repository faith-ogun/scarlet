# Task17 Stage D1: dual-reference label transfer onto the FULL atlas (non-destructive predictions).
# 3 passes: HTAN cell_type, Wu celltype_major (coarse consensus) + Wu celltype_minor (fine deep-dives).
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(Seurat)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
B <- "/path/to/project/scarlet/build"; REF <- file.path(B,"rna_reference"); OUT <- file.path(B,"annotation_rna/outputs")
proj <- loadArchRProject(file.path(B,"SCARLET_Atlas_full"), showLogo=FALSE)
cat("atlas cells:", nCells(proj), "\n")

# Class-balanced downsample of a reference (cap per group) for tractable anchor-finding
downsample <- function(se, grp, cap=3000){
  set.seed(1); g <- as.character(se@meta.data[[grp]]); idx <- unlist(lapply(split(seq_along(g), g),
    function(ix) if(length(ix)>cap) sample(ix, cap) else ix), use.names=FALSE)
  se[, idx]
}
run_transfer <- function(proj, se, grp, tag){
  se2 <- downsample(se, grp, 3000)
  se2 <- se2[, !is.na(se2@meta.data[[grp]])]
  cat("\n== transfer", tag, "== ref cells:", ncol(se2), "groups:", length(unique(se2@meta.data[[grp]])), "\n")
  proj <- addGeneIntegrationMatrix(proj, useMatrix="GeneScoreMatrix",
            matrixName=paste0("GIM_",tag), reducedDims="Harmony", seRNA=se2, addToArrow=FALSE,
            groupRNA=grp, nameCell=paste0("predCell_",tag), nameGroup=paste0("predGroup_",tag),
            nameScore=paste0("predScore_",tag), force=TRUE, threads=8)
  proj
}
htan <- readRDS(file.path(REF,"reference_htan_seurat.rds"))
proj <- run_transfer(proj, htan, "cell_type", "HTAN"); rm(htan); gc()
wu <- readRDS(file.path(REF,"reference_wu_seurat.rds"))
proj <- run_transfer(proj, wu, "celltype_major", "WuMaj")
proj <- run_transfer(proj, wu, "celltype_minor", "WuMin"); rm(wu); gc()

cc <- getCellColData(proj)
out <- data.frame(cell=rownames(cc), Sample=cc$Sample, Dataset=cc$Dataset, Cluster=cc$Clusters,
  CellType_v1=cc$CellType,
  predGroup_HTAN=cc$predGroup_HTAN,  predScore_HTAN=cc$predScore_HTAN,
  predGroup_WuMaj=cc$predGroup_WuMaj, predScore_WuMaj=cc$predScore_WuMaj,
  predGroup_WuMin=cc$predGroup_WuMin, predScore_WuMin=cc$predScore_WuMin)
data.table::fwrite(out, file.path(OUT,"cell_predictions_v2rna.csv"))
saveArchRProject(proj, outputDirectory=file.path(B,"SCARLET_Atlas_full"), load=FALSE)
cat("\nSAVED predictions:", nrow(out), "cells\n")
cat("median scores: HTAN", round(median(out$predScore_HTAN,na.rm=T),3),
    "WuMaj", round(median(out$predScore_WuMaj,na.rm=T),3),
    "WuMin", round(median(out$predScore_WuMin,na.rm=T),3), "\n")
cat("DONE_MARKER\n")
