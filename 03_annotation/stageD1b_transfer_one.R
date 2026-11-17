.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(Seurat)})
a <- commandArgs(trailingOnly=TRUE)              # tag  ref_rds  group_col
tag <- a[1]; ref_rds <- a[2]; grp <- a[3]
addArchRThreads(16); addArchRGenome("hg38"); set.seed(1)
B <- "/path/to/project/scarlet/build"; OUT <- file.path(B,"annotation_rna/outputs")
proj <- loadArchRProject(file.path(B,"SCARLET_Atlas_full"), showLogo=FALSE)
cat("atlas cells:", nCells(proj), "| pass:", tag, "| group:", grp, "\n")
se <- readRDS(ref_rds)
set.seed(1); g <- as.character(se@meta.data[[grp]])
idx <- unlist(lapply(split(seq_along(g), g), function(ix) if(length(ix)>3000) sample(ix,3000) else ix), use.names=FALSE)
se <- se[, idx]; se <- se[, !is.na(se@meta.data[[grp]])]
cat("ref cells (downsampled):", ncol(se), "| groups:", length(unique(se@meta.data[[grp]])), "\n")
proj <- addGeneIntegrationMatrix(proj, useMatrix="GeneScoreMatrix", matrixName=paste0("GIM_",tag),
          reducedDims="Harmony", seRNA=se, addToArrow=FALSE, groupRNA=grp,
          nameCell=paste0("predCell_",tag), nameGroup=paste0("predGroup_",tag),
          nameScore=paste0("predScore_",tag), force=TRUE, threads=16)
cc <- getCellColData(proj)
out <- data.frame(cell=rownames(cc),
  predGroup=cc[[paste0("predGroup_",tag)]], predScore=cc[[paste0("predScore_",tag)]])
colnames(out) <- c("cell", paste0("predGroup_",tag), paste0("predScore_",tag))
data.table::fwrite(out, file.path(OUT, paste0("pred_",tag,"_v2rna.csv")))
cat("median score:", round(median(out[[3]],na.rm=TRUE),3), "| wrote pred_",tag,"_v2rna.csv\n", sep="")
cat("DONE_MARKER\n")
