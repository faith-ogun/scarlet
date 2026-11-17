# Task17 Stage D0: build the two reference Seurat objects for label transfer.
# HTAN: merge 27 Level-4 objects (RNA counts + cell_type). Wu: from mtx + metadata.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(Seurat); library(Matrix); library(data.table)})
B   <- "/path/to/project/scarlet/build"
OUT <- file.path(B,"annotation_rna/outputs"); REF <- file.path(B,"rna_reference")

## ---------- HTAN merged reference ----------
files <- list.files(file.path(REF,"htan_wustl_level4"), pattern="\\.rds$", full.names=TRUE)
cat("HTAN objects:", length(files), "\n")
objs <- list()
for(f in files){
  s <- sub("\\.rds$","",basename(f))
  o <- tryCatch(readRDS(f), error=function(e){cat("ERR",s,"\n");NULL}); if(is.null(o)) next
  md <- o@meta.data
  if(!"cell_type" %in% colnames(md)){ rm(o); next }
  cnts <- tryCatch(GetAssayData(o, assay="RNA", layer="counts"), error=function(e) NULL)
  if(is.null(cnts) || nrow(cnts)==0){ rm(o); gc(); next }
  meta <- data.frame(cell_type=as.character(md$cell_type),
                     cell_type_specific2=if("cell_type_specific2"%in%colnames(md)) as.character(md$cell_type_specific2) else NA,
                     htan_sample=s, row.names=colnames(cnts))
  keep <- !is.na(meta$cell_type)
  mini <- CreateSeuratObject(counts=cnts[,keep,drop=FALSE], meta.data=meta[keep,,drop=FALSE])
  objs[[s]] <- mini
  cat(sprintf("  %-16s %d cells\n", s, ncol(mini))); rm(o,cnts,mini); gc(verbose=FALSE)
}
htan <- if(length(objs)>1) merge(objs[[1]], objs[-1], add.cell.ids=names(objs)) else objs[[1]]
htan <- JoinLayers(htan)
cat("HTAN merged:", ncol(htan), "cells x", nrow(htan), "genes\n")
print(sort(table(htan$cell_type), decreasing=TRUE))
saveRDS(htan, file.path(REF,"reference_htan_seurat.rds")); rm(objs,htan); gc()

## ---------- Wu reference ----------
wd <- file.path(REF,"wu_2021_GSE176078/Wu_etal_2021_BRCA_scRNASeq")
cat("\nWu: reading mtx...\n")
m  <- readMM(file.path(wd,"count_matrix_sparse.mtx"))
g  <- fread(file.path(wd,"count_matrix_genes.tsv"), header=FALSE)[[1]]
bc <- fread(file.path(wd,"count_matrix_barcodes.tsv"), header=FALSE)[[1]]
md <- fread(file.path(wd,"metadata.csv")); setnames(md, 1, "barcode")
# Mtx orientation: genes x cells expected
if(nrow(m)==length(g) && ncol(m)==length(bc)){ rownames(m)<-g; colnames(m)<-bc } else {
  m <- t(m); rownames(m)<-g; colnames(m)<-bc }
md <- as.data.frame(md); rownames(md) <- md$barcode; md <- md[bc,,drop=FALSE]
wu <- CreateSeuratObject(counts=m, meta.data=md)
cat("Wu:", ncol(wu), "cells x", nrow(wu), "genes\n")
print(sort(table(wu$celltype_major), decreasing=TRUE))
saveRDS(wu, file.path(REF,"reference_wu_seurat.rds"))
cat("DONE_MARKER\n")
