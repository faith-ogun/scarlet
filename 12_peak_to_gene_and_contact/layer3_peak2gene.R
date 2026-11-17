# Layer 3 — peak-to-gene linkage (RIGOROUS: integrate real matched scRNA, then correlate). Part of the SCARLET analysis code (12_peak_to_gene_and_contact).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths(c("/path/to/project/R_libs_seurat4","/path/to/project/R_libs"))  # Seurat v4 first (ArchR compat)
suppressMessages({library(ArchR); library(data.table); library(Seurat)})
cat("Seurat version:",as.character(packageVersion("Seurat")),"| SeuratObject:",as.character(packageVersion("SeuratObject")),"\n")
addArchRThreads(16); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
# Read pre-extracted plain counts+meta (extracted under Seurat v5; version-agnostic) -> build clean v4 object
refdat<-readRDS(file.path(B,"rna_reference/reference_htan_counts.rds"))
ref<-CreateSeuratObject(counts=refdat$counts, meta.data=refdat$meta)   # Seurat v4 -> classic v4 Assay
DefaultAssay(ref)<-"RNA"; ref<-NormalizeData(ref, verbose=FALSE)
cat("ref: Seurat",as.character(packageVersion("Seurat")),"| assay",class(ref[["RNA"]])[1],"| dim",paste(dim(ref),collapse="x"),"\n")
cat("integrating RNA (groupRNA=cell_type) into",nCells(proj),"ATAC cells...\n")
proj<-addGeneIntegrationMatrix(proj, useMatrix="GeneScoreMatrix", matrixName="GeneIntegrationMatrix",
        reducedDims="Harmony", seRNA=ref, addToArrow=TRUE, groupRNA="cell_type",
        nameCell="predRNA_cell", nameGroup="predRNA_group", nameScore="predRNA_score", force=TRUE)
saveArchRProject(proj, outputDirectory=file.path(B,"SCARLET_Atlas_full"), load=FALSE)
cat("matrices now:",paste(getAvailableMatrices(proj),collapse=", "),"\n")
proj<-addPeak2GeneLinks(proj, reducedDims="Harmony", useMatrix="GeneIntegrationMatrix")
saveArchRProject(proj, outputDirectory=file.path(B,"SCARLET_Atlas_full"), load=FALSE)
p2g<-getPeak2GeneLinks(proj, corCutOff=0.45, FDRCutOff=1e-4, resolution=1, returnLoops=FALSE)
saveRDS(p2g, file.path(OUT,"Layer3_peak2gene.rds"))
pk<-metadata(p2g)$peakSet; gn<-metadata(p2g)$geneSet
dt<-as.data.table(p2g)
dt[, peak:=paste0(as.character(seqnames(pk)),":",start(pk),"-",end(pk))[idxATAC]]
dt[, gene:=gn$name[idxRNA]]
fwrite(dt[,.(peak,gene,Correlation,FDR,VarQATAC,VarQRNA)][order(-Correlation)], file.path(OUT,"Layer3_peak2gene_links.csv"))
cat("=== Layer 3 peak-to-gene ===\n")
cat("significant links:",nrow(dt)," | unique genes:",uniqueN(dt$gene)," | unique peaks:",uniqueN(dt$peak),"\n")
hm<-tryCatch(plotPeak2GeneHeatmap(proj, groupBy="celltype_v3"),error=function(e){cat("heatmap err:",conditionMessage(e),"\n");NULL})
if(!is.null(hm)) tryCatch(plotPDF(hm,name="Layer3_Peak2Gene_Heatmap",ArchRProj=proj,addDOC=FALSE,width=10,height=8),error=function(e)NULL)
cat("DONE_MARKER\n")
