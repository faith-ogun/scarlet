# Layer 1b on annotation v3: cell-type differential accessibility (PeakMatrix). Part of the SCARLET analysis code (05_peaks_and_differential_accessibility).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(BSgenome.Hsapiens.UCSC.hg38); library(TxDb.Hsapiens.UCSC.hg38.knownGene)})
addArchRThreads(16); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
MACS3<-"/path/to/project/macs2env/bin/macs3"
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
# Attach celltype_v3 from source-of-truth CSV
a<-fread(file.path(OUT,"cell_annotations.csv")); setkey(a,cell)
v3<-a[match(getCellNames(proj),cell),celltype_v3]
proj<-addCellColData(proj,data=v3,name="celltype_v3",cells=getCellNames(proj),force=TRUE)
# drop low-quality from DA
keep<-getCellNames(proj)[!is.na(proj$celltype_v3) & proj$celltype_v3!="Low_Quality_Doublet"]
proj<-proj[keep, ]
cat("cells for Layer1b v3:",nCells(proj),"| groups:",length(unique(proj$celltype_v3)),"\n"); print(table(proj$celltype_v3))
# FRESH peak calling on v3 groups
cat("Calling peaks on v3 groups with macs3 (fresh)...\n")
proj<-addGroupCoverages(proj, groupBy="celltype_v3", force=TRUE)
saveArchRProject(proj, outputDirectory=file.path(B,"SCARLET_Atlas_full"), load=FALSE)
proj<-addReproduciblePeakSet(proj, groupBy="celltype_v3", pathToMacs2=MACS3, force=TRUE)
proj<-addPeakMatrix(proj, force=TRUE)
saveArchRProject(proj, outputDirectory=file.path(B,"SCARLET_Atlas_full"), load=FALSE)
cat("peakset size:", length(tryCatch(getPeakSet(proj),error=function(e)NULL)), "\n")
mk<-getMarkerFeatures(proj, useMatrix="PeakMatrix", groupBy="celltype_v3",
     bias=c("TSSEnrichment","log10(nFrags)"), testMethod="wilcoxon")
saveRDS(mk, file.path(OUT,"Layer1b_v3_markersPeaks.rds"))
ml<-getMarkers(mk, cutOff="FDR<=0.05 & Log2FC>=1")
cnt<-data.table(CellType=names(ml), nDARs=sapply(ml,nrow))[order(-nDARs)]
fwrite(cnt, file.path(OUT,"Layer1b_v3_DAR_counts.csv")); cat("\n=== Layer1b v3 DARs per cell type ===\n"); print(cnt)
hm<-tryCatch(plotMarkerHeatmap(mk, cutOff="FDR<=0.05 & Log2FC>=1", transpose=TRUE), error=function(e){cat("heatmap err\n");NULL})
if(!is.null(hm)) plotPDF(hm, name="Layer1b_v3_DAR_Heatmap", ArchRProj=proj, addDOC=FALSE, width=12, height=8)
cat("DONE_MARKER\n")
