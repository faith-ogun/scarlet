# Layer 1a on annotation v3: TWO epithelial subtype contrasts (per supervisor). Part of the SCARLET analysis code (05_peaks_and_differential_accessibility).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table)})
addArchRThreads(16); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
cat("matrices:",paste(getAvailableMatrices(proj),collapse=", "),"| peakset:",length(getPeakSet(proj)),"\n")
# Celltype_v3 from source of truth
a<-fread(file.path(OUT,"cell_annotations.csv")); setkey(a,cell)
v3<-a[match(getCellNames(proj),cell),celltype_v3]
proj<-addCellColData(proj,data=v3,name="celltype_v3",cells=getCellNames(proj),force=TRUE)
# subtype per cell (positional) from saved tumour project
p386<-readRDS(file.path(B,"SCARLET_Atlas/Save-ArchR-Project.rds"))
s2s<-unique(as.data.frame(p386@cellColData)[,c("Sample","Subtype")]); m<-setNames(s2s$Subtype,s2s$Sample)
subv<-unname(m[getCellColData(proj)$Sample]); subv[is.na(subv)]<-"Normal"
mal_epi<-c("Luminal","Basal_like_EMT","HER2_Luminal","HER2_Epithelial","Luminal_TamR","Luminal_AR_high","Luminal_Proliferating")
norm_epi<-c("Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial")  # v3: real Basal_Myo only
tum_sub<-c("Basal","HER2","Luminal","Luminal_TamR","Luminal-HER2")
grp<-rep(NA_character_, nCells(proj))
grp[v3 %in% mal_epi]<-subv[v3 %in% mal_epi]
grp[v3 %in% norm_epi]<-"Normal"
tcnt<-table(grp); bigsub<-intersect(tum_sub, names(tcnt)[tcnt>=200])
grp[!(grp %in% c(bigsub,"Normal"))]<-NA
cat("\n=== DAgroup composition (v3) ===\n"); print(table(grp,useNA="ifany")); cat("subtypes used:",paste(bigsub,collapse=", "),"\n")
proj<-addCellColData(proj, data=grp, name="DAgroup", cells=getCellNames(proj), force=TRUE)
proj<-proj[ getCellNames(proj)[!is.na(getCellColData(proj)$DAgroup)], ]
cat("epithelial cells kept:",nCells(proj),"\n"); print(table(getCellColData(proj)$DAgroup))
bias<-c("TSSEnrichment","log10(nFrags)")
## A: subtype-vs-subtype (malignant only) -- BOTH groups explicit (ArchR subset bug #562)
projA<-proj[ getCellNames(proj)[getCellColData(proj)$DAgroup %in% bigsub], ]
mkA<-getMarkerFeatures(projA,"PeakMatrix",groupBy="DAgroup",useGroups=bigsub,bgdGroups=bigsub,bias=bias,testMethod="wilcoxon")
saveRDS(mkA,file.path(OUT,"Layer1a_v3_A_subtypeVsSubtype.rds"))
mlA<-getMarkers(mkA,cutOff="FDR<=0.05 & Log2FC>=1")
fwrite(data.table(Subtype=names(mlA),nDARs=sapply(mlA,nrow))[order(-nDARs)],file.path(OUT,"Layer1a_v3_A_subtypeVsSubtype_counts.csv"))
cat("\n=== A: subtype-vs-subtype DARs ===\n"); print(data.table(Subtype=names(mlA),nDARs=sapply(mlA,nrow)))
## B: each subtype vs NORMAL epithelium
mkB<-getMarkerFeatures(proj,"PeakMatrix",groupBy="DAgroup",useGroups=bigsub,bgdGroups="Normal",bias=bias,testMethod="wilcoxon")
saveRDS(mkB,file.path(OUT,"Layer1a_v3_B_subtypeVsNormal.rds"))
mlB<-getMarkers(mkB,cutOff="FDR<=0.05 & abs(Log2FC)>=1")
fwrite(data.table(Subtype=names(mlB),nDARs=sapply(mlB,nrow))[order(-nDARs)],file.path(OUT,"Layer1a_v3_B_subtypeVsNormal_counts.csv"))
cat("\n=== B: subtype-vs-NORMAL DARs ===\n"); print(data.table(Subtype=names(mlB),nDARs=sapply(mlB,nrow)))
for(nm in c("A","B")){ mk<-if(nm=="A")mkA else mkB
  hm<-tryCatch(plotMarkerHeatmap(mk,cutOff="FDR<=0.05 & abs(Log2FC)>=1",transpose=TRUE),error=function(e)NULL)
  if(!is.null(hm)) plotPDF(hm,name=paste0("Layer1a_v3_",nm,"_Heatmap"),ArchRProj=proj,addDOC=FALSE,width=10,height=7) }
cat("DONE_MARKER\n")
