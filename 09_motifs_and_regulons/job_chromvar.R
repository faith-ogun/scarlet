# JOB 5 — chromVAR TF-motif deviations (Layer 2). Reference-standard ArchR workflow.
.libPaths("/path/to/project/R_libs"); suppressMessages({library(ArchR);library(data.table)})
addArchRThreads(16); addArchRGenome("hg38")
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
# Attach celltype_v3 + a derived epithelial subtype
a<-fread(file.path(OUT,"cell_annotations.csv")); setkey(a,cell)
v3<-a[match(getCellNames(proj),cell),celltype_v3]
proj<-addCellColData(proj,data=v3,name="celltype_v3",cells=getCellNames(proj),force=TRUE)
map<-c(Basal_like_EMT="Basal",HER2_Epithelial="HER2",HER2_Luminal="HER2",Luminal="Luminal",
       Luminal_Proliferating="Luminal",Luminal_AR_high="Luminal",Luminal_TamR="Luminal_TamR")
sub<-unname(map[v3]); proj<-addCellColData(proj,data=sub,name="SubtypeDerived",cells=getCellNames(proj),force=TRUE)
# motif annotations + chromVAR deviations
proj<-addMotifAnnotations(proj,motifSet="cisbp",name="Motif",force=TRUE)
proj<-addBgdPeaks(proj,force=TRUE)
proj<-addDeviationsMatrix(proj,peakAnnotation="Motif",force=TRUE)
saveArchRProject(proj,load=FALSE)
# marker motifs by cell type and by derived subtype (epithelial cells only for subtype)
for(cfg in list(list(grp="celltype_v3",cells=getCellNames(proj)),
                list(grp="SubtypeDerived",cells=getCellNames(proj)[!is.na(sub)]))){
  sp<-proj[cfg$cells,]
  mm<-getMarkerFeatures(sp,"MotifMatrix",groupBy=cfg$grp,useSeqnames="z",
        bias=c("TSSEnrichment","log10(nFrags)"),testMethod="wilcoxon")
  saveRDS(mm,file.path(OUT,paste0("chromVAR_markers_",cfg$grp,".rds")))
  # mean z per group -> tidy CSV for plotting
  ml<-getMarkers(mm,cutOff="FDR<=0.1 & MeanDiff>=0");
  long<-rbindlist(lapply(names(ml),function(g){d<-as.data.table(ml[[g]]); if(nrow(d)) d[,group:=g]; d}),fill=TRUE)
  fwrite(long,file.path(OUT,paste0("chromVAR_markerTFs_",cfg$grp,".csv")))
  cat("saved chromVAR markers for",cfg$grp,"\n")
}
cat("DONE_CHROMVAR\n")
