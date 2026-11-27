# chromVAR marker motifs by celltype_v3 and by SubtypeDerived on the 627,812-peak atlas (chromVAR_markerTFs_<group>.csv). Part of the SCARLET analysis code (09_motifs_and_regulons).
# Paths and the Slurm account are placeholders; see the repository README.
# chromVAR marker TFs: group by fresh CHARACTER column (kills ghost factor levels) + explicit useGroups.
.libPaths("/path/to/project/R_libs"); suppressMessages({library(ArchR);library(data.table)})
addArchRThreads(16); addArchRGenome("hg38")
B<-"/path/to/project/scarlet/build"; OUT<-Sys.getenv("L2_OUT", unset=file.path(B,"annotation_rna/outputs"))
cat("ArchR version:",as.character(packageVersion("ArchR")),"\n")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
stopifnot("MotifMatrix" %in% getAvailableMatrices(proj))
# L2 2a guard, added 13 September. chromVAR deviations are computed FROM the peak set, so a
# MotifMatrix built before the peak set changed is stale and nothing downstream would notice:
# the matrix is cells by motifs, so its dimensions cannot reveal which peaks produced it.
# Compare the annotation timestamp against the peak set instead, and say so out loud.
stopifnot(length(proj@peakSet) == 627812)
cat("peak set:", format(length(proj@peakSet), big.mark=","), "peaks\n")
.pm <- tryCatch(metadata(proj@peakSet)$MotifMatchTime, error = function(e) NULL)
cat("motif annotation stamp:", if (is.null(.pm)) "not recorded in peakSet metadata" else as.character(.pm), "\n")
cat("If the MotifMatrix predates the 627,812-peak set, these deviations are stale and Fig 2D\n")
cat("must not be redrawn from them. Check against the peak-set build date before using.\n\n")
cd<-getCellColData(proj); cn<-getCellNames(proj)
v3 <-as.character(cd$celltype_v3); sub<-as.character(cd$SubtypeDerived)
cat("stored celltype_v3 class:",class(cd$celltype_v3),
    "| SubtypeDerived class:",class(cd$SubtypeDerived),"\n")
validCT <-cn[!is.na(v3)  & v3!=""  & v3!="Low_Quality_Doublet"]
validSub<-cn[!is.na(sub) & sub!=""]
run<-function(cells,vals,tag){
  sp<-proj[cells,]
  gv<-as.character(vals[match(getCellNames(sp),cn)])          # aligned plain character
  sp<-addCellColData(sp,data=gv,name="grp2",cells=getCellNames(sp),force=TRUE)
  ug<-gtools::mixedsort(unique(gv))
  cat("\n[",tag,"] n=",length(cells)," groups=",length(ug),": ",paste(ug,collapse=", "),"\n",sep="")
  mm<-getMarkerFeatures(sp,"MotifMatrix",groupBy="grp2",useGroups=ug,bgdGroups=ug,useSeqnames="z",
        bias=c("TSSEnrichment","log10(nFrags)"),testMethod="wilcoxon")
  saveRDS(mm,file.path(OUT,paste0("chromVAR_markers_",tag,".rds")))
  ml<-getMarkers(mm,cutOff="FDR<=0.1 & MeanDiff>=0")
  long<-rbindlist(lapply(names(ml),function(g){d<-as.data.table(ml[[g]]); if(nrow(d)) d[,group:=g]; d}),fill=TRUE)
  fwrite(long,file.path(OUT,paste0("chromVAR_markerTFs_",tag,".csv")))
  cat("saved",tag,"rows",nrow(long),"\n")
}
run(validCT, v3, "celltype_v3")
run(validSub,sub,"SubtypeDerived")
cat("DONE_CVMARK\n")
