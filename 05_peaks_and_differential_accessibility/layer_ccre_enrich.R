# Task #8 — ENCODE cCRE (SCREEN V4) overlap enrichment for DAR sets, WITH a permutation null. Part of the SCARLET analysis code (05_peaks_and_differential_accessibility).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(GenomicRanges)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
REF<-"/path/to/project/scarlet/reference/GRCh38-cCREs.bed"
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)

# --- peakset (background) ---
ps<-getPeakSet(proj)
pkey_ps<-paste0(as.character(seqnames(ps)),":",start(ps),"-",end(ps))
np<-length(ps); cat("peakset:",np,"peaks\n")

# --- cCREs: BED is 0-based -> +1 to start for GRanges ---
cc<-fread(REF,header=FALSE,col.names=c("chr","start","end","rdhs","acc","cls"))
cat("=== cCRE classes ===\n"); print(cc[,.N,by=cls][order(-N)])
cc_gr <-GRanges(cc$chr,IRanges(cc$start+1L,cc$end))
enh_gr<-cc_gr[cc$cls %in% c("dELS","pELS")]     # enhancer-like
prm_gr<-cc_gr[cc$cls=="PLS"]                     # promoter-like

# --- per-peak overlap booleans (computed once) ---
hitAny <-overlapsAny(ps,cc_gr)
hitEnh <-overlapsAny(ps,enh_gr)
hitPrm <-overlapsAny(ps,prm_gr)
cat(sprintf("background peakset overlap: any=%.3f enhancer=%.3f promoter=%.3f\n",
    mean(hitAny),mean(hitEnh),mean(hitPrm)))

# --- DAR sets to test (label -> file) ---
o<-function(f) file.path(OUT,f)
files<-list(
  "Layer4_gained_tumour"=o("DARs_Layer4_gained_tumour.csv"),
  "Layer4_lost_tumour"  =o("DARs_Layer4_lost_tumour.csv"),
  "Subtype_Basal"       =o("DARs_Layer1a_A_Basal_annotated.csv"),
  "Subtype_HER2"        =o("DARs_Layer1a_A_HER2_annotated.csv"),
  "Subtype_Luminal"     =o("DARs_Layer1a_A_Luminal_annotated.csv"),
  "TamR_withinFang_up"  =o("DARs_withinFang_TamR_up.csv"),
  "TamR_withinFang_down"=o("DARs_withinFang_TamR_down.csv")
)
# Add every Layer1b cell type
for(f in list.files(OUT,pattern="^DARs_Layer1b_.*_annotated\\.csv$")){
  lab<-sub("^DARs_Layer1b_","CellType_",sub("_annotated\\.csv$","",f)); files[[lab]]<-o(f)
}

Nperm<-10000
res<-list()
for(lab in names(files)){
  f<-files[[lab]]; if(!file.exists(f)){cat("skip (missing):",lab,"\n");next}
  d<-fread(f); if(!all(c("seqnames","start","end") %in% names(d))){cat("skip (no coords):",lab,"\n");next}
  d[,pkey:=paste0(seqnames,":",start,"-",end)]
  idx<-match(d$pkey,pkey_ps); matched<-!is.na(idx); idx<-idx[matched]
  n<-length(idx); if(n<10){cat("skip (n<10):",lab,"\n");next}
  oa<-sum(hitAny[idx]); oe<-sum(hitEnh[idx]); op<-sum(hitPrm[idx])
  pa<-pe<-pp<-numeric(Nperm)
  for(i in seq_len(Nperm)){ s<-sample.int(np,n); pa[i]<-sum(hitAny[s]); pe[i]<-sum(hitEnh[s]); pp[i]<-sum(hitPrm[s]) }
  emp<-function(obs,perm) (1+sum(perm>=obs))/(Nperm+1)          # one-sided enrichment
  fold<-function(obs,perm) obs/mean(perm)
  res[[lab]]<-data.table(set=lab, n_DARs=nrow(d), matched=n,
    frac_anyCCRE=oa/n,  fold_any=fold(oa,pa),  p_any=emp(oa,pa),
    frac_enhancer=oe/n, fold_enh=fold(oe,pe),  p_enh=emp(oe,pe),
    frac_promoter=op/n, fold_prom=fold(op,pp), p_prom=emp(op,pp))
  cat(sprintf("%-28s n=%5d  enh frac=%.3f fold=%.2f p=%.1e | prom frac=%.3f fold=%.2f p=%.1e\n",
      lab,n,oe/n,fold(oe,pe),emp(oe,pe),op/n,fold(op,pp),emp(op,pp)))
}
RT<-rbindlist(res)
fwrite(RT,file.path(OUT,"cCRE_enrichment_results.csv"))
cat("\n=== saved cCRE_enrichment_results.csv (",nrow(RT),"DAR sets) ===\n")

# --- record figure: enhancer-like fold enrichment across sets (ragg, not Cairo) ---
if(requireNamespace("ragg",quietly=TRUE) && nrow(RT)>0){
  RT2<-RT[order(-fold_enh)]
  ragg::agg_png(file.path(OUT,"cCRE_enrichment_enhancer.png"),width=1500,height=1100,res=150)
  par(mar=c(5,14,3,2))
  barplot(rev(RT2$fold_enh),horiz=TRUE,names.arg=rev(RT2$set),las=1,cex.names=0.7,
    col="#1A2744",xlab="fold enrichment for enhancer-like cCREs (vs peakset null)",
    main="DAR enrichment for ENCODE enhancer-like cCREs")
  abline(v=1,lty=2,col="#C8102E")
  dev.off()
}
cat("DONE_MARKER\n")
