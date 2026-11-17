# Addresses the three controls NH_promoter_shift.md flagged as never run. Part of the SCARLET analysis code (08_tumour_vs_normal).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(SummarizedExperiment)})
addArchRThreads(16); addArchRGenome("hg38")
ATLAS<-"/path/to/project/scarlet/build/SCARLET_Atlas_full"
OUT<-file.path(Sys.getenv("HOME"),"scarlet_epshift","outputs"); dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

proj<-loadArchRProject(ATLAS,showLogo=FALSE)
stopifnot("PeakMatrix" %in% getAvailableMatrices(proj))

# Peakset annotation, keyed by pkey (merge target so we never rely on row-order assumptions)
ps<-getPeakSet(proj)
pkdt<-data.table(pkey=paste0(as.character(seqnames(ps)),":",start(ps),"-",end(ps)),
                 peakType=as.character(ps$peakType), distToTSS=as.integer(ps$distToTSS))
pkdt<-unique(pkdt,by="pkey")
bg_prom_pt<-mean(pkdt$peakType=="Promoter"); bg_prom_d<-mean(abs(pkdt$distToTSS)<=1000)
cat(sprintf("peakset %d | background Promoter(peakType)=%.3f  Promoter(<=1kb)=%.3f\n",nrow(pkdt),bg_prom_pt,bg_prom_d))

v3<-as.character(getCellColData(proj)$celltype_v3); names(v3)<-getCellNames(proj)
grp_types<-list(
  Luminal=c("Luminal","Luminal_TamR","Luminal_AR_high","Luminal_Proliferating"),
  HER2   =c("HER2_Luminal","HER2_Epithelial"),
  Basal  =c("Basal_like_EMT"),
  Pooled =c("Luminal","Luminal_TamR","Luminal_AR_high","Luminal_Proliferating","HER2_Luminal","HER2_Epithelial","Basal_like_EMT"))
normal_types<-c("Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial")
normal_cells<-names(v3)[v3 %in% normal_types]
cat("normal comparator cells:",length(normal_cells),"\n")

N_EQ<-10000L; NREP<-3L; NPERM<-20000L; FC_TH<-1

run_perm<-function(gp,lp,bgp,Nperm=NPERM){       # logical is-promoter vectors
  og<-mean(gp); ol<-mean(lp); ng<-length(gp); nl<-length(lp); pool<-c(gp,lp); Ntot<-ng+nl; obs<-og-ol
  nd<-replicate(Nperm,{ix<-sample.int(Ntot,ng); mean(pool[ix])-mean(pool[-ix])})
  bgd<-function(n) mean(sample(bgp,n,replace=TRUE))
  vg<-replicate(Nperm,bgd(ng)); vl<-replicate(Nperm,bgd(nl))
  list(prom_gained=og,prom_lost=ol,delta=obs,perm_p2=(1+sum(abs(nd)>=abs(obs)))/(Nperm+1),
       bg_p_gained=(1+sum(vg>=og))/(Nperm+1), bg_p_lost=(1+sum(vl>=ol))/(Nperm+1))
}

res<-list()
for(sub in names(grp_types)){
  tum_cells<-names(v3)[v3 %in% grp_types[[sub]]]
  cat(sprintf("\n===== %s : tumour=%d normal=%d equal-N=%d/group =====\n",sub,length(tum_cells),length(normal_cells),N_EQ))
  for(rep in seq_len(NREP)){
    set.seed(100+rep)
    tc<-sample(tum_cells,min(N_EQ,length(tum_cells))); nc<-sample(normal_cells,min(N_EQ,length(normal_cells)))
    sp<-proj[c(tc,nc),]; sp<-addCellColData(sp,data=c(rep("TumourEpi",length(tc)),rep("NormalEpi",length(nc))),
                                            name="epg",cells=c(tc,nc),force=TRUE)
    se<-getGroupSE(sp,useMatrix="PeakMatrix",groupBy="epg",divideN=TRUE)   # mean counts/cell per group (fast pseudobulk)
    m<-assay(se)
    stopifnot(nrow(m)==length(ps))   # PeakMatrix rows are in getPeakSet order (getGroupSE has no rowRanges)
    dt<-data.table(pkey=paste0(as.character(seqnames(ps)),":",start(ps),"-",end(ps)),
                   Tumour=as.numeric(m[,"TumourEpi"]),Normal=as.numeric(m[,"NormalEpi"]))
    dt[,Tcpm:=Tumour/sum(Tumour)*1e6][,Ncpm:=Normal/sum(Normal)*1e6][,l2fc:=log2((Tcpm+1)/(Ncpm+1))]
    dt<-merge(dt,pkdt,by="pkey")
    gained<-dt[l2fc>=FC_TH]; lost<-dt[l2fc<=-FC_TH]
    ng<-nrow(gained); nl<-nrow(lost); cat(sprintf("  rep %d: gained=%d lost=%d\n",rep,ng,nl))
    if(ng<20||nl<20){ res[[paste(sub,rep)]]<-data.table(subtype=sub,rep=rep,n_gained=ng,n_lost=nl,def="(too few)"); next }
    for(defn in c("peakType","dist1kb")){
      isp<-function(D) if(defn=="peakType") D$peakType=="Promoter" else abs(D$distToTSS)<=1000
      bgp<-if(defn=="peakType") pkdt$peakType=="Promoter" else abs(pkdt$distToTSS)<=1000
      r<-run_perm(isp(gained),isp(lost),bgp)
      res[[paste(sub,rep,defn)]]<-data.table(subtype=sub,rep=rep,def=defn,n_gained=ng,n_lost=nl,
        prom_gained=round(r$prom_gained,4),prom_lost=round(r$prom_lost,4),delta_gained_minus_lost=round(r$delta,4),
        perm_p2=signif(r$perm_p2,3),bg_p_gained=signif(r$bg_p_gained,3),bg_p_lost=signif(r$bg_p_lost,3),
        bg_prom=round(if(defn=="peakType")bg_prom_pt else bg_prom_d,4))
      cat(sprintf("    [%s] prom gained=%.3f lost=%.3f delta=%+.3f perm_p=%.2e (bg=%.3f)\n",
          defn,r$prom_gained,r$prom_lost,r$delta,r$perm_p2,if(defn=="peakType")bg_prom_pt else bg_prom_d))
    }
  }
}
RT<-rbindlist(res,fill=TRUE); fwrite(RT,file.path(OUT,"layer4c_subtype_epshift_equalN.csv"))
S<-RT[!is.na(perm_p2),.(mean_prom_gained=round(mean(prom_gained),4),mean_prom_lost=round(mean(prom_lost),4),
   mean_delta=round(mean(delta_gained_minus_lost),4),median_perm_p=signif(median(perm_p2),3),
   mean_n_gained=round(mean(n_gained)),mean_n_lost=round(mean(n_lost))),by=.(subtype,def)]
fwrite(S,file.path(OUT,"layer4c_subtype_epshift_summary.csv"))
cat("\n=== SUMMARY (mean over 3 reps, equal N=10k/group, pseudobulk |log2FC|>=1) ===\n"); print(S)
cat("\nKey: delta>0 => tumour-GAINED regions are MORE promoter than tumour-LOST (the original headline direction).\n")
cat("DONE_L4C\n")
