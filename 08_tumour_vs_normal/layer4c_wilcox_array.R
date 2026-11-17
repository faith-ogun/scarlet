# Layer 4c (RIGOROUS) — the three gating controls with the ORIGINAL per-cell Wilcoxon DAR method. Part of the SCARLET analysis code (08_tumour_vs_normal).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table)})
addArchRThreads(16); addArchRGenome("hg38")
id<-as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")); if(is.na(id)) id<-1L
contrasts<-c("Luminal","HER2","Basal","Pooled")
ci<-((id-1L)%/%3L)+1L; rep<-((id-1L)%%3L)+1L; sub<-contrasts[ci]
cat(sprintf("array task %d -> contrast=%s rep=%d\n",id,sub,rep))

ATLAS<-"/path/to/project/scarlet/build/SCARLET_Atlas_full"
OUT<-file.path(Sys.getenv("HOME"),"scarlet_epshift","outputs"); dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
proj<-loadArchRProject(ATLAS,showLogo=FALSE)
ps<-getPeakSet(proj)
pkdt<-unique(data.table(pkey=paste0(as.character(seqnames(ps)),":",start(ps),"-",end(ps)),
                        peakType=as.character(ps$peakType), distToTSS=as.integer(ps$distToTSS)),by="pkey")
bg_prom_pt<-mean(pkdt$peakType=="Promoter"); bg_prom_d<-mean(abs(pkdt$distToTSS)<=1000)

v3<-as.character(getCellColData(proj)$celltype_v3); names(v3)<-getCellNames(proj)
grp_types<-list(
  Luminal=c("Luminal","Luminal_TamR","Luminal_AR_high","Luminal_Proliferating"),
  HER2   =c("HER2_Luminal","HER2_Epithelial"),
  Basal  =c("Basal_like_EMT"),
  Pooled =c("Luminal","Luminal_TamR","Luminal_AR_high","Luminal_Proliferating","HER2_Luminal","HER2_Epithelial","Basal_like_EMT"))
normal_cells<-names(v3)[v3 %in% c("Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial")]
N_EQ<-10000L; NPERM<-20000L

run_perm<-function(gp,lp,bgp,Nperm=NPERM){
  og<-mean(gp); ol<-mean(lp); ng<-length(gp); nl<-length(lp); pool<-c(gp,lp); Ntot<-ng+nl; obs<-og-ol
  nd<-replicate(Nperm,{ix<-sample.int(Ntot,ng); mean(pool[ix])-mean(pool[-ix])})
  bgd<-function(n) mean(sample(bgp,n,replace=TRUE))
  vg<-replicate(Nperm,bgd(ng)); vl<-replicate(Nperm,bgd(nl))
  list(prom_gained=og,prom_lost=ol,delta=obs,perm_p2=(1+sum(abs(nd)>=abs(obs)))/(Nperm+1),
       bg_p_gained=(1+sum(vg>=og))/(Nperm+1),bg_p_lost=(1+sum(vl>=ol))/(Nperm+1))
}

tum_cells<-names(v3)[v3 %in% grp_types[[sub]]]
set.seed(100L+rep)   # same seed scheme as the pseudobulk cross-check -> comparable draws
tc<-sample(tum_cells,min(N_EQ,length(tum_cells))); nc<-sample(normal_cells,min(N_EQ,length(normal_cells)))
cat(sprintf("%s rep%d: tumour n=%d normal n=%d (equal-N=%d)\n",sub,rep,length(tc),length(nc),N_EQ))
sp<-proj[c(tc,nc),]; sp<-addCellColData(sp,data=c(rep("TumourEpi",length(tc)),rep("NormalEpi",length(nc))),
                                        name="epg",cells=c(tc,nc),force=TRUE)
mk<-getMarkerFeatures(sp,"PeakMatrix",groupBy="epg",useGroups="TumourEpi",bgdGroups="NormalEpi",
     bias=c("TSSEnrichment","log10(nFrags)"),testMethod="wilcoxon")
up<-getMarkers(mk,cutOff="FDR<=0.05 & Log2FC>=1"); dn<-getMarkers(mk,cutOff="FDR<=0.05 & Log2FC<=-1")
ann<-function(mkr){ if(is.null(mkr)||nrow(mkr)==0) return(NULL)
  d<-as.data.table(mkr); d[,pkey:=paste0(seqnames,":",start,"-",end)]; merge(d[,.(pkey)],pkdt,by="pkey")[!is.na(peakType)] }
ag<-ann(up[[1]]); al<-ann(dn[[1]]); ng<-if(is.null(ag))0 else nrow(ag); nl<-if(is.null(al))0 else nrow(al)
cat(sprintf("DARs (Wilcoxon FDR<=0.05,|LFC|>=1): gained=%d lost=%d\n",ng,nl))
res<-list()
if(ng>=20 && nl>=20){
  for(defn in c("peakType","dist1kb")){
    isp<-function(D) if(defn=="peakType") D$peakType=="Promoter" else abs(D$distToTSS)<=1000
    bgp<-if(defn=="peakType") pkdt$peakType=="Promoter" else abs(pkdt$distToTSS)<=1000
    r<-run_perm(isp(ag),isp(al),bgp)
    res[[defn]]<-data.table(subtype=sub,rep=rep,def=defn,method="wilcoxon",n_gained=ng,n_lost=nl,
      prom_gained=round(r$prom_gained,4),prom_lost=round(r$prom_lost,4),delta_gained_minus_lost=round(r$delta,4),
      perm_p2=signif(r$perm_p2,3),bg_p_gained=signif(r$bg_p_gained,3),bg_p_lost=signif(r$bg_p_lost,3),
      bg_prom=round(if(defn=="peakType")bg_prom_pt else bg_prom_d,4))
    cat(sprintf("  [%s] prom gained=%.3f lost=%.3f delta=%+.3f perm_p=%.2e (bg=%.3f)\n",
        defn,r$prom_gained,r$prom_lost,r$delta,r$perm_p2,if(defn=="peakType")bg_prom_pt else bg_prom_d))
  }
} else res[["x"]]<-data.table(subtype=sub,rep=rep,def="(too few DARs)",method="wilcoxon",n_gained=ng,n_lost=nl)
fwrite(rbindlist(res,fill=TRUE),file.path(OUT,sprintf("layer4c_wilcox_task%02d.csv",id)))
cat("DONE_L4C_WILCOX task",id,"\n")
