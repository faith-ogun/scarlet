# Layer 2 x Layer 3 v2 : SUBTYPE-SPECIFIC TF regulons (motif AND subtype-DAR AND peak-to-gene link)
.libPaths("/path/to/project/R_libs"); suppressMessages({library(ArchR);library(data.table);library(Matrix)})
addArchRThreads(8); addArchRGenome("hg38")
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
ma<-getMatches(proj,"Motif"); M<-assay(ma); colnames(M)<-colnames(ma)
ps<-getPeakSet(proj); pk<-paste0(as.character(seqnames(ps)),":",start(ps),"-",end(ps))
lk<-fread(file.path(OUT,"Layer3_link_vs_nearest.csv")); lk[,pidx:=match(peak,pk)]; lk<-lk[!is.na(pidx)]
cv<-fread(file.path(OUT,"chromVAR_markerTFs_SubtypeDerived.csv")); cv[,base:=sub("_[0-9]+$","",name)]
subs<-c("Basal","HER2","Luminal","Luminal_TamR"); volc<-c(Basal="Basal",HER2="HER2",Luminal="Luminal",Luminal_TamR="LuminalTamR")
tflist<-list(); for(s in subs){ d<-cv[group==s][order(-MeanDiff)]; d<-d[!duplicated(base)]; tflist[[s]]<-head(d$base,10) }
mbase<-sub("_[0-9]+$","",colnames(M))
cancer<-c("CCND1","MYC","ERBB2","ESR1","GATA3","FOXA1","EGFR","FGFR1","MDM2","CCNE1","AR","BCL2","CDKN2A","PGR","MYB","ZNF703")
darup<-list()
for(s in subs){ v<-fread(file.path(OUT,paste0("volcano_Subtype_",volc[[s]],".csv"))); v<-v[FDR<0.05 & Log2FC>=1]
  di<-match(v$peak,pk); darup[[s]]<-di[!is.na(di)]; cat(s,"UP DARs:",length(darup[[s]]),"\n") }
summ<-list(); edges<-list()
for(s in subs) for(tf in tflist[[s]]){
  ci<-which(mbase==tf); if(!length(ci)) next
  hit<-which(Matrix::rowSums(M[,ci,drop=FALSE])>0)
  hit<-intersect(hit,darup[[s]])                       # subtype-specific enhancers
  sl<-lk[pidx %in% hit]; if(!nrow(sl)) next
  g<-sl[,.(nlinks=.N,maxCor=round(max(Correlation),3)),by=linkedGene][order(-maxCor)]
  summ[[paste(s,tf)]]<-data.table(subtype=s,TF=tf,n_enhancers=length(unique(sl$pidx)),n_target_genes=nrow(g),
     cancer_targets=paste(intersect(cancer,g$linkedGene),collapse=","),
     top_targets=paste(head(g$linkedGene,20),collapse=","))
  edges[[paste(s,tf)]]<-data.table(subtype=s,TF=tf,gene=sl$linkedGene,peak=sl$peak,correlation=sl$Correlation)
}
S<-rbindlist(summ); E<-rbindlist(edges)
fwrite(S,file.path(OUT,"Layer2x3_TF_regulons_subtypeDAR.csv")); fwrite(E,file.path(OUT,"Layer2x3_TF_gene_edges_subtypeDAR.csv"))
cat("\n--- subtype-specific regulons ---\n"); print(S[,.(subtype,TF,n_enhancers,n_target_genes,cancer_targets)]); cat("DONE_TFREG2\n")
