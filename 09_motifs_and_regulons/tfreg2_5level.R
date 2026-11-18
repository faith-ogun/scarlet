# Subtype regulons rebuilt against the five-level epithelial marker object; same method as tfreg2.R, writing *_5level.csv.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR);library(data.table);library(Matrix)})
addArchRThreads(8); addArchRGenome("hg38")
B<-"/path/to/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
ma<-getMatches(proj,"Motif"); M<-assay(ma); colnames(M)<-colnames(ma)
ps<-getPeakSet(proj); pk<-paste0(as.character(seqnames(ps)),":",start(ps),"-",end(ps))
cat("project peak set:",length(pk),"peaks\n")

lk<-fread(file.path(OUT,"Layer3_link_vs_nearest.csv")); lk[,pidx:=match(peak,pk)]; lk<-lk[!is.na(pidx)]
cv<-fread(file.path(OUT,"chromVAR_markerTFs_SubtypeDerived.csv")); cv[,base:=sub("_[0-9]+$","",name)]

subs<-c("Basal","HER2","Luminal","Luminal_TamR")            # levels with a chromVAR TF list
volc<-c(Basal="Basal",HER2="HER2",Luminal="Luminal",Luminal_TamR="LuminalTamR")
cat("\nfifth level Luminal-HER2: chromVAR groups present =",
    paste(sort(unique(cv$group)),collapse=", "),
    "\n  -> not carried; no marker TFs under SubtypeDerived.\n")

tflist<-list(); for(s in subs){ d<-cv[group==s][order(-MeanDiff)]; d<-d[!duplicated(base)]; tflist[[s]]<-head(d$base,10) }
mbase<-sub("_[0-9]+$","",colnames(M))
cancer<-c("CCND1","MYC","ERBB2","ESR1","GATA3","FOXA1","EGFR","FGFR1","MDM2","CCNE1","AR","BCL2","CDKN2A","PGR","MYB","ZNF703")

cat("\n--- UP DARs from the FIVE-level object, and peak-universe reconciliation ---\n")
darup<-list()
for(s in c(subs,"Luminal_HER2")){
  suf<-if(s=="Luminal_HER2") "LuminalHER2" else volc[[s]]
  f<-file.path(OUT,paste0("volcano_SubtypeEpi_",suf,".csv"))
  v<-fread(f); v<-v[FDR<0.05 & Log2FC>=1]
  di<-match(v$peak,pk); nmiss<-sum(is.na(di))
  cat(sprintf("  %-14s UP DARs %6d   matched to project peak set %6d   unmatched %d\n",
              s, nrow(v), sum(!is.na(di)), nmiss))
  if(s!="Luminal_HER2") darup[[s]]<-di[!is.na(di)]
}

summ<-list(); edges<-list()
for(s in subs) for(tf in tflist[[s]]){
  ci<-which(mbase==tf); if(!length(ci)) next
  hit<-which(Matrix::rowSums(M[,ci,drop=FALSE])>0)
  hit<-intersect(hit,darup[[s]])
  sl<-lk[pidx %in% hit]; if(!nrow(sl)) next
  g<-sl[,.(nlinks=.N,maxCor=round(max(Correlation),3)),by=linkedGene][order(-maxCor)]
  summ[[paste(s,tf)]]<-data.table(subtype=s,TF=tf,n_enhancers=length(unique(sl$pidx)),n_target_genes=nrow(g),
     cancer_targets=paste(intersect(cancer,g$linkedGene),collapse=","),
     top_targets=paste(head(g$linkedGene,20),collapse=","))
  edges[[paste(s,tf)]]<-data.table(subtype=s,TF=tf,gene=sl$linkedGene,peak=sl$peak,correlation=sl$Correlation)
}
S<-rbindlist(summ); E<-rbindlist(edges)
fwrite(S,file.path(OUT,"Layer2x3_TF_regulons_subtypeDAR_5level.csv"))
fwrite(E,file.path(OUT,"Layer2x3_TF_gene_edges_subtypeDAR_5level.csv"))

cat("\n--- FIVE-level subtype-specific regulons ---\n"); print(S[,.(subtype,TF,n_enhancers,n_target_genes,cancer_targets)])
cat("\nregulon rows:",nrow(S)," edges:",nrow(E),"\n")

old<-file.path(OUT,"Layer2x3_TF_regulons_subtypeDAR.csv")
if(file.exists(old)){
  O<-fread(old)
  cat("\n--- four-level (superseded) against five-level ---\n")
  cat("  rows  ",nrow(O)," -> ",nrow(S),"\n",sep="")
  cmp<-merge(O[,.(subtype,TF,old_enh=n_enhancers,old_genes=n_target_genes)],
             S[,.(subtype,TF,new_enh=n_enhancers,new_genes=n_target_genes)],
             by=c("subtype","TF"),all=TRUE)
  print(cmp)
}
cat("DONE_TFREG2_5LEVEL\n")
