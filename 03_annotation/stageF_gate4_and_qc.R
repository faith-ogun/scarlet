# Gate 4: marker-peak / gene-activity accessibility per v1 cluster (reference-free) — decides Ambiguous,
# B/plasma, and lineage calls. Plus per-dataset ATAC depth QC (tests the Bhat-multiome-low-depth caveat).
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(ggplot2)})
addArchRThreads(8); addArchRGenome("hg38")
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
cc<-getCellColData(proj)
c2ct<-unique(data.frame(Cluster=cc$Clusters,CellType=cc$CellType)); rownames(c2ct)<-c2ct$Cluster

## ---- (1) per-dataset ATAC depth QC ----
qc<-as.data.table(cc)[, .(cells=.N, medTSS=round(median(TSSEnrichment,na.rm=T),2),
   medFrags=round(median(nFrags,na.rm=T))), by=Dataset][order(medFrags)]
fwrite(qc, file.path(OUT,"gate4_dataset_depth_qc.csv")); cat("=== per-dataset ATAC depth ===\n"); print(qc)
qm<-melt(qc[,.(Dataset,medTSS,medFrags)],id.vars="Dataset")
pq<-ggplot(qm,aes(reorder(Dataset,value),value,fill=Dataset))+geom_col(show.legend=F)+coord_flip()+
  facet_wrap(~variable,scales="free_x")+theme_classic(base_size=10)+labs(x=NULL,title="Per-dataset ATAC depth (median)")
ggsave(file.path(FIG,"gate4_dataset_depth_qc.png"),pq,width=9,height=4,dpi=140)

## ---- (2) marker gene-activity per cluster (getGroupSE) ----
gse<-getGroupSE(proj,useMatrix="GeneScoreMatrix",groupBy="Clusters",divideN=TRUE)
mat<-assays(gse)[[1]]; rownames(mat)<-rowData(gse)$name
markers<-list(Epithelial=c("EPCAM","KRT8","KRT18"),Basal=c("KRT5","KRT14","TP63"),
 Luminal=c("FOXA1","ESR1","GATA3"),HER2=c("ERBB2"),AR=c("AR"),Cycling=c("MKI67","TOP2A"),
 T=c("CD3D","CD3E","CD8A"),B=c("CD79A","MS4A1","CD19"),Plasma=c("MZB1","JCHAIN"),
 Myeloid=c("CD68","LYZ","ITGAX"),Mast=c("TPSAB1","CPA3"),Endothelial=c("PECAM1","VWF"),
 Fibroblast=c("COL1A1","PDGFRA","LUM"),Pericyte=c("RGS5","NOTCH3"))
genes<-unlist(markers); genes<-genes[genes %in% rownames(mat)]
sub<-mat[genes,,drop=FALSE]; z<-t(scale(t(sub)))            # z across clusters per gene
colnames(z)<-paste0(colnames(z)," ",c2ct[colnames(z),"CellType"])
zz<-as.data.table(reshape2::melt(z)); setnames(zz,c("gene","cluster","z"))
zz[, lineage:=rep(names(markers),lengths(markers))[match(gene,unlist(markers))]]
fwrite(zz, file.path(OUT,"gate4_marker_genescore_zscore.csv"))
ph<-ggplot(zz,aes(cluster,factor(gene,levels=rev(genes)),fill=z))+geom_tile()+
  scale_fill_gradient2(low="#2166AC",mid="white",high="#C8102E",midpoint=0,limits=c(-2,2),oob=scales::squish)+
  theme_classic(base_size=8)+theme(axis.text.x=element_text(angle=45,hjust=1,size=6))+
  labs(title="Gate 4: marker gene-activity (z across clusters) — reference-free",x="v1 cluster",y="marker gene")
ggsave(file.path(FIG,"gate4_marker_heatmap.png"),ph,width=12,height=8,dpi=150)

## ---- (3) Ambiguous (C26) focused panel + doublet ----
amb<-zz[grepl("^C26 ",cluster)]
pa<-ggplot(amb,aes(reorder(gene,z),z,fill=lineage))+geom_col()+coord_flip()+theme_classic(base_size=10)+
  labs(title="Gate 4: Ambiguous cluster C26 — marker gene-activity (z)",x="gene",y="z-score vs other clusters")
ggsave(file.path(FIG,"gate4_ambiguous_C26_markers.png"),pa,width=8,height=7,dpi=140)
if("DoubletScore" %in% colnames(cc)){
  db<-as.data.table(cc)[, .(medDoublet=round(median(DoubletScore,na.rm=T),3),cells=.N), by=Clusters]
  db[, lab:=paste0(Clusters," ",c2ct[Clusters,"CellType"])][order(-medDoublet)]
  fwrite(db, file.path(OUT,"gate4_doublet_by_cluster.csv"))
  pd<-ggplot(db,aes(reorder(lab,medDoublet),medDoublet,fill=Clusters=="C26"))+geom_col(show.legend=F)+coord_flip()+
    scale_fill_manual(values=c("grey60","#C8102E"))+theme_classic(base_size=8)+labs(x=NULL,y="median DoubletScore",title="Gate 4: doublet score by cluster (C26 red)")
  ggsave(file.path(FIG,"gate4_doublet_by_cluster.png"),pd,width=8,height=7,dpi=140)
  cat("\n=== C26 doublet rank ===\n"); print(db[Clusters=="C26"]); print(head(db,5))
}
cat("\n=== C26 marker z (sorted) ===\n"); print(amb[order(-z),.(gene,lineage,z=round(z,2))])
cat("DONE_MARKER\n")
