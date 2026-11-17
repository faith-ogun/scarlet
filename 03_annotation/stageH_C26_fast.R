.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(ggplot2)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
cells<-getCellNames(proj)[which(getCellColData(proj)$Clusters=="C26")]
cat("C26 cells:",length(cells),"\n")
p26<-proj[cells, ]
p26<-addIterativeLSI(p26,useMatrix="TileMatrix",name="IterativeLSI",varFeatures=25000,dimsToUse=1:30,iterations=2,force=TRUE)
p26<-addClusters(p26,reducedDims="IterativeLSI",name="subC",resolution=0.6,force=TRUE)
p26<-addUMAP(p26,reducedDims="IterativeLSI",name="UMAP",force=TRUE,minDist=0.3)
cat("\n=== C26 subclusters ===\n"); print(table(p26$subC))
# Per-subcluster QC + transferred labels
cc<-as.data.table(getCellColData(p26)); cc[,cell:=getCellNames(p26)]
pred<-fread(file.path(OUT,"cell_predictions_v2rna.csv"))[, .(cell,predGroup_HTAN,predGroup_WuMaj,predGroup_WuMin)]
cc<-merge(cc,pred,by="cell",all.x=TRUE)
qc<-cc[, .(n=.N, medFrags=round(median(nFrags)), medTSS=round(median(TSSEnrichment),2),
  topHTAN=names(sort(table(predGroup_HTAN),decreasing=T))[1], topWuMaj=names(sort(table(predGroup_WuMaj),decreasing=T))[1],
  topWuMin=names(sort(table(predGroup_WuMin),decreasing=T))[1]), by=subC][order(subC)]
fwrite(qc,file.path(OUT,"c26_subcluster_qc.csv")); cat("\n=== C26 subcluster QC ===\n"); print(qc)
# per-cell GeneScore for markers -> multi-lineage doublet proxy
gsm<-getMatrixFromProject(p26,useMatrix="GeneScoreMatrix")
gm<-assay(gsm); rownames(gm)<-rowData(gsm)$name
sets<-list(Epithelial=c("EPCAM","KRT8","KRT18"),Basal=c("KRT5","KRT14","TP63"),Luminal=c("FOXA1","ESR1","GATA3"),
 Endothelial=c("PECAM1","VWF","CDH5"),Pericyte=c("NOTCH3","RGS5","PDGFRB"),Fibroblast=c("COL1A1","PDGFRA","LUM"),
 T=c("CD3D","CD3E","CD8A"),B=c("CD79A","MS4A1","CD19"),Plasma=c("MZB1","JCHAIN"),Myeloid=c("CD68","LYZ","ITGAX"))
sets<-lapply(sets,function(g) intersect(g,rownames(gm)))
score<-sapply(sets,function(g) Matrix::colMeans(gm[g,,drop=FALSE]))   # cells x lineage
z<-scale(score)                                                       # z across cells per lineage
hi<-z>1; nhi<-rowSums(hi, na.rm=TRUE)                                 # # lineages high per cell
dt<-data.table(cell=getCellNames(p26), subC=p26$subC, nLineageHi=nhi)
multi<-dt[, .(n=.N, pct_multilineage=round(100*mean(nLineageHi>=2),1), pct_no_lineage=round(100*mean(nLineageHi==0),1)), by=subC][order(subC)]
fwrite(dt,file.path(OUT,"c26_percell_multilineage.csv")); fwrite(multi,file.path(OUT,"c26_multilineage_by_subcluster.csv"))
cat("\n=== C26 doublet proxy (multi-lineage co-activity) by subcluster ===\n"); print(multi)
cat(sprintf("\nC26 OVERALL: %.1f%% cells high in >=2 incompatible lineages (doublet proxy); %.1f%% high in none (low-signal)\n",
  100*mean(nhi>=2), 100*mean(nhi==0)))
# marker heatmap per subcluster
gse<-getGroupSE(p26,useMatrix="GeneScoreMatrix",groupBy="subC",divideN=TRUE); mat<-assays(gse)[[1]]; rownames(mat)<-rowData(gse)$name
mk<-unlist(sets); g<-intersect(mk,rownames(mat)); zz<-as.data.table(reshape2::melt(t(scale(t(mat[g,,drop=FALSE]))))); setnames(zz,c("gene","subC","z"))
ph<-ggplot(zz,aes(factor(subC),factor(gene,levels=rev(g)),fill=z))+geom_tile()+scale_fill_gradient2(low="#2166AC",mid="white",high="#C8102E",limits=c(-2,2),oob=scales::squish)+theme_classic(base_size=9)+labs(title="C26 subclusters — marker gene-activity (z)",x="subcluster",y="marker")
ggsave(file.path(FIG,"c26_subcluster_markers.png"),ph,width=7,height=7,dpi=140)
ud<-as.data.table(getEmbedding(p26,"UMAP")); setnames(ud,1:2,c("U1","U2")); ud$subC<-p26$subC
ggsave(file.path(FIG,"c26_subcluster_umap.png"),ggplot(ud,aes(U1,U2,colour=subC))+geom_point(size=.5)+theme_classic(base_size=10)+labs(title="C26 targeted subclustering"),width=7,height=5,dpi=140)
cat("DONE_MARKER\n")
