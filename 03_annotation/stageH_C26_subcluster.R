# C26 deep-dive: recompute doublet scores (atlas) + targeted subcluster C26 to resolve its identity.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(ggplot2)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)

## ---- (1) recompute doublet scores (guarded; arrows may be read-only symlinks) ----
db_ok<-FALSE
db_ok<-tryCatch({ proj<-addDoubletScores(proj, k=10, knnMethod="UMAP", LSIMethod=1, force=TRUE); TRUE },
                error=function(e){cat("addDoubletScores failed:",conditionMessage(e),"\n"); FALSE})
if(db_ok){
  cc<-as.data.table(getCellColData(proj))
  db<-cc[, .(medDoublet=round(median(DoubletScore,na.rm=T),2), medEnr=round(median(DoubletEnrichment,na.rm=T),2), n=.N), by=Clusters][order(-medDoublet)]
  fwrite(db, file.path(OUT,"c26_doublet_by_cluster.csv")); cat("=== doublet by cluster (recomputed) ===\n"); print(db)
  cat("\nC26 doublet:\n"); print(db[Clusters=="C26"])
}

## ---- (2) targeted subcluster of C26 ----
cells<-getCellNames(proj)[which(getCellColData(proj)$Clusters=="C26")]
cat("\nC26 cells:",length(cells),"\n")
p26<-proj[cells, ]
p26<-addIterativeLSI(p26, useMatrix="TileMatrix", name="IterativeLSI", varFeatures=25000,
      dimsToUse=1:30, iterations=2, force=TRUE)
p26<-addClusters(p26, reducedDims="IterativeLSI", name="subC", resolution=0.6, force=TRUE)
p26<-addUMAP(p26, reducedDims="IterativeLSI", name="UMAP", force=TRUE, minDist=0.3)
cat("\n=== C26 subclusters ===\n"); print(table(p26$subC))

## per-subcluster QC + transferred-label composition
cc26<-as.data.table(getCellColData(p26)); cc26[, cell:=getCellNames(p26)]
pred<-fread(file.path(OUT,"cell_predictions_v2rna.csv"))[, .(cell,predGroup_HTAN,predGroup_WuMaj,predGroup_WuMin)]
cc26<-merge(cc26, pred, by="cell", all.x=TRUE)
qc<-cc26[, .(n=.N, medFrags=round(median(nFrags)), medTSS=round(median(TSSEnrichment),2),
   medFRIP=round(median(FRIP),3),
   medDoublet=if("DoubletScore"%in%names(cc26)) round(median(DoubletScore,na.rm=T),2) else NA,
   topHTAN=names(sort(table(predGroup_HTAN),decreasing=T))[1],
   topWuMaj=names(sort(table(predGroup_WuMaj),decreasing=T))[1],
   topWuMin=names(sort(table(predGroup_WuMin),decreasing=T))[1]), by=subC][order(subC)]
fwrite(qc, file.path(OUT,"c26_subcluster_qc.csv")); cat("\n=== C26 subcluster QC + labels ===\n"); print(qc)

## marker gene-activity per subcluster
gse<-getGroupSE(p26, useMatrix="GeneScoreMatrix", groupBy="subC", divideN=TRUE)
mat<-assays(gse)[[1]]; rownames(mat)<-rowData(gse)$name
mk<-c(EPCAM="Epithelial",KRT8="Epithelial",KRT5="Basal",KRT14="Basal",FOXA1="Luminal",ESR1="Luminal",
 ERBB2="HER2",AR="AR",MKI67="Cycling",PECAM1="Endothelial",VWF="Endothelial",NOTCH3="Pericyte",
 RGS5="Pericyte",PDGFRB="Pericyte",ACTA2="Pericyte",COL1A1="Fibroblast",PDGFRA="Fibroblast",
 CD3D="T",CD79A="B",MS4A1="B",MZB1="Plasma",CD68="Myeloid",LYZ="Myeloid")
g<-intersect(names(mk),rownames(mat)); sub<-mat[g,,drop=FALSE]; z<-t(scale(t(sub)))
zz<-as.data.table(reshape2::melt(z)); setnames(zz,c("gene","subC","z")); zz[, lineage:=mk[as.character(gene)]]
fwrite(zz, file.path(OUT,"c26_subcluster_markers.csv"))
ph<-ggplot(zz,aes(factor(subC),factor(gene,levels=rev(g)),fill=z))+geom_tile()+
  scale_fill_gradient2(low="#2166AC",mid="white",high="#C8102E",midpoint=0,limits=c(-2,2),oob=scales::squish)+
  theme_classic(base_size=9)+labs(title="C26 subclusters — marker gene-activity (z)",x="C26 subcluster",y="marker")
ggsave(file.path(FIG,"c26_subcluster_markers.png"),ph,width=7,height=7,dpi=140)
ud<-as.data.table(getEmbedding(p26,"UMAP")); setnames(ud,1:2,c("U1","U2")); ud$subC<-p26$subC
pu<-ggplot(ud,aes(U1,U2,colour=subC))+geom_point(size=.4)+theme_classic(base_size=10)+labs(title="C26 targeted subclustering")
ggsave(file.path(FIG,"c26_subcluster_umap.png"),pu,width=7,height=5,dpi=140)
cat("DONE_MARKER\n")
