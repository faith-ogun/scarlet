.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(ggplot2); library(harmony)})
addArchRThreads(12); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
cells<-getCellNames(proj)[getCellColData(proj)$v2_celltype=="Basal_Myoepithelial"]
cat("C0 Basal_Myoepithelial cells:",length(cells),"\n")
p0<-proj[cells, ]
p0<-addIterativeLSI(p0,useMatrix="TileMatrix",name="LSI_C0",varFeatures=25000,dimsToUse=1:30,iterations=2,force=TRUE)
lsi<-getReducedDims(p0,"LSI_C0"); hc<-as.matrix(harmony::RunHarmony(lsi,as.data.frame(getCellColData(p0)),"Dataset",verbose=FALSE)); rownames(hc)<-rownames(lsi)
tmpl<-p0@reducedDims[["LSI_C0"]]; tmpl$matDR<-hc; p0@reducedDims[["Harmony_C0"]]<-tmpl
p0<-addClusters(p0,reducedDims="Harmony_C0",name="subC",resolution=1.0,force=TRUE)
p0<-addUMAP(p0,reducedDims="Harmony_C0",name="UMAP_C0",force=TRUE,minDist=0.3)
cat("\nsubclusters:",length(unique(p0$subC)),"\n")
cc<-as.data.table(getCellColData(p0)); cc[,cell:=getCellNames(p0)]
# Per-subcluster: dataset composition + size
dscomp<-cc[, .N, by=.(subC,Dataset)]; dswide<-dcast(dscomp, subC~Dataset, value.var="N", fill=0)
fwrite(dswide, file.path(OUT,"c0_subcluster_by_dataset.csv")); cat("\n=== subcluster x dataset ===\n"); print(dswide)
# marker gene-activity per subcluster (epithelial/stroma/immune panel)
gse<-getGroupSE(p0,useMatrix="GeneScoreMatrix",groupBy="subC",divideN=TRUE); M<-assays(gse)[[1]]; rownames(M)<-rowData(gse)$name
mk<-c("KRT5","KRT14","TP63","ACTA2","OXTR","EPCAM","KRT8","KRT18","FOXA1","ESR1","GATA3","KIT","ELF5","ALDH1A3","COL1A1","PDGFRA","LUM","PECAM1","VWF","CD3D","PTPRC","MKI67")
g<-intersect(mk,rownames(M)); z<-t(scale(t(M[g,,drop=FALSE]))); zz<-as.data.table(reshape2::melt(z)); setnames(zz,c("gene","subC","z"))
fwrite(zz,file.path(OUT,"c0_subcluster_markers.csv"))
ph<-ggplot(zz,aes(factor(subC),factor(gene,levels=rev(g)),fill=z))+geom_tile()+scale_fill_gradient2(low="#2166AC",mid="white",high="#C8102E",limits=c(-2,2),oob=scales::squish)+theme_classic(base_size=9)+theme(axis.text.x=element_text(angle=45,hjust=1))+labs(title="C0 (Basal_Myoepithelial) subclusters — markers",x="subcluster",y="gene")
ggsave(file.path(FIG,"c0_subcluster_markers.png"),ph,width=11,height=8,dpi=140)
ud<-as.data.table(getEmbedding(p0,"UMAP_C0")); setnames(ud,1:2,c("U1","U2")); ud$subC<-p0$subC; ud$Dataset<-p0$Dataset
ggsave(file.path(FIG,"c0_subcluster_umap.png"),ggplot(ud,aes(U1,U2,colour=subC))+geom_point(size=.2)+theme_classic(base_size=10)+guides(colour=guide_legend(override.aes=list(size=3)))+labs(title="C0 subclustering"),width=8,height=6,dpi=140)
ggsave(file.path(FIG,"c0_subcluster_byDataset.png"),ggplot(ud,aes(U1,U2,colour=Dataset))+geom_point(size=.2)+theme_classic(base_size=10)+guides(colour=guide_legend(override.aes=list(size=3)))+labs(title="C0 coloured by dataset (batch check)"),width=8,height=6,dpi=140)
cat("DONE_MARKER\n")
