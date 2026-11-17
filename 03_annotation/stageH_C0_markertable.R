# C0 robust prep: higher-res subclusters + SAVE absolute marker means + z + dataset comp (for manual curation).
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(ggplot2); library(harmony)})
addArchRThreads(12); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
cells<-getCellNames(proj)[getCellColData(proj)$v2_celltype=="Basal_Myoepithelial"]
p0<-proj[cells, ]
p0<-addIterativeLSI(p0,useMatrix="TileMatrix",name="LSI",varFeatures=25000,dimsToUse=1:30,iterations=2,force=TRUE)
lsi<-getReducedDims(p0,"LSI"); hc<-as.matrix(harmony::RunHarmony(lsi,as.data.frame(getCellColData(p0)),"Dataset",verbose=FALSE)); rownames(hc)<-rownames(lsi)
tmpl<-p0@reducedDims[["LSI"]]; tmpl$matDR<-hc; p0@reducedDims[["H"]]<-tmpl
p0<-addClusters(p0,reducedDims="H",name="subC",resolution=2.0,force=TRUE)   # higher res
cat("subclusters @res2.0:",length(unique(p0$subC)),"\n")
fwrite(data.table(cell=getCellNames(p0),subC=p0$subC), file.path(OUT,"c0_subC_percell.csv"))
# Dataset composition per subcluster
cc<-as.data.table(getCellColData(p0)); cc[,subC:=p0$subC]
fwrite(dcast(cc[,.N,by=.(subC,Dataset)], subC~Dataset, value.var="N", fill=0), file.path(OUT,"c0_subC_dataset.csv"))
fwrite(cc[,.N,by=subC][order(-N)], file.path(OUT,"c0_subC_sizes.csv"))
# ABSOLUTE marker gene-activity per subcluster (the table I'll curate from)
gse<-getGroupSE(p0,useMatrix="GeneScoreMatrix",groupBy="subC",divideN=TRUE); M<-assays(gse)[[1]]; rownames(M)<-rowData(gse)$name
mk<-c("KRT5","KRT14","TP63","ACTA2","OXTR","EPCAM","KRT8","KRT18","FOXA1","ESR1","GATA3","KIT","ELF5","ALDH1A3","COL1A1","PDGFRA","LUM","DCN","PECAM1","VWF","CDH5","PTPRC","CD3D","CD68","MKI67")
mk<-mk[mk%in%rownames(M)]; tab<-round(t(M[mk,,drop=FALSE]),2)
abst<-data.table(subC=rownames(tab)); abst<-cbind(abst, as.data.table(tab))
fwrite(abst, file.path(OUT,"c0_subC_marker_means.csv")); cat("\n=== ABSOLUTE marker means per subcluster ===\n"); print(abst)
# z heatmap for visual
z<-t(scale(t(M[mk,,drop=FALSE]))); zz<-as.data.table(reshape2::melt(z)); setnames(zz,c("gene","subC","z"))
ph<-ggplot(zz,aes(factor(subC),factor(gene,levels=rev(mk)),fill=z))+geom_tile()+scale_fill_gradient2(low="#2166AC",mid="white",high="#C8102E",limits=c(-2,2),oob=scales::squish)+theme_classic(base_size=8)+theme(axis.text.x=element_text(angle=45,hjust=1,size=6))+labs(title="C0 subclusters @res2.0 - markers (for curation)",x="subC",y="gene")
ggsave(file.path(FIG,"c0_markertable_heatmap.png"),ph,width=13,height=7,dpi=150)
cat("DONE_MARKER\n")
