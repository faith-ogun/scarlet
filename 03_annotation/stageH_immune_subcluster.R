# Stage H / task 6: subcluster the immune compartment (Lymphoid+Myeloid+Immune_Proliferating ~120K),
# Re-integrate (Harmony by Dataset), annotate fine subsets via Wu-min transfer + marker gene-activity.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(ggplot2)})
addArchRThreads(12); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
immtypes<-c("Lymphoid","Myeloid","Immune_Proliferating")
cells<-getCellNames(proj)[getCellColData(proj)$v2_celltype %in% immtypes]
cat("immune cells:",length(cells),"\n")
im<-proj[cells, ]
im<-addIterativeLSI(im,useMatrix="TileMatrix",name="LSI_imm",varFeatures=25000,dimsToUse=1:30,iterations=2,force=TRUE)
# harmony v1.x renamed HarmonyMatrix->RunHarmony, breaking ArchR's addHarmony -> call harmony directly + inject
suppressMessages(library(harmony)); set.seed(1)
lsi<-getReducedDims(im,reducedDims="LSI_imm")
hc<-harmony::RunHarmony(data_mat=lsi, meta_data=as.data.frame(getCellColData(im)), vars_use="Dataset", verbose=FALSE)
hc<-as.matrix(hc); rownames(hc)<-rownames(lsi)
tmpl<-im@reducedDims[["LSI_imm"]]; tmpl$matDR<-hc; im@reducedDims[["Harmony_imm"]]<-tmpl
cat("Harmony (direct RunHarmony) injected:", nrow(hc),"x",ncol(hc),"\n")
im<-addClusters(im,reducedDims="Harmony_imm",name="immC",resolution=1.2,force=TRUE)
im<-addUMAP(im,reducedDims="Harmony_imm",name="UMAP_imm",force=TRUE,minDist=0.3)
cat("\nimmune subclusters:",length(unique(im$immC)),"\n"); print(table(im$immC))
# dominant fine transferred label (Wu-min) per subcluster
pred<-fread(file.path(OUT,"cell_predictions_v2rna.csv"))[, .(cell,predGroup_WuMin,predGroup_HTAN)]
cc<-data.table(cell=getCellNames(im), immC=im$immC, v2=im$v2_celltype); cc<-merge(cc,pred,by="cell",all.x=TRUE)
dom<-cc[, .(n=.N, topWuMin=names(sort(table(predGroup_WuMin),decreasing=T))[1],
   topWuMin2=names(sort(table(predGroup_WuMin),decreasing=T))[2],
   topHTAN=names(sort(table(predGroup_HTAN),decreasing=T))[1]), by=immC][order(immC)]
fwrite(dom,file.path(OUT,"immune_subcluster_labels.csv")); cat("\n=== immune subcluster dominant fine labels ===\n"); print(dom)
fwrite(cc[, .(cell,immC,v2)], file.path(OUT,"immune_subcluster_percell.csv"))
# fine immune marker gene-activity per subcluster
gse<-getGroupSE(im,useMatrix="GeneScoreMatrix",groupBy="immC",divideN=TRUE); mat<-assays(gse)[[1]]; rownames(mat)<-rowData(gse)$name
mk<-c("CD3D","CD3E","CD8A","CD4","IL7R","CCR7","SELL","GZMK","GZMB","FOXP3","IL2RA","CTLA4",
 "NCAM1","NKG7","KLRD1","GNLY","CD79A","MS4A1","CD19","BANK1","MZB1","JCHAIN","SDC1",
 "CD68","LYZ","CD14","FCGR3A","C1QA","ITGAX","FLT3","CLEC9A","CD1C","LILRA4","TPSAB1","CPA3","MKI67","TOP2A")
g<-intersect(mk,rownames(mat)); z<-t(scale(t(mat[g,,drop=FALSE]))); zz<-as.data.table(reshape2::melt(z)); setnames(zz,c("gene","immC","z"))
ph<-ggplot(zz,aes(factor(immC),factor(gene,levels=rev(g)),fill=z))+geom_tile()+scale_fill_gradient2(low="#2166AC",mid="white",high="#C8102E",limits=c(-2,2),oob=scales::squish)+theme_classic(base_size=8)+theme(axis.text.x=element_text(angle=45,hjust=1,size=6))+labs(title="Immune subclusters — fine marker gene-activity (z)",x="immune subcluster",y="marker")
ggsave(file.path(FIG,"immune_subcluster_markers.png"),ph,width=11,height=9,dpi=150)
ud<-as.data.table(getEmbedding(im,"UMAP_imm")); setnames(ud,1:2,c("U1","U2")); ud$immC<-im$immC
ggsave(file.path(FIG,"immune_subcluster_umap.png"),ggplot(ud,aes(U1,U2,colour=immC))+geom_point(size=.25)+theme_classic(base_size=10)+guides(colour=guide_legend(override.aes=list(size=3)))+labs(title="Immune compartment subclustering (Harmony-integrated)"),width=9,height=7,dpi=150)
saveRDS(getCellColData(im), file.path(OUT,"immune_subcluster_colData.rds"))
cat("DONE_MARKER\n")
