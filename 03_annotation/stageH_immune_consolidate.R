.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(ggplot2); library(ggrepel)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
ft<-fread(file.path(OUT,"immune_fineTransfer_percell.csv"))   # cell, immC, fineSpec, fineScore, immune_fine(transfer), immune_fine_smooth
setkey(ft,cell)
immcells<-getCellNames(proj)[getCellColData(proj)$v2_celltype %in% c("Lymphoid","Myeloid","Immune_Proliferating")]
im<-proj[immcells, ]
im$immC<-ft[getCellNames(im), immC]
im$v2<-getCellColData(im)$v2_celltype
# Myeloid marker gene-activity per immC subcluster
gse<-getGroupSE(im,useMatrix="GeneScoreMatrix",groupBy="immC",divideN=TRUE); M<-assays(gse)[[1]]; rownames(M)<-rowData(gse)$name
sc<-function(g){g<-g[g%in%rownames(M)]; if(!length(g))return(setNames(rep(-9,ncol(M)),colnames(M))); colMeans(matrix(t(scale(t(M[g,,drop=FALSE]))),nrow=length(g),dimnames=list(NULL,colnames(M))))}
S<-rbind(Macrophage=sc(c("CD68","C1QA","LYZ")), Monocyte=sc(c("CD14","FCGR3A")), DC=sc(c("FLT3","CLEC9A","CD1C","LILRA4")), Mast=sc(c("TPSAB1","CPA3")))
mye_lab<-setNames(rownames(S)[apply(S,2,which.max)], colnames(S))   # per-immC myeloid argmax
cat("=== myeloid subcluster -> marker label ===\n"); print(mye_lab)
# final per-cell: myeloid cells -> marker label of their subcluster; else transfer fine
d<-data.table(cell=getCellNames(im), v2=im$v2, immC=im$immC, transfer=ft[getCellNames(im),immune_fine])
d[, immune_fine := ifelse(v2=="Myeloid", mye_lab[as.character(immC)], transfer)]
fwrite(d[, .(cell,immune_fine)], file.path(OUT,"immune_fine_FINAL_percell.csv"))
cat("\n=== FINAL immune_fine composition ===\n"); print(d[,.N,by=immune_fine][order(-N)])
# merge into cell_annotations
ann<-fread(file.path(OUT,"cell_annotations.csv")); setkey(d,cell)
ann[, immune_fine := d[ann$cell, immune_fine]]
ann[, celltype_final := ifelse(!is.na(immune_fine) & immune_fine!="", immune_fine, v2_celltype)]
fwrite(ann, file.path(OUT,"cell_annotations.csv"))
cat("\n=== celltype_final composition ===\n"); print(ann[,.N,by=celltype_final][order(-N)])
# global atlas UMAP recoloured by celltype_final (existing coords)
uc<-fread("/path/to/project/scarlet/analysis/layer1_accessibility/Plots/umap_coords_celltype.csv")
clf<-fread(file.path(B,"snapatac2_io/snapatac2_clusters.csv"))
um<-data.table(cell=clf$cell,U1=uc$UMAP1,U2=uc$UMAP2); P<-merge(um,ann[,.(cell,cf=celltype_final)],by="cell")
cent<-P[,.(U1=median(U1),U2=median(U2)),by=cf]; pal<-grDevices::hcl.colors(length(unique(P$cf)),"Spectral")
g<-ggplot(P,aes(U1,U2,colour=cf))+geom_point(size=.15,alpha=.5)+scale_colour_manual(values=pal,name="cell type (final)")+
 ggrepel::geom_text_repel(data=cent,aes(label=cf),colour="black",size=2.7,max.overlaps=Inf,bg.color="white",bg.r=.12)+
 guides(colour=guide_legend(override.aes=list(size=3,alpha=1)))+labs(title="SCARLET atlas — final annotation (coarse + fine immune)",subtitle=paste0(nrow(P)," nuclei"),x="UMAP1",y="UMAP2")+theme_classic(base_size=11)+theme(legend.text=element_text(size=6))
ggsave(file.path(FIG,"UMAP_celltype_final.png"),g,width=12,height=9,dpi=160)
g2<-g+ggplot2::theme(legend.position="right"); g2$layers<-g2$layers[1]  # drop repel labels for a clean BioRender base
ggsave(file.path(FIG,"UMAP_celltype_final_NOLABELS.png"),ggplot(P,aes(U1,U2,colour=cf))+geom_point(size=.15,alpha=.5)+scale_colour_manual(values=pal,name="cell type (final)")+guides(colour=guide_legend(override.aes=list(size=3,alpha=1)))+labs(x="UMAP1",y="UMAP2")+theme_classic(base_size=11)+theme(legend.text=element_text(size=7)),width=12,height=9,dpi=300)
cat("DONE_MARKER\n")
