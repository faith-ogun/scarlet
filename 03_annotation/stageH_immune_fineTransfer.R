# Fine immune annotation the RIGHT way: transfer HTAN cell_type_specific2 (HAS Treg, NK, CD8 subsets, DC
# Subtypes) onto the immune compartment. Reference-based, not marker-thresholding.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(Seurat); library(data.table); library(ggplot2); library(harmony)})
addArchRThreads(12); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; REF<-file.path(B,"rna_reference"); OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
cells<-getCellNames(proj)[getCellColData(proj)$v2_celltype %in% c("Lymphoid","Myeloid","Immune_Proliferating")]
im<-proj[cells, ]
im<-addIterativeLSI(im,useMatrix="TileMatrix",name="LSI_imm",varFeatures=25000,dimsToUse=1:30,iterations=2,force=TRUE)
lsi<-getReducedDims(im,"LSI_imm"); hc<-as.matrix(harmony::RunHarmony(lsi,as.data.frame(getCellColData(im)),"Dataset",verbose=FALSE)); rownames(hc)<-rownames(lsi)
tmpl<-im@reducedDims[["LSI_imm"]]; tmpl$matDR<-hc; im@reducedDims[["Harmony_imm"]]<-tmpl
im<-addClusters(im,reducedDims="Harmony_imm",name="immC",resolution=2.0,force=TRUE)
im<-addUMAP(im,reducedDims="Harmony_imm",name="UMAP_imm",force=TRUE,minDist=0.3)
# build HTAN fine reference (cells with cell_type_specific2), downsample
ref<-readRDS(file.path(REF,"reference_htan_fine.rds"))   # FIXED: this one has specific2 populated
imm_cats<-c("Treg","NK","NKT","CD4_Memory","CD4_1","CD4_Tfh","CD4_T","CD4_T_activated","Mixed_T",
 "CD8_Effector_Memory","CD8_1","CD8_T","CD8_CTL","Exhausted_CD8","CD8_T_exhausted","CD8_T_preexhausted_GZMK+",
 "Pre-exhausted_T_IFN_responding","CD8_T_proliferating","Proliferating_T","Monocyte","Macrophage","Mono_Macro",
 "cDC1","cDC2","pDC","DC","Mast","B","Plasma")
ref<-subset(ref, cells=colnames(ref)[ref$cell_type_specific2 %in% imm_cats])   # immune-only
g<-as.character(ref$cell_type_specific2); set.seed(1)
idx<-unlist(lapply(split(seq_along(g),g),function(ix) if(length(ix)>1500) sample(ix,1500) else ix),use.names=FALSE)
ref<-subset(ref, cells=colnames(ref)[idx])
cat("fine immune ref cells:",ncol(ref),"| categories:",length(unique(ref$cell_type_specific2)),"\n")
print(sort(table(ref$cell_type_specific2),decreasing=TRUE))
im<-addGeneIntegrationMatrix(im,useMatrix="GeneScoreMatrix",matrixName="GIM_fine",reducedDims="Harmony_imm",
     seRNA=ref,addToArrow=FALSE,groupRNA="cell_type_specific2",nameCell="fc",nameGroup="fineSpec",nameScore="fineScore",force=TRUE,threads=12)
cc<-data.table(cell=getCellNames(im),immC=im$immC,fineSpec=getCellColData(im)$fineSpec,fineScore=getCellColData(im)$fineScore)
# collapse specific2 -> clean fine immune types
coll<-function(x){ x<-as.character(x)
 fifelse(grepl("Treg",x),"Treg",
 fifelse(grepl("^NK|NKT",x),"NK",
 fifelse(grepl("CD4",x)|x=="Mixed_T","CD4_T",
 fifelse(grepl("CD8|CTL|exhaust|Exhaust",x),"CD8_T",
 fifelse(grepl("Proliferating_T|proliferating",x),"Cycling_T",
 fifelse(grepl("Macrophage|Mono_Macro",x),"Macrophage",
 fifelse(x=="Monocyte","Monocyte",
 fifelse(grepl("DC",x),"DC",
 fifelse(x=="Mast","Mast",
 fifelse(x=="B","B_cell",
 fifelse(x=="Plasma","Plasma","Other_nonimmune"))))))))))) }
cc[, immune_fine:=coll(fineSpec)]
# subcluster-majority smoothing (stabilise the per-cell transfer)
maj<-cc[, .(fine=names(sort(table(immune_fine),decreasing=T))[1]), by=immC]
cc[maj, immune_fine_smooth:=i.fine, on="immC"]
fwrite(cc, file.path(OUT,"immune_fineTransfer_percell.csv"))
cat("\n=== per-cell transferred fine immune ===\n"); print(cc[,.N,by=immune_fine][order(-N)])
cat("\n=== subcluster-majority fine ===\n"); print(cc[,.N,by=immune_fine_smooth][order(-N)])
ud<-as.data.table(getEmbedding(im,"UMAP_imm")); setnames(ud,1:2,c("U1","U2")); ud$fine<-cc$immune_fine_smooth
pal<-grDevices::hcl.colors(length(unique(ud$fine)),"Spectral")
ggsave(file.path(FIG,"immune_fineTransfer_umap.png"),ggplot(ud,aes(U1,U2,colour=fine))+geom_point(size=.3,alpha=.6)+scale_colour_manual(values=pal,name="Immune fine")+guides(colour=guide_legend(override.aes=list(size=3,alpha=1)))+theme_classic(base_size=11)+labs(title="Immune fine types (HTAN cell_type_specific2 transfer)"),width=9,height=7,dpi=160)
cat("DONE_MARKER\n")
