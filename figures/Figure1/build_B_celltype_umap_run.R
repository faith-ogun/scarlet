
suppressMessages({library(ggplot2); library(ggrepel); library(data.table)})
ROOT<-"/path/to/scarlet"; PREV<-"/path/to/scarlet/writing/figures/Figure1/panels/B"
um<-fread(file.path(ROOT,"analysis/layer1_accessibility/figures/umap_coords_celltype.csv"))
an<-fread(file.path(ROOT,"build/annotation_rna/outputs/cell_annotations.csv"))
stopifnot(nrow(um)==nrow(an))
df<-data.frame(x=um$UMAP1,y=um$UMAP2,CellType=an$celltype_v3)
df<-df[!is.na(df$CellType) & df$CellType!="",]
# Analysis set only, 2026-09-14. Low_Quality_Doublet is the QC exclusion, 53,750 nuclei, and it
# Was being drawn here as a 24th colour with its own legend row while every other number in the
# paper is on the 511,503-nucleus, 23-type set. Same filter is applied to panels C, D and F in
# build_figure1.py, so all four agree.
df<-df[df$CellType!="Low_Quality_Doublet",]
cat(sprintf("analysis set: %s nuclei, %d cell types\n",
            format(nrow(df),big.mark=","), length(unique(df$CellType))))
stopifnot(nrow(df)==511503L)
set.seed(1); df<-df[sample(nrow(df)),]
CT<-c(B_cell="#1f77b4",Basal_like_EMT="#ff7f0e",Basal_Myoepithelial="#2ca02c",CD4_T="#d62728",CD8_T="#9467bd",
 Cycling_T="#8c564b",DC="#e377c2",Endothelial="#7f7f7f",HER2_Epithelial="#bcbd22",HER2_Luminal="#17becf",
 Luminal="#ffbb78",Luminal_AR_high="#98df8a",Luminal_Proliferating="#ff9896",
 Luminal_TamR="#c5b0d5",Macrophage="#c49c94",Mast="#f7b6d2",Monocyte="#dbdb8d",NK="#9edae5",
 Normal_Epithelium_Mixed="#393b79",Normal_Myoepithelial="#637939",Plasma="#8c6d31",Stromal_CAF="#843c39",Treg="#7b4173")
dt<-as.data.table(df); cen<-dt[,.(x=median(x),y=median(y),n=.N),by=CellType][n>=2500]
mk<-function(al,labeled){
  g<-ggplot(df,aes(x,y,color=CellType))+geom_point(size=.18,stroke=0,alpha=al)+
    scale_color_manual(values=CT)+coord_fixed()+labs(x="UMAP 1",y="UMAP 2")+
    theme_classic(base_size=13)+
    theme(axis.text=element_blank(),axis.ticks=element_blank(),
          axis.title=element_text(size=12,colour="#1A2744"),
          legend.title=element_blank(),legend.text=element_text(size=8))+
    guides(color=guide_legend(override.aes=list(size=3,alpha=1),ncol=1))
  if(labeled) g<-g+geom_label_repel(data=cen,aes(x,y,label=gsub("_"," ",CellType)),
       color="#1A2744",size=3,fontface="bold",fill="white",alpha=.75,label.size=0,
       box.padding=.2,max.overlaps=Inf,seed=1,inherit.aes=FALSE)
  g
}
for(al in c(0.9,1.0)) for(lab in c(TRUE,FALSE)){
  fn<-sprintf("B_celltype_umap_%s_a%d.png", if(lab) "labeled" else "nolabels", as.integer(al*100))
  ggsave(file.path(PREV,fn), mk(al,lab), width=9, height=6.2, dpi=300, bg="white")
  cat("saved",fn,"\n")
}
