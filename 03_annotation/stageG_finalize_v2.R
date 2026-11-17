# Stage G: freeze annotation_v2 (apply all Gate-3 decisions + C26/C27 per-cell rescues) + recolour UMAP.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(ggplot2); library(ggrepel)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
cc<-data.table(cell=getCellNames(proj), Cluster=getCellColData(proj)$Clusters, CellType_v1=getCellColData(proj)$CellType)

## ---- cluster -> v2 base map ----
map<-c(C0="Basal_Myoepithelial",C1="Lymphoid",C2="Luminal",C3="Stromal_CAF",C4="Myeloid",
 C5="Normal_Epithelium_Mixed",C6="Endothelial",C7="Basal_like_EMT",C8="Normal_Myoepithelial",
 C9="Luminal_Proliferating",C10="Basal_like_EMT",C11="Luminal_TamR",C12="Luminal_Proliferating",
 C13="Normal_Myoepithelial",C14="Immune_Proliferating",C15="Luminal_AR_high",C16="Luminal",
 C17="Luminal",C18="Normal_Myoepithelial",C19="Basal_like_EMT",C20="HER2_Luminal",C21="Luminal",
 C22="Immune_Proliferating",C23="Luminal",C24="HER2_Epithelial",C25="Basal_like_EMT",
 C26="__C26__",C27="__C27__",C28="Luminal_Proliferating")
cc[, v2 := map[Cluster]]

## ---- C26 per-cell (from saved subcluster run) ----
c26<-fread(file.path(OUT,"c26_percell_multilineage.csv"))  # cell, subC, nLineageHi
c26map<-c(C1="Lymphoid", C4="Luminal", C5="Luminal", C2="Low_Quality_Doublet", C3="Low_Quality_Doublet",
          C6="Low_Quality_Doublet", C7="Low_Quality_Doublet")
c26[, v2c := c26map[subC]]
cc[c26, v2 := i.v2c, on="cell"]

## ---- C27: re-subcluster, rescue the immune subcluster robustly (by dominant transferred label) ----
pred<-fread(file.path(OUT,"cell_predictions_v2rna.csv"))[, .(cell,predGroup_WuMaj)]
c27cells<-cc[Cluster=="C27", cell]
p27<-proj[c27cells, ]
p27<-addIterativeLSI(p27,useMatrix="TileMatrix",name="IterativeLSI",varFeatures=25000,dimsToUse=1:30,iterations=2,force=TRUE)
p27<-addClusters(p27,reducedDims="IterativeLSI",name="subC",resolution=0.6,force=TRUE)
d27<-data.table(cell=getCellNames(p27), subC=p27$subC)
d27<-merge(d27, pred, by="cell", all.x=TRUE)
# Subclusters whose dominant Wu label is lymphoid -> Lymphoid; else Luminal
dom<-d27[, .(top=names(sort(table(predGroup_WuMaj),decreasing=T))[1]), by=subC]
imm<-dom[top %in% c("B-cells","T-cells","Plasmablasts"), subC]
d27[, v2c := ifelse(subC %in% imm, "Lymphoid", "Luminal")]
cc[d27, v2 := i.v2c, on="cell"]
cat("C27 immune subclusters rescued:", paste(imm,collapse=","), "| C27 Lymphoid cells:", d27[v2c=="Lymphoid",.N], "\n")

## ---- save the single source of truth ----
fwrite(cc[, .(cell, Cluster, CellType_v1, v2_celltype=v2)], file.path(OUT,"cell_annotations.csv"))
cat("\n=== annotation_v2 composition ===\n"); print(cc[, .N, by=v2][order(-N)])
cat("total:", nrow(cc), " | any NA:", sum(is.na(cc$v2)), "\n")

## ---- recolour UMAP (v1 coords from umap_coords, row-order joined to snapatac2) ----
uc<-fread("/path/to/project/scarlet/analysis/layer1_accessibility/Plots/umap_coords_celltype.csv")
clf<-fread(file.path(B,"snapatac2_io/snapatac2_clusters.csv"))
stopifnot(nrow(uc)==nrow(clf), identical(uc$Cluster, clf$cluster))
um<-data.table(cell=clf$cell, U1=uc$UMAP1, U2=uc$UMAP2)
P<-merge(um, cc[, .(cell, v2)], by="cell")
cat("UMAP cells plotted:", nrow(P), "\n")
cent<-P[, .(U1=median(U1), U2=median(U2)), by=v2]
pal<-grDevices::hcl.colors(length(unique(P$v2)), "Spectral")
g<-ggplot(P, aes(U1,U2,colour=v2))+geom_point(size=.15,alpha=.5,show.legend=TRUE)+
  scale_colour_manual(values=pal)+ggrepel::geom_text_repel(data=cent,aes(label=v2),colour="black",size=3,max.overlaps=Inf,bg.color="white",bg.r=.12)+
  guides(colour=guide_legend(override.aes=list(size=3,alpha=1)))+
  labs(title="SCARLET atlas — annotation v2 (RNA-refined)", subtitle=paste0(nrow(P)," nuclei · 6 datasets"),x="UMAP1",y="UMAP2")+
  theme_classic(base_size=11)+theme(legend.text=element_text(size=7))
ggsave(file.path(FIG,"UMAP_CellType_v2rna.png"), g, width=12, height=9, dpi=160)
cat("DONE_MARKER\n")
