# Full-immune CONSENSUS fine annotation: cross-reference HTAN-coarse + Wu-minor + HTAN-fine(specific2) +
# Marker chromatin, per subcluster, two-level (lineage then fine subtype). Uniform across all immune cells.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(ggplot2); library(ggrepel)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs"); FIG<-file.path(B,"annotation_rna/figures")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
ft<-fread(file.path(OUT,"immune_fineTransfer_percell.csv")); setkey(ft,cell)        # cell, immC, fineSpec
pr<-fread(file.path(OUT,"cell_predictions_v2rna.csv"))[,.(cell,predGroup_HTAN,predGroup_WuMin)]; setkey(pr,cell)
immcells<-getCellNames(proj)[getCellColData(proj)$v2_celltype %in% c("Lymphoid","Myeloid","Immune_Proliferating")]
im<-proj[immcells, ]; im$immC<-ft[getCellNames(im),immC]
D<-data.table(cell=getCellNames(im), immC=im$immC)
D<-merge(D, pr, by="cell", all.x=TRUE); D<-merge(D, ft[,.(cell,fineSpec)], by="cell", all.x=TRUE)

## ---- marker scores per subcluster (full immune panel) ----
gse<-getGroupSE(im,useMatrix="GeneScoreMatrix",groupBy="immC",divideN=TRUE); M<-assays(gse)[[1]]; rownames(M)<-rowData(gse)$name
zsc<-function(g){g<-g[g%in%rownames(M)]; if(!length(g))return(setNames(rep(NA,ncol(M)),colnames(M))); colMeans(matrix(t(scale(t(M[g,,drop=FALSE]))),nrow=length(g),dimnames=list(NULL,colnames(M))))}
panel<-list(CD4_T=c("CD4","IL7R","CCR7"),CD8_T=c("CD8A","GZMK","GZMB"),NK=c("NCAM1","KLRD1","NKG7","GNLY"),
 Treg=c("FOXP3","IL2RA","CTLA4"),Cycling_T=c("MKI67","TOP2A"),B_cell=c("CD79A","MS4A1","CD19","BANK1"),
 Plasma=c("MZB1","JCHAIN","SDC1"),Macrophage=c("CD68","C1QA","MRC1","CD163","LYZ"),Monocyte=c("CD14","FCGR3A","VCAN","S100A8"),
 DC=c("FLT3","CLEC9A","CD1C","LILRA4"),Mast=c("TPSAB1","CPA3","MS4A2"))
Z<-sapply(panel, zsc); rownames(Z)<-colnames(M)        # subcluster x fine-type score
mk_fine<-colnames(Z)[apply(Z,1,which.max)]; names(mk_fine)<-rownames(Z)

## ---- collapse helpers ----
lin<-function(x){x<-as.character(x); fcase(
  grepl("CD4|CD8|^T |T cell|NK|Treg|Mixed_T|Cycling T|Proliferating_T|NKT",x),"T_NK",
  grepl("^B$|B cell|B-cell",x),"B", grepl("Plasma",x),"Plasma",
  grepl("Macrophage|Monocyte|Mono_Macro|DC|cDC|pDC|Myeloid",x),"Myeloid", grepl("Mast",x),"Mast", default=NA)}
fineT<-function(x){x<-as.character(x); fcase(grepl("CD4",x),"CD4_T",grepl("CD8|CTL|exhaust",x),"CD8_T",
  grepl("NK|NKT",x),"NK",grepl("Treg",x),"Treg",grepl("Cycling T|Proliferating_T",x),"Cycling_T",
  grepl("Mixed_T",x),"CD4_T", default=NA)}
fineM<-function(x){x<-as.character(x); fcase(grepl("Macrophage|Mono_Macro",x),"Macrophage",grepl("Monocyte",x),"Monocyte",
  grepl("DC|cDC|pDC",x),"DC", default=NA)}
mode1<-function(v){v<-v[!is.na(v)]; if(!length(v))return(NA); names(sort(table(v),decreasing=TRUE))[1]}

## ---- per-subcluster dominant calls + two-level consensus ----
dom<-D[, .(n=.N,
  hHTAN=mode1(predGroup_HTAN), hWu=mode1(predGroup_WuMin), hSpec=mode1(fineSpec)), by=immC]
dom[, mk:=mk_fine[as.character(immC)]]
# lineage vote (all 4 sources)
dom[, lineage := mapply(function(a,b,c,d) mode1(c(lin(a),lin(b),lin(c),lin(d))), hHTAN,hWu,hSpec,mk)]
# fine within lineage
fine_call<-function(lng,hWu,hSpec,mk){
  if(is.na(lng)) return(NA_character_)
  if(lng=="B") return("B_cell"); if(lng=="Plasma") return("Plasma"); if(lng=="Mast") return("Mast")
  if(lng=="T_NK"){ v<-c(fineT(hWu),fineT(hSpec), if(!is.na(mk)&&mk %in% c("CD4_T","CD8_T","NK","Treg","Cycling_T")) mk else NA); return(mode1(v)) }
  NA_character_ }   # Myeloid fine handled by dedicated override below (uses HTAN+Wu+Spec+markers)
dom[, immune_fine := mapply(fine_call, lineage, hWu, hSpec, mk)]
# HTAN-coarse myeloid (Mac/DC) also votes for myeloid fine:
dom[lineage=="Myeloid", immune_fine := mapply(function(hH,hWu,hSpec,mk){
  v<-c(fineM(hH),fineM(hWu),fineM(hSpec), if(mk%in%c("Macrophage","Monocyte","DC")) mk else NA)
  lab<-mode1(v); ifelse(is.na(lab),"Macrophage",lab)}, hHTAN,hWu,hSpec,mk)]
fwrite(dom, file.path(OUT,"immune_consensus_votes_by_subcluster.csv"))
cat("\n=== per-subcluster consensus (votes -> final) ===\n"); print(dom[order(-n)])

## ---- per-cell label + merge ----
lab<-setNames(dom$immune_fine, dom$immC); D[, immune_fine:=lab[as.character(immC)]]
fwrite(D[,.(cell,immC,immune_fine)], file.path(OUT,"immune_fine_FINAL_percell.csv"))
cat("\n=== FINAL immune_fine composition ===\n"); print(D[,.N,by=immune_fine][order(-N)])
ann<-fread(file.path(OUT,"cell_annotations.csv")); setkey(D,cell)
ann[, immune_fine := D[ann$cell, immune_fine]]
ann[, celltype_final := ifelse(!is.na(immune_fine)&immune_fine!="", immune_fine, v2_celltype)]
fwrite(ann, file.path(OUT,"cell_annotations.csv"))
cat("\n=== celltype_final composition ===\n"); print(ann[,.N,by=celltype_final][order(-N)])
## ---- UMAP recolour ----
uc<-fread("/path/to/project/scarlet/analysis/layer1_accessibility/Plots/umap_coords_celltype.csv")
clf<-fread(file.path(B,"snapatac2_io/snapatac2_clusters.csv")); um<-data.table(cell=clf$cell,U1=uc$UMAP1,U2=uc$UMAP2)
P<-merge(um,ann[,.(cell,cf=celltype_final)],by="cell"); cent<-P[,.(U1=median(U1),U2=median(U2)),by=cf]
pal<-grDevices::hcl.colors(length(unique(P$cf)),"Spectral")
base<-ggplot(P,aes(U1,U2,colour=cf))+geom_point(size=.15,alpha=.5)+scale_colour_manual(values=pal,name="cell type")+
  guides(colour=guide_legend(override.aes=list(size=3,alpha=1)))+labs(x="UMAP1",y="UMAP2")+theme_classic(base_size=11)+theme(legend.text=element_text(size=6))
ggsave(file.path(FIG,"UMAP_celltype_final.png"), base+ggrepel::geom_text_repel(data=cent,aes(label=cf),colour="black",size=2.6,max.overlaps=Inf,bg.color="white",bg.r=.12)+labs(title="SCARLET atlas — final annotation (consensus immune)"), width=12,height=9,dpi=160)
ggsave(file.path(FIG,"UMAP_celltype_final_NOLABELS.png"), base, width=12,height=9,dpi=300)
cat("DONE_MARKER\n")
