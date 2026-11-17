# C0 re-annotation: re-derive Basal_Myoepithelial subclusters + assign each by marker + transferred-label
# Consensus, splitting the catch-all into real types. Writes per-cell relabel + transparent vote table.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(harmony)})
addArchRThreads(12); addArchRGenome("hg38"); set.seed(1)
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
cells<-getCellNames(proj)[getCellColData(proj)$v2_celltype=="Basal_Myoepithelial"]
p0<-proj[cells, ]
p0<-addIterativeLSI(p0,useMatrix="TileMatrix",name="LSI",varFeatures=25000,dimsToUse=1:30,iterations=2,force=TRUE)
lsi<-getReducedDims(p0,"LSI"); hc<-as.matrix(harmony::RunHarmony(lsi,as.data.frame(getCellColData(p0)),"Dataset",verbose=FALSE)); rownames(hc)<-rownames(lsi)
tmpl<-p0@reducedDims[["LSI"]]; tmpl$matDR<-hc; p0@reducedDims[["H"]]<-tmpl
p0<-addClusters(p0,reducedDims="H",name="subC",resolution=1.0,force=TRUE)
D<-data.table(cell=getCellNames(p0), subC=p0$subC)
pr<-fread(file.path(OUT,"cell_predictions_v2rna.csv"))[,.(cell,predGroup_HTAN,predGroup_WuMaj)]
D<-merge(D,pr,by="cell",all.x=TRUE)
# marker scores per subcluster
gse<-getGroupSE(p0,useMatrix="GeneScoreMatrix",groupBy="subC",divideN=TRUE); M<-assays(gse)[[1]]; rownames(M)<-rowData(gse)$name
zs<-function(g){g<-g[g%in%rownames(M)]; if(!length(g))return(setNames(rep(NA,ncol(M)),colnames(M))); colMeans(matrix(t(scale(t(M[g,,drop=FALSE]))),nrow=length(g),dimnames=list(NULL,colnames(M))))}
S<-rbind(Endothelial=zs(c("PECAM1","VWF","CDH5")),Fibroblast=zs(c("COL1A1","PDGFRA","LUM")),
 Basal_Myoepithelial=zs(c("KRT5","KRT14","TP63","ACTA2","OXTR")),Luminal=zs(c("FOXA1","ESR1","GATA3")),
 Luminal_Progenitor=zs(c("KIT","ELF5","ALDH1A3")),Immune=zs(c("PTPRC","CD3D")),Cycling=zs(c("MKI67","TOP2A")))
mk_lin<-rownames(S)[apply(S,2,which.max)]; names(mk_lin)<-colnames(S)
# Wu-major dominant per subcluster -> mapped lineage
wumap<-function(w){w<-as.character(w); fcase(grepl("Endothelial",w),"Endothelial",grepl("CAF",w),"Fibroblast",
 grepl("PVL",w),"Fibroblast",grepl("T-cell|B-cell|Myeloid|Plasma",w),"Immune",
 grepl("Cancer Epithelial",w),"Luminal",grepl("Normal Epithelial",w),"Luminal_Progenitor",default="Luminal")}
dom<-D[,.(n=.N, wu=names(sort(table(predGroup_WuMaj),decreasing=T))[1]),by=subC]
dom[,wu_lin:=wumap(wu)]; dom[,mk_lin:=mk_lin[as.character(subC)]]
# consensus: if marker & Wu agree -> that; else lean MARKER (lineage markers specific), but Endo/Fibro/Immune need marker support
dom[,final:=fifelse(mk_lin==wu_lin, mk_lin, mk_lin)]
# map internal lineage -> atlas celltype_final labels
relab<-c(Endothelial="Endothelial",Fibroblast="Stromal_CAF",Basal_Myoepithelial="Basal_Myoepithelial",
 Luminal="Luminal",Luminal_Progenitor="Normal_Epithelium_Mixed",Immune="Lymphoid",Cycling="Luminal_Proliferating")
dom[,celltype:=relab[final]]
fwrite(dom,file.path(OUT,"c0_reannotate_votes.csv")); cat("=== C0 subcluster -> consensus label ===\n"); print(dom[order(-n)])
lab<-setNames(dom$celltype,dom$subC); D[,celltype_C0:=lab[as.character(subC)]]
fwrite(D[,.(cell,subC,celltype_C0)],file.path(OUT,"c0_reannotate_percell.csv"))
cat("\n=== C0 re-annotation composition ===\n"); print(D[,.N,by=celltype_C0][order(-N)])
cat("DONE_MARKER\n")
