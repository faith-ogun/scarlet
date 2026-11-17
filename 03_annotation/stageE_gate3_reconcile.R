# Gate 3: per-cluster reconciliation. Confusion (cluster x transferred label) for HTAN + Wu; per-cluster
# Consensus summary + proposed v2 decision. From cell_predictions (no heavy compute).
.libPaths("/path/to/project/R_libs")
suppressMessages({library(data.table); library(ggplot2)})
OUT<-"/path/to/project/scarlet/build/annotation_rna/outputs"; FIG<-"/path/to/project/scarlet/build/annotation_rna/figures"
M<-fread(file.path(OUT,"cell_predictions_v2rna.csv"))
M[, lab:=paste0(Cluster," ",CellType_v1)]
topf<-function(x){ t<-sort(table(x),decreasing=TRUE); sprintf("%s (%.0f%%)", names(t)[1], 100*t[1]/length(x)) }
top2<-function(x){ t<-sort(table(x),decreasing=TRUE); if(length(t)>1) sprintf("%s (%.0f%%)",names(t)[2],100*t[2]/length(x)) else "" }
S<-M[, .(n=.N,
  topHTAN=topf(predGroup_HTAN), HTAN2=top2(predGroup_HTAN), medHTAN=round(median(predScore_HTAN,na.rm=T),2),
  topWuMaj=topf(predGroup_WuMaj), medWuMaj=round(median(predScore_WuMaj,na.rm=T),2),
  topWuMin=topf(predGroup_WuMin)), by=.(Cluster,CellType_v1)][order(-n)]
fwrite(S, file.path(OUT,"gate3_per_cluster_reconciliation.csv"))
cat("=== Gate 3 per-cluster reconciliation ===\n"); print(S, nrows=40)
# confusion heatmaps (row-normalised), clusters ordered by CellType
mkcm<-function(col,tag){
  cm<-M[, .N, by=c("lab",col)]; setnames(cm,col,"pred"); cm[, frac:=N/sum(N), by=lab]
  ord<-S[order(CellType_v1,-n), paste0(Cluster," ",CellType_v1)]
  cm[, lab:=factor(lab, levels=rev(ord))]
  ggplot(cm, aes(pred, lab, fill=frac))+geom_tile()+
    geom_text(aes(label=ifelse(frac>=0.15,sprintf("%.0f",100*frac),"")),size=2,colour="white")+
    scale_fill_gradient(low="#F5F6F8",high="#1A2744",labels=scales::percent)+
    theme_classic(base_size=8)+theme(axis.text.x=element_text(angle=45,hjust=1))+
    labs(title=paste0("Gate 3: v1 cluster (rows) x ",tag," transferred label"),x=paste(tag,"predicted"),y="v1 cluster")
}
ggsave(file.path(FIG,"gate3_confusion_HTAN.png"), mkcm("predGroup_HTAN","HTAN"), width=10,height=9,dpi=140)
ggsave(file.path(FIG,"gate3_confusion_WuMaj.png"), mkcm("predGroup_WuMaj","Wu-major"), width=9,height=9,dpi=140)
cat("DONE_MARKER\n")
