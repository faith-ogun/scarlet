# C0 per-subcluster QC: TSS enrichment, fragments, doublet (if present) — test if the weak bulk is low-quality.
.libPaths("/path/to/project/R_libs"); suppressMessages({library(ArchR);library(data.table)})
addArchRThreads(4); addArchRGenome("hg38")
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
sc<-fread(file.path(OUT,"c0_subC_percell.csv")); setkey(sc,cell)
cc<-as.data.table(getCellColData(proj)); cc[,cell:=getCellNames(proj)]
m<-merge(sc, cc[,.(cell,TSSEnrichment,nFrags,Dataset)], by="cell")
qc<-m[, .(n=.N, medTSS=round(median(TSSEnrichment),2), medFrags=round(median(nFrags)),
   pct_lowTSS=round(100*mean(TSSEnrichment<6),1), pct_lowFrag=round(100*mean(nFrags<3000),1),
   topDataset=names(sort(table(Dataset),decreasing=T))[1]), by=subC][order(-n)]
fwrite(qc, file.path(OUT,"c0_subcluster_qc.csv"))
cat("=== C0 per-subcluster QC (median TSS, median nFrags, %low-quality) ===\n"); print(qc)
# Atlas-wide reference: median TSS/nFrags of GOOD clusters for comparison
cat("\n=== atlas reference QC (all cells) ===\n")
print(cc[, .(medTSS=round(median(TSSEnrichment),2), medFrags=round(median(nFrags)))])
cat("DONE_MARKER\n")
