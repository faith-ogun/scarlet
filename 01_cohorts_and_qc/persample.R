.libPaths("/path/to/project/R_libs"); suppressMessages({library(ArchR);library(data.table)})
B<-"/path/to/project/scarlet/build"; OUT<-file.path(B,"annotation_rna/outputs")
proj<-loadArchRProject(file.path(B,"SCARLET_Atlas_full"),showLogo=FALSE)
cd<-as.data.table(as.data.frame(getCellColData(proj)))
atl<-cd[,.(n_atlas=.N, Dataset=Dataset[1], Platform=Platform[1]),by=Sample]
p386<-readRDS(file.path(B,"SCARLET_Atlas/Save-ArchR-Project.rds"))
c2<-as.data.table(as.data.frame(getCellColData(p386)))
cat("p386 cols:",paste(colnames(c2),collapse=","),"\n")
cols<-intersect(c("Sample","Subtype","TissueType","Metastatic","Diagnosis","Subtype_PAM50","TamoxifenTreated","Ancestry"),colnames(c2))
mode1<-function(x){x<-x[!is.na(x)&x!=""]; t<-table(x); if(length(t)) names(t)[which.max(t)] else NA}
persub<-c2[,lapply(.SD,mode1),by=Sample,.SDcols=setdiff(cols,"Sample")]
m<-merge(atl,persub,by="Sample",all.x=TRUE)
fwrite(m,file.path(OUT,"per_sample_metadata.csv"))
cat("samples:",nrow(m),"| cols:",paste(colnames(m),collapse=","),"\nDONE_PSM\n")
