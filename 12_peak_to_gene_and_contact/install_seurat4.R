# Isolated Seurat v4 env for ArchR addGeneIntegrationMatrix (ArchR is built against Seurat v4).
L<-"/path/to/project/R_libs_seurat4"
dir.create(L,showWarnings=FALSE,recursive=TRUE)
.libPaths(c(L,"/path/to/project/R_libs"))
options(repos="https://cloud.r-project.org", timeout=1200)
if(!requireNamespace("remotes",quietly=TRUE)) install.packages("remotes",lib=L)
library(remotes)
if(!file.exists(file.path(L,"SeuratObject")))
  try(install_version("SeuratObject",version="4.1.4",lib=L,upgrade="never",dependencies=FALSE))
# Hard deps often absent from the v5 lib — install the missing ones into the v4 lib first
for(dep in c("leiden","sctransform","spatstat.explore","spatstat.geom","RcppAnnoy","uwot"))
  if(!requireNamespace(dep,quietly=TRUE)) try(install.packages(dep,lib=L))
try(install_version("Seurat",version="4.4.0",lib=L,upgrade="never",dependencies=TRUE))
ok<-TRUE
v<-tryCatch({suppressMessages(library(SeuratObject)); as.character(packageVersion("SeuratObject"))},error=function(e){ok<<-FALSE;paste("SeuratObject FAIL:",conditionMessage(e))})
cat("SeuratObject:",v,"\n")
v<-tryCatch({suppressMessages(library(Seurat)); as.character(packageVersion("Seurat"))},error=function(e){ok<<-FALSE;paste("Seurat FAIL:",conditionMessage(e))})
cat("Seurat:",v,"\n"); if(!startsWith(v,"4")) ok<-FALSE
# confirm ArchR still loads alongside
v<-tryCatch({suppressMessages(library(ArchR)); "loaded"},error=function(e){ok<<-FALSE;paste("ArchR FAIL:",conditionMessage(e))})
cat("ArchR:",v,"\n")
cat(if(ok)"INSTALL_DONE\n" else "INSTALL_INCOMPLETE\n")
