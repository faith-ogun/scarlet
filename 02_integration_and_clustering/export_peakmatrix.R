# READ-ONLY export of a peak matrix for the PeakVI pilot, on a BALANCED cell subsample (equal cells/dataset. Part of the SCARLET analysis code (02_integration_and_clustering).
# Paths and the Slurm account are placeholders; see the repository README.
suppressMessages({library(ArchR); library(Matrix)})
addArchRThreads(16)
OUT  <- file.path(Sys.getenv("HOME"), "scarlet_reintegration/outputs")
WORK <- file.path(Sys.getenv("HOME"), "reint_work")
ATLAS <- "/path/to/project/scarlet/build/SCARLET_Atlas_full"
proj <- loadArchRProject(ATLAS, force = TRUE, showLogo = FALSE)
proj@projectMetadata$outputDirectory <- WORK
cat("available matrices:", paste(getAvailableMatrices(proj), collapse = ","), "\n")

cd <- getCellColData(proj); set.seed(1)
idx <- unlist(lapply(split(seq_len(nrow(cd)), cd$Dataset),
                     function(ii) if (length(ii) > 20000) sample(ii, 20000) else ii))
cells <- rownames(cd)[idx]
cat("balanced subsample:", length(cells), "cells\n"); print(table(cd$Dataset[idx]))
proj2 <- proj[cells, ]

se <- getMatrixFromProject(proj2, useMatrix = "PeakMatrix", binarize = TRUE)
m  <- assay(se)                                   # peaks x subcells (binary)
pm <- Matrix::rowSums(m) / ncol(m); info <- pm * (1 - pm)
elig <- which(pm > 0.01 & pm < 0.95)
keep <- elig[order(info[elig], decreasing = TRUE)][1:min(50000, length(elig))]
m2 <- m[keep, ]
cat("kept", length(keep), "variable peaks; nnz", length(m2@x), "\n")
writeMM(m2, file.path(OUT, "peakmat.mtx"))                        # peaks x cells
writeLines(colnames(se), file.path(OUT, "peakmat_barcodes.txt"))
write.csv(as.data.frame(rowRanges(se)[keep])[, c("seqnames","start","end")], file.path(OUT, "peakmat_peaks.csv"))
cat("DONE peakmat", nrow(m2), "x", ncol(m2), "\n")
