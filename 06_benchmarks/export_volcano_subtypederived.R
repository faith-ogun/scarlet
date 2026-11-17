# Export the FULL per-subtype Log2FC/FDR matrix from the RELEASED marker object, so the volcano. Part of the SCARLET analysis code (06_benchmarks).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths('/path/to/project/R_libs')
suppressMessages(library(SummarizedExperiment))
R   <- "/path/to/project/scarlet"
OUT <- file.path(R, "analysis/layer1_accessibility/outputs/volcano_v3_subtypederived")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

se <- readRDS(file.path(R, "build/annotation_rna/outputs/Layer1a_v3_A_subtypeVsSubtype.rds"))
stopifnot(nrow(se) == 627812)
rd <- rowData(se)
pk <- paste0(as.character(rd$seqnames), ":", rd$start, "-", rd$end)
l2 <- assay(se, "Log2FC"); fd <- assay(se, "FDR")
cat(sprintf("released marker object: %s peaks x %d groups (%s)\n",
            format(nrow(se), big.mark=","), ncol(se), paste(colnames(se), collapse=", ")))

tot_o <- 0; tot_c <- 0
for (j in seq_len(ncol(se))) {
  g <- colnames(se)[j]
  d <- data.frame(peak = pk, Log2FC = as.numeric(l2[, j]), FDR = as.numeric(fd[, j]))
  f <- file.path(OUT, sprintf("volcano_SubtypeDerived_%s.csv", gsub("[^A-Za-z0-9]", "", g)))
  write.csv(d, f, row.names = FALSE)
  ok <- !is.na(d$FDR) & !is.na(d$Log2FC)
  o <- sum(ok & d$FDR <= 0.05 & d$Log2FC >=  1)
  c_ <- sum(ok & d$FDR <= 0.05 & d$Log2FC <= -1)
  tot_o <- tot_o + o; tot_c <- tot_c + c_
  cat(sprintf("  %-16s %s rows written | opened %s  closed %s\n", g,
      format(nrow(d), big.mark=","), format(o, big.mark=","), format(c_, big.mark=",")))
}
cat(sprintf("\nTOTAL opened %s + closed %s = %s\n", format(tot_o, big.mark=","),
            format(tot_c, big.mark=","), format(tot_o + tot_c, big.mark=",")))
# The guard: these must be the released numbers, or the wrong object was read.
if (tot_o != 38164L || tot_c != 28851L)
  stop(sprintf("expected 38,164 opened and 28,851 closed (67,015 total); got %d and %d. Wrong object.",
       tot_o, tot_c))
cat("guard passed: reproduces the released 67,015 exactly\n")
cat("\nDONE_VOLCANO_EXPORT\n")
