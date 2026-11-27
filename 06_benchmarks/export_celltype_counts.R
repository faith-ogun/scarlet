# Nuclei per celltype_v3, SubtypeDerived and Subtype group in the released 511,503-nucleus atlas (read by the Fig. 2a builder). Part of the SCARLET analysis code (06_benchmarks).
# Paths and the Slurm account are placeholders; see the repository README.
# Current per-celltype_v3 and per-SubtypeDerived nuclei counts for the released 511,503 atlas.
# The local composition table is the superseded 565,253 cell set, so Figure 2A cannot be built
# from it. This exports counts only; it touches no matrix.
.libPaths('/path/to/project/R_libs')
suppressMessages({ library(ArchR); library(data.table) })
addArchRThreads(threads = 4); addArchRGenome("hg38")
proj <- loadArchRProject("/path/to/project/scarlet/build/SCARLET_Atlas_full", showLogo = FALSE)
nc <- nCells(proj)
if (nc != 511503) stop(sprintf("Expected 511,503 cells, got %d. Refusing.", nc))
cd <- getCellColData(proj)
OUT <- "/path/to/project/scarlet/analysis/_shared/outputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
for (col in c("celltype_v3", "SubtypeDerived", "Subtype")) {
  if (!col %in% colnames(cd)) { cat("absent:", col, "\n"); next }
  d <- as.data.table(table(as.character(cd[[col]])))
  setnames(d, c("group", "n_nuclei"))
  fwrite(d, file.path(OUT, sprintf("atlas_nuclei_by_%s_v511503.csv", col)))
  cat(sprintf("wrote %s: %d groups, %s nuclei\n", col, nrow(d),
              format(sum(d$n_nuclei), big.mark = ",")))
}
