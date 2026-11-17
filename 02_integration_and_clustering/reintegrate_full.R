# RIGOROUS re-integration on the FULL atlas (SCARLET_Atlas_full, 511,503 cells, all 6 datasets). Part of the SCARLET analysis code (02_integration_and_clustering).
# Paths and the Slurm account are placeholders; see the repository README.
suppressMessages(library(ArchR))
addArchRThreads(16)
OUT  <- file.path(Sys.getenv("HOME"), "scarlet_reintegration/outputs")
WORK <- file.path(Sys.getenv("HOME"), "reint_work")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
ATLAS <- "/path/to/project/scarlet/build/SCARLET_Atlas_full"

proj <- loadArchRProject(ATLAS, force = TRUE, showLogo = FALSE)
cat("loaded nCells:", nCells(proj), "| reducedDims:", paste(names(proj@reducedDims), collapse = ","), "\n")
cat("datasets:\n"); print(table(getCellColData(proj)$Dataset))
# Redirect all new writes to WORK (atlas dir stays untouched)
proj@projectMetadata$outputDirectory <- WORK

proj <- addIterativeLSI(
  ArchRProj     = proj,
  useMatrix     = "TileMatrix",
  name          = "IterativeLSI",
  iterations    = 4,
  clusterParams = list(resolution = c(0.2), sampleCells = 10000, n.start = 10),
  varFeatures   = 25000,
  dimsToUse     = 1:30,
  force         = TRUE
)
write.csv(getReducedDims(proj, "IterativeLSI"), file.path(OUT, "full_iterativeLSI.csv"))
cat("LSI complete. dims:", ncol(getReducedDims(proj, "IterativeLSI")), "\n")

for (th in c(2, 4, 8)) {
  nm <- paste0("Harmony_t", th)
  proj <- addHarmony(ArchRProj = proj, reducedDims = "IterativeLSI", name = nm,
                     groupBy = c("Dataset", "Platform"), force = TRUE, theta = c(th, th))
  write.csv(getReducedDims(proj, nm), file.path(OUT, paste0("full_harmony_t", th, ".csv")))
  cat("Harmony theta", th, "complete\n")
}
cd <- getCellColData(proj)
keep <- intersect(c("Sample", "Dataset", "Platform", "CellType", "Clusters"), colnames(cd))
write.csv(as.data.frame(cd)[, keep, drop = FALSE], file.path(OUT, "full_cellmeta.csv"))
cat("DONE\n")
