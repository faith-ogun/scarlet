.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
ROOT <- Sys.getenv("SCARLET_ROOT"); if (!nzchar(ROOT)) stop("SCARLET_ROOT is not set")

# Step C1 of the Sundaram et al. 2024 TCGA breast holdout: count holdout fragments in the 627,812
# Discovery regions. Quantification only: no statistic, no test, no comparison with discovery is
# computed here, so nothing in this step can inform how the pre-specified tests are defined (C2).
#
# Region set fixed on 17 October 2026, before any holdout result: the 627,812 discovery peaks,
# read from the discovery project with getPeakSet() and checked with length(), not nrow().
# The discovery project is only read; nothing is written to it.
#
# Inputs : build/SCARLET_Atlas_full (discovery, read only)
#          build/holdout_sundaram_archr/Project_authors_gate, Project_first_pass_gate (Step B)
# Outputs, under build/holdout_sundaram_archr/:
#   discovery_peakset_627812.rds   the region set as GRanges, with its md5 in the log
#   PeakMatrix added to both holdout projects (in their own copied Arrow files), projects re-saved
#   stepC1_qc.csv                  per library and set: nuclei, median reads in peaks, median FRiP
#   STEPC1_DONE                    written last, only if every check passes
#
# HOLDOUT ONLY. The holdout projects are never merged with the discovery project.

B    <- file.path(ROOT, "build")
DISC <- file.path(B, "SCARLET_Atlas_full")
OUT  <- normalizePath(file.path(B, "holdout_sundaram_archr"), mustWork = TRUE)
PS   <- file.path(OUT, "discovery_peakset_627812.rds")
QC   <- file.path(OUT, "stepC1_qc.csv")
DONE <- file.path(OUT, "STEPC1_DONE")
SETS <- c(authors_gate = "Project_authors_gate", first_pass_gate = "Project_first_pass_gate")
N_AFTER <- c(authors_gate = 50514L, first_pass_gate = 67927L)    # Step B, job 5353497

cat("R      :", R.version.string, "\n")
cat("ArchR  :", as.character(packageVersion("ArchR")), "\n")
cat("threads:", getArchRThreads(), "\n\n")

if (file.exists(DONE)) stop("STEPC1_DONE exists; Step C1 already finished")
for (s in SETS) stopifnot(dir.exists(file.path(OUT, s)))
setwd(OUT)

# 1. The discovery region set
if (!file.exists(PS)) {
  disc <- loadArchRProject(DISC, showLogo = FALSE)
  ps <- getPeakSet(disc)
  rm(disc); invisible(gc())
  if (length(ps) != 627812L) stop("discovery peak set has ", length(ps), " regions, not 627,812")
  saveRDS(ps, paste0(PS, ".part"))
  if (!file.rename(paste0(PS, ".part"), PS)) stop("could not rename the peak set file")
}
ps <- readRDS(PS)
stopifnot(length(ps) == 627812L, !anyDuplicated(paste(seqnames(ps), start(ps), end(ps))))
cat("discovery region set:", length(ps), "regions,", length(unique(seqnames(ps))), "chromosomes, md5",
    as.character(tools::md5sum(PS)), "\n\n")

# 2. Peak matrix in each holdout project
qc <- rbindlist(lapply(names(SETS), function(set) {
  dir <- file.path(OUT, SETS[[set]])
  proj <- loadArchRProject(dir, showLogo = FALSE)
  stopifnot(nCells(proj) == N_AFTER[[set]])
  cat("==========", set, ":", nCells(proj), "nuclei ==========\n")

  proj <- addPeakSet(ArchRProj = proj, peakSet = ps, force = TRUE)
  stopifnot(length(getPeakSet(proj)) == 627812L)
  proj <- addPeakMatrix(ArchRProj = proj)
  stopifnot("PeakMatrix" %in% getAvailableMatrices(proj), nCells(proj) == N_AFTER[[set]])
  saveArchRProject(ArchRProj = proj, outputDirectory = normalizePath(dir), load = FALSE)

  chk <- loadArchRProject(dir, showLogo = FALSE)
  stopifnot("PeakMatrix" %in% getAvailableMatrices(chk), length(getPeakSet(chk)) == 627812L,
            nCells(chk) == N_AFTER[[set]])
  cd <- as.data.table(as.data.frame(getCellColData(chk, c("Sample", "ReadsInPeaks", "FRIP"))))
  cd[, .(set = set, nuclei = .N, median_reads_in_peaks = median(ReadsInPeaks),
         median_FRiP = round(median(FRIP), 4)), by = Sample]
}))
setcolorder(qc, c("set", "Sample"))
fwrite(qc, QC)
cat("\n=== QC, per library (reads in the discovery regions) ===\n"); print(qc)

writeLines(c(format(Sys.time()), paste("peak set md5", as.character(tools::md5sum(PS)))), DONE)
cat("DONE_MARKER\n")
