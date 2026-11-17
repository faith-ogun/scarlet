.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table)})
# One thread, as discovery ran it (Notebook 2 cell 4, addArchRThreads(threads = 1)). The first submission,
# Job 5351818, used 8 and hung for 12 h in addDoubletScores at "Simulating and Projecting Doublets" on
# the first library, after LSI and UMAP had finished in 5 minutes (UMAP n_threads = 8).
addArchRThreads(1); addArchRGenome("hg38"); set.seed(1)
ROOT <- Sys.getenv("SCARLET_ROOT"); if (!nzchar(ROOT)) stop("SCARLET_ROOT is not set")

# Step B of the Sundaram et al. 2024 TCGA breast holdout: two ArchR projects, metadata, author
# labels and doublet removal, built on MeluXina from the Step A Arrow files.
#
#   main        : the authors' own nuclei, matched by barcode (option 1). 52,975 in Tables S1 and S2;
#                 52,959 are in the Arrow files, because our TSS for 16 of them is 3.944 to 3.999
#                 against the authors' 4.001 to 4.019 (ArchR 1.0.3 against 0.9.4; checked locally by
#                 stepB0_check_author_nuclei.R). Every nucleus in this set carries an author label.
#   sensitivity : the discovery first-pass gate, all 71,024 nuclei in the Arrow files
#   doublets    : under both, per library, at the discovery parameters, scored after the gate
#                 (as Kumegawa's published gate was in discovery). Copied from
#                 build/Notebook_2_Master_Integration.ipynb cells 17 and 18.
#
# Inputs : build/holdout_sundaram_archr/ArrowFiles/ (Step A, left untouched: each project copies them)
#          hpc/holdout_sundaram/inputs/author_nuclei_brca.csv (stepB0_author_nuclei.py)
# Outputs, all under build/holdout_sundaram_archr/:
#   Project_authors_gate/, Project_first_pass_gate/  built as <name>.part, renamed only after checks
#   stepB_doublets.csv          per library and gate: nuclei before, ceiling, removed, after, scored
#   stepB_cells_<gate>.csv.gz   cell metadata after doublet removal, one row per nucleus
#
# HOLDOUT ONLY. Never pass these projects to a discovery project, a Harmony fit or a peak call.

B         <- file.path(ROOT, "build")
OUT       <- normalizePath(file.path(B, "holdout_sundaram_archr"), mustWork = TRUE)
ARROW_DIR <- file.path(OUT, "ArrowFiles")
AUTH_CSV  <- file.path(ROOT, "hpc", "holdout_sundaram", "inputs", "author_nuclei_brca.csv")
DBL_CSV   <- file.path(OUT, "stepB_doublets.csv")

cat("R      :", R.version.string, "\n")
cat("ArchR  :", as.character(packageVersion("ArchR")), "\n")
for (p in c("uwot", "RcppAnnoy", "RcppHNSW")) cat(sprintf("%-7s:", p), as.character(packageVersion(p)), "\n")
cat("threads:", getArchRThreads(), "\n")
cat("arrows :", ARROW_DIR, "\n")
cat("output :", OUT, "\n\n")

# Nuclei per library at the first-pass gate (Step A, stepA_cell_counts.csv) and, for the main
# set, the authors' nuclei inside the Arrow files (stepB0_check_author_nuclei.R).
first_pass <- c(
  BRCA_08499A64 = 3078L, BRCA_11D015DD = 1039L, BRCA_14AD76EE = 3967L, BRCA_1D939DC3 = 3153L,
  BRCA_2A65DC63 = 4596L, BRCA_5C54B79C = 3559L, BRCA_7C6A3AE4 = 3465L, BRCA_8D1E6006_T1 = 4267L,
  BRCA_8D1E6006_T2 = 8007L, BRCA_94AF19F0 = 6505L, BRCA_A91AADEA = 1318L, BRCA_C147AAD5 = 8098L,
  BRCA_C9C8D426 = 10706L, BRCA_CB96A542 = 3566L, BRCA_CC102C17 = 927L, BRCA_DD69EDE9 = 4773L)
authors <- c(
  BRCA_08499A64 = 2552L, BRCA_11D015DD = 748L, BRCA_14AD76EE = 3209L, BRCA_1D939DC3 = 2620L,
  BRCA_2A65DC63 = 3819L, BRCA_5C54B79C = 2811L, BRCA_7C6A3AE4 = 2654L, BRCA_8D1E6006_T1 = 3406L,
  BRCA_8D1E6006_T2 = 6692L, BRCA_94AF19F0 = 2190L, BRCA_A91AADEA = 996L, BRCA_C147AAD5 = 5220L,
  BRCA_C9C8D426 = 9003L, BRCA_CB96A542 = 2773L, BRCA_CC102C17 = 653L, BRCA_DD69EDE9 = 3613L)
stopifnot(sum(first_pass) == 71024L, sum(authors) == 52959L, identical(names(first_pass), names(authors)))

# Sample metadata, copied from Notebook 1b cell 24 (subtype 16 of 16 against Tables S3 and S7).
subtype_map <- c(
  BRCA_08499A64 = "Luminal", BRCA_11D015DD = "HER2", BRCA_14AD76EE = "Luminal", BRCA_1D939DC3 = "HER2",
  BRCA_2A65DC63 = "Basal", BRCA_5C54B79C = "Luminal", BRCA_7C6A3AE4 = "Basal", BRCA_8D1E6006_T1 = "HER2",
  BRCA_8D1E6006_T2 = "HER2", BRCA_94AF19F0 = "HER2", BRCA_A91AADEA = "Luminal", BRCA_C147AAD5 = "HER2",
  BRCA_C9C8D426 = "Luminal", BRCA_CB96A542 = "Basal", BRCA_CC102C17 = "Basal", BRCA_DD69EDE9 = "Basal")
uuid_map <- c(
  BRCA_08499A64    = "08499A64-3FD8-4E62-AF08-3C66AF93CAE7",
  BRCA_11D015DD    = "11D015DD-1250-48BC-8B5D-3262C97F164B",
  BRCA_14AD76EE    = "14AD76EE-12F9-40B3-8DCD-4A256E02CF8D",
  BRCA_1D939DC3    = "1D939DC3-EF0C-40BF-BC60-8C5D46345265",
  BRCA_2A65DC63    = "2A65DC63-F8CC-4EF4-AB23-3F5FD880FB5E",
  BRCA_5C54B79C    = "5C54B79C-DA02-4B22-9FC2-3D61BFFC5559",
  BRCA_7C6A3AE4    = "7C6A3AE4-E2EA-42B3-B3F1-81C19E6F2170",
  BRCA_8D1E6006_T1 = "8D1E6006-85CB-484A-8B5C-30766D90137B",
  BRCA_8D1E6006_T2 = "8D1E6006-85CB-484A-8B5C-30766D90137B",
  BRCA_94AF19F0    = "94AF19F0-1F2A-41EC-8CB6-96C76227811F",
  BRCA_A91AADEA    = "A91AADEA-8299-46D9-A250-76896D690AFD",
  BRCA_C147AAD5    = "C147AAD5-A8F1-41D5-8709-21820BE50902",
  BRCA_C9C8D426    = "C9C8D426-A3FD-4455-89A9-768BC01D66A9",
  BRCA_CB96A542    = "CB96A542-7AC1-4FEC-A5D2-458D8EEDC6C4",
  BRCA_CC102C17    = "CC102C17-C1CA-427A-8C7D-D3E79748A0CD",
  BRCA_DD69EDE9    = "DD69EDE9-142D-46E2-AA06-58D07D3230FB")

# Guards: Step A passed, its Arrow files are all there, and neither project exists yet.
stepA <- fread(file.path(OUT, "stepA_cell_counts.csv"))
stopifnot(nrow(stepA) == 16L, all(stepA$match), sum(stepA$observed) == 71024L)
arrows <- file.path(ARROW_DIR, paste0(names(first_pass), ".arrow"))
stopifnot(all(file.exists(arrows)))
GATES <- c(authors_gate = "Project_authors_gate", first_pass_gate = "Project_first_pass_gate")
for (g in GATES) {
  if (dir.exists(file.path(OUT, g))) stop(g, " already exists; refusing to overwrite a finished build")
  if (dir.exists(file.path(OUT, paste0(g, ".part"))))
    stop(g, ".part exists from an earlier run; inspect it and remove it by hand before rerunning")
}

auth <- fread(AUTH_CSV)
stopifnot(nrow(auth) == 52975L, !anyDuplicated(auth$cellName), all(auth$Sample %in% names(first_pass)))
setwd(OUT)

build_gate <- function(gate) {
  final <- file.path(OUT, GATES[[gate]])
  part  <- paste0(final, ".part")
  dir.create(part)
  part  <- normalizePath(part)   # saveArchRProject compares against a normalised path
  cat("\n==========", gate, "==========\n")

  proj <- ArchRProject(ArrowFiles = arrows, outputDirectory = part, copyArrows = TRUE, showLogo = FALSE)
  stopifnot(nCells(proj) == 71024L)

  cells <- rownames(getCellColData(proj))
  if (gate == "authors_gate") {
    keep <- auth$cellName[auth$cellName %in% cells]
    proj@cellColData <- proj@cellColData[keep, , drop = FALSE]
  }
  smp <- proj$Sample
  proj$Subtype    <- unname(subtype_map[smp])
  proj$TissueType <- "Tumour"
  proj$Dataset    <- "Sundaram_TCGA_2024"
  proj$Platform   <- "10x Chromium"
  proj$UUID       <- unname(uuid_map[smp])
  proj$Donor      <- sub("_T[12]$", "", smp)        # the two TCGA-A2-A0EY libraries share one donor
  m <- match(rownames(getCellColData(proj)), auth$cellName)
  proj$AuthorTable <- auth$AuthorTable[m]
  proj$AuthorLabel <- auth$AuthorLabel[m]
  proj$AuthorTSS   <- auth$AuthorTSS[m]

  before <- table(factor(proj$Sample, levels = names(first_pass)))
  want   <- if (gate == "authors_gate") authors else first_pass
  if (!all(before == want[names(before)])) {
    print(rbind(observed = before, expected = want[names(before)]))
    stop(gate, ": nuclei per library before doublet removal differ from the expected counts. ",
         "This is a finding for the log; do not loosen the check.")
  }
  if (gate == "authors_gate") stopifnot(!anyNA(proj$AuthorLabel))
  cat(gate, ": ", sum(before), " nuclei before doublet removal, every library as expected\n", sep = "")

  # Discovery parameters, Notebook 2 cells 17 and 18.
  proj <- addDoubletScores(input = proj, k = 10, knnMethod = "UMAP", LSIMethod = 1, threads = 1)
  proj <- filterDoublets(ArchRProj = proj, filterRatio = 1)
  saveArchRProject(ArchRProj = proj, outputDirectory = part, load = FALSE)
  cat(gate, ": project saved to", part, "\n")

  cd <- as.data.table(as.data.frame(getCellColData(proj)), keep.rownames = "cellName")
  fwrite(cd, file.path(OUT, paste0("stepB_cells_", gate, ".csv.gz")))

  after <- table(factor(proj$Sample, levels = names(first_pass)))
  # A library ArchR declines to score keeps DoubletEnrichment at -1 for every nucleus
  scored <- tapply(cd$DoubletEnrichment >= 0, factor(cd$Sample, levels = names(first_pass)), any)
  res <- data.table(gate = gate, Sample = names(before), before = as.integer(before),
                    ceiling = as.integer(floor(as.numeric(before)^2 / 1e5)),
                    after = as.integer(after[names(before)]), scored = as.logical(scored[names(before)]))
  res[, removed := before - after]
  setcolorder(res, c("gate", "Sample", "before", "ceiling", "removed", "after", "scored"))
  print(res)
  cat(gate, ": removed", sum(res$removed), "of", sum(res$before), "against a ceiling of",
      sum(res$ceiling), "; after:", sum(res$after), "\n")
  stopifnot(all(res$removed >= 0), all(res$removed <= res$ceiling))

  if (!file.rename(part, final)) stop("could not rename ", part)
  chk <- loadArchRProject(final, showLogo = FALSE)
  stopifnot(nCells(chk) == sum(res$after), all(file.exists(getArrowFiles(chk))))
  cat(gate, ": renamed to", final, "and reloaded,", nCells(chk), "nuclei\n")
  res
}

res <- rbindlist(lapply(names(GATES), build_gate))
fwrite(res, paste0(DBL_CSV, ".part"))
if (!file.rename(paste0(DBL_CSV, ".part"), DBL_CSV)) stop("could not rename the doublet CSV")

cat("\n=== summary ===\n")
print(res[, .(before = sum(before), ceiling = sum(ceiling), removed = sum(removed),
              after = sum(after), libraries_not_scored = sum(!scored)), by = gate])
cat("DONE_MARKER\n")
