.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
ROOT <- Sys.getenv("SCARLET_ROOT"); if (!nzchar(ROOT)) stop("SCARLET_ROOT is not set")

# Step A of the Sundaram et al. 2024 TCGA breast holdout: ArchR Arrow files, built on MeluXina.
#   Preamble    : build/annotation_rna/scripts/stageH_doublets.R lines 1 to 4 (threads 8 per the plan)
#   Sample names: Notebook 1b cell 14, BRCA_<first 8 of UUID>, _T1 and _T2 for 8D1E6006
#   Call        : Notebook 1b cell 16, minTSS 4, minFrags 1000, maxFrags left at its default
#   Check       : stop unless every library matches the "SCARLET gate" column of section 2
#
# HOLDOUT ONLY. These Arrow files must never be passed to a discovery project, a Harmony fit
# Or a discovery peak call.
#
# Outputs, all under build/holdout_sundaram_archr/:
#   ArrowFiles.part/  written by createArrowFiles, renamed to ArrowFiles/ only if the check passes
#   stepA_cell_counts.csv  per-library expected and observed nuclei, written (via .part) before
#                          the check so a mismatch is on disk as a finding
#   QualityControl/, ArchRLogs/  ArchR's own QC and logs

B          <- file.path(ROOT, "build")
FRAG       <- file.path(B, "holdout_sundaram_tcga", "raw", "fragments")
OUT        <- file.path(B, "holdout_sundaram_archr")
ARROW_PART <- file.path(OUT, "ArrowFiles.part")
ARROW_DIR  <- file.path(OUT, "ArrowFiles")
COUNTS_CSV <- file.path(OUT, "stepA_cell_counts.csv")

cat("R      :", R.version.string, "\n")
cat("ArchR  :", as.character(packageVersion("ArchR")), "\n")
cat("input  :", FRAG, "\n")
cat("output :", OUT, "\n\n")

# Nuclei per library at the SCARLET gate (TSS of at least 4, 1,000 to 100,000 fragments),
# from section 2 of the plan; the same numbers as Notebook 1b cell 19's saved output.
expected <- c(
  BRCA_08499A64    =  3078L,
  BRCA_11D015DD    =  1039L,
  BRCA_14AD76EE    =  3967L,
  BRCA_1D939DC3    =  3153L,
  BRCA_2A65DC63    =  4596L,
  BRCA_5C54B79C    =  3559L,
  BRCA_7C6A3AE4    =  3465L,
  BRCA_8D1E6006_T1 =  4267L,
  BRCA_8D1E6006_T2 =  8007L,
  BRCA_94AF19F0    =  6505L,
  BRCA_A91AADEA    =  1318L,
  BRCA_C147AAD5    =  8098L,
  BRCA_C9C8D426    = 10706L,
  BRCA_CB96A542    =  3566L,
  BRCA_CC102C17    =   927L,
  BRCA_DD69EDE9    =  4773L
)
stopifnot(length(expected) == 16L, sum(expected) == 71024L)

if (dir.exists(ARROW_DIR)) stop("ArrowFiles/ already exists under ", OUT, "; refusing to overwrite a finished build")
dir.create(ARROW_PART, recursive = TRUE, showWarnings = FALSE)
setwd(OUT)

# Inputs: the 16 delivered fragment files, read through their own .tbi. clean_fragments.sh is skipped.
frag_files <- list.files(FRAG, pattern = "^scATAC_BRCA_.*\\.fragments\\.tsv\\.gz$", full.names = TRUE)
uuid8   <- sub("^scATAC_BRCA_([0-9A-F]{8})_.*$", "\\1", basename(frag_files))
rep_tag <- sub("^.*_(T[0-9])\\.fragments\\.tsv\\.gz$", "\\1", basename(frag_files))
twice   <- uuid8 %in% uuid8[duplicated(uuid8)]          # only 8D1E6006 (TCGA-A2-A0EY)
sample_names <- ifelse(twice, paste0("BRCA_", uuid8, "_", rep_tag), paste0("BRCA_", uuid8))

print(data.frame(Sample = sample_names, File = basename(frag_files)), right = FALSE)
stopifnot(
  length(frag_files) == 16L,
  !anyDuplicated(sample_names),
  setequal(sample_names, names(expected)),
  all(file.exists(paste0(frag_files, ".tbi")))
)
cat("\n16 fragment files, 16 tabix indices, names match section 2.\n\n")

# Call copied from Notebook 1b cell 16. Only threads (8, set above) and outputNames differ.
ArrowFiles <- createArrowFiles(
  inputFiles      = frag_files,
  sampleNames     = sample_names,
  outputNames     = file.path(ARROW_PART, sample_names),
  minTSS          = 4,
  minFrags        = 1000,
  addTileMat      = TRUE,
  addGeneScoreMat = TRUE,
  force           = TRUE
)
cat("\ncreateArrowFiles returned", length(ArrowFiles), "files\n")

# Count nuclei in each Arrow file the way ArchRProject() does (cells with PassQC == 1).
arrow_paths <- file.path(ARROW_PART, paste0(sample_names, ".arrow"))
observed <- vapply(arrow_paths, function(f) {
  if (file.exists(f)) length(ArchR:::.availableCells(f)) else NA_integer_
}, integer(1))

counts <- data.table(
  Sample   = sample_names,
  expected = unname(expected[sample_names]),
  observed = unname(observed)
)
counts[, match := !is.na(observed) & observed == expected]
setorder(counts, Sample)
fwrite(counts, paste0(COUNTS_CSV, ".part"))
if (!file.rename(paste0(COUNTS_CSV, ".part"), COUNTS_CSV)) stop("could not rename the counts CSV")

cat("\n=== nuclei per library: observed against section 2 ===\n")
print(counts)
cat("total observed:", sum(counts$observed, na.rm = TRUE), " expected: 71024\n\n")

if (!all(counts$match)) {
  stop(sum(!counts$match), " of 16 libraries differ from section 2 of the plan. ",
       "Arrow files left in ArrowFiles.part/. This is a finding for the log; do not loosen the check.")
}
stopifnot(sum(counts$observed) == 71024L)

if (!file.rename(ARROW_PART, ARROW_DIR)) stop("could not rename ArrowFiles.part to ArrowFiles")
cat("All 16 libraries match (71,024 nuclei). Arrow files are in", ARROW_DIR, "\n")
cat("DONE_MARKER\n")
