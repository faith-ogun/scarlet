#!/usr/bin/env Rscript
# =============================================================================. Part of the SCARLET analysis code (03_annotation).
# Paths and the Slurm account are placeholders; see the repository README.

suppressMessages(library(data.table))

# ---- locate the repository root ---------------------------------------------
find_root <- function() {
  env <- Sys.getenv("SCARLET_ROOT", "")
  if (nzchar(env)) return(normalizePath(env, mustWork = TRUE))
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit)) {
    # <root>/build/annotation_rna/scripts/regenerate_celltype_v3.R
    return(normalizePath(file.path(dirname(sub("^--file=", "", hit[1])), "..", "..", ".."),
                         mustWork = TRUE))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

ROOT  <- find_root()
BASE  <- file.path(ROOT, "build", "annotation_rna")
OUT   <- file.path(BASE, "outputs")
MAPS  <- file.path(BASE, "annotation_maps")

F_ANN  <- file.path(OUT,  "cell_annotations.csv")
F_SUBC <- file.path(OUT,  "c0_subC_percell.csv")
F_QC   <- file.path(OUT,  "c0_subcluster_qc.csv")
F_MAP  <- file.path(MAPS, "c0_subC_to_celltype_v3.csv")

# ---- assertion machinery -----------------------------------------------------
FAILURES <- character(0)
check <- function(label, ok, got = NULL, want = NULL) {
  ok <- isTRUE(ok)
  detail <- if (!is.null(got)) sprintf("  got %s, expected %s", format(got), format(want)) else ""
  cat(sprintf("[%s] %s%s\n", if (ok) "PASS" else "FAIL", label, detail))
  if (!ok) FAILURES <<- c(FAILURES, label)
  invisible(ok)
}
die <- function(msg) { cat("FATAL: ", msg, "\n", sep = ""); quit(status = 1L) }

for (f in c(F_ANN, F_SUBC, F_QC, F_MAP)) {
  if (!file.exists(f)) die(sprintf("required input missing: %s", f))
}

C0_LABEL   <- "Basal_Myoepithelial"   # the v2 label of the oversized cluster C0
TSS_CUTOFF <- 6                       # the mechanical low-quality threshold
LQ         <- "Low_Quality_Doublet"

cat("SCARLET :: regenerate celltype_v3\n")
cat("repository root: ", ROOT, "\n\n", sep = "")

# ---- read inputs -------------------------------------------------------------
ann  <- fread(F_ANN,  showProgress = FALSE)
subc <- fread(F_SUBC, showProgress = FALSE)
qc   <- fread(F_QC,   showProgress = FALSE)
map  <- fread(F_MAP,  showProgress = FALSE)

need <- c("cell", "v2_celltype", "celltype_final")
if (!all(need %in% names(ann)))  die("cell_annotations.csv is missing one of: cell, v2_celltype, celltype_final")
if (!all(c("cell", "subC") %in% names(subc)))            die("c0_subC_percell.csv must have columns cell, subC")
if (!all(c("subC", "medTSS", "n") %in% names(qc)))       die("c0_subcluster_qc.csv must have columns subC, n, medTSS")
if (!all(c("subC", "celltype_v3", "basis") %in% names(map))) die("the map must have columns subC, celltype_v3, basis")

has_shipped <- "celltype_v3" %in% names(ann)

# ---- the C0 nuclei -----------------------------------------------------------
c0_cells <- ann[v2_celltype == C0_LABEL, cell]
check("C0 membership matches the per-cell subcluster table",
      setequal(c0_cells, subc$cell), length(c0_cells), nrow(subc))
check("per-cell subcluster table has no duplicate barcodes",
      !anyDuplicated(subc$cell), nrow(subc), uniqueN(subc$cell))

# ---- half one: mechanical, re-derived from the QC table ----------------------
lowq_derived  <- sort(qc[medTSS < TSS_CUTOFF, as.character(subC)])
lowq_recorded <- sort(map[celltype_v3 == LQ, as.character(subC)])
check(sprintf("map's Low_Quality_Doublet set equals the median TSS < %g rule", TSS_CUTOFF),
      identical(lowq_derived, lowq_recorded),
      paste(lowq_recorded, collapse = " "), paste(lowq_derived, collapse = " "))
check("every Low_Quality_Doublet subcluster is recorded with basis = qc_rule",
      all(map[celltype_v3 == LQ, basis] == "qc_rule"))
check("every surviving subcluster is recorded with basis = curated",
      all(map[celltype_v3 != LQ, basis] == "curated"))

# ---- half two: the curation, read from the recorded map ----------------------
check("map covers exactly the subclusters present in the data",
      setequal(as.character(map$subC), unique(as.character(subc$subC))),
      uniqueN(subc$subC), nrow(map))
check("map has 25 subclusters", nrow(map) == 25L, nrow(map), 25L)

lab <- setNames(as.character(map$celltype_v3), as.character(map$subC))
subc[, subC := as.character(subC)]
subc[, v3_from_subC := lab[subC]]
check("no subcluster left unmapped", !anyNA(subc$v3_from_subC),
      sum(is.na(subc$v3_from_subC)), 0L)

# ---- apply: v3 = v2 everywhere except C0 -------------------------------------
ann <- merge(ann, subc[, .(cell, v3_from_subC)], by = "cell", all.x = TRUE, sort = FALSE)
ann[, celltype_v3_regen := fifelse(v2_celltype == C0_LABEL, v3_from_subC, as.character(celltype_final))]
check("no nucleus left without a regenerated label",
      !anyNA(ann$celltype_v3_regen), sum(is.na(ann$celltype_v3_regen)), 0L)

# =============================================================================
# SELF-VERIFICATION: the numbers the manuscript reports
# =============================================================================
cat("\n--- verification against the reported atlas -------------------------\n")

n_rows   <- nrow(ann)
levels_v3 <- sort(unique(ann$celltype_v3_regen))
n_levels <- length(levels_v3)
n_types_analysis <- length(setdiff(levels_v3, LQ))
n_analysis <- ann[celltype_v3_regen != LQ, .N]
n_basal    <- ann[celltype_v3_regen == C0_LABEL, .N]

check("total nuclei = 565,253",              n_rows == 565253L,          n_rows, 565253L)
check("celltype_v3 has 24 levels",           n_levels == 24L,            n_levels, 24L)
check("23 cell types after excluding Low_Quality_Doublet",
                                             n_types_analysis == 23L,    n_types_analysis, 23L)
check("analysis set = 511,503 nuclei",       n_analysis == 511503L,      n_analysis, 511503L)
check("Basal_Myoepithelial = 25,670",        n_basal == 25670L,          n_basal, 25670L)
check("no Ambiguous label survives",         !any(grepl("Ambiguous", levels_v3, fixed = TRUE)),
      paste(grep("Ambiguous", levels_v3, value = TRUE), collapse = " "), "none")
check("total = analysis set + Low_Quality_Doublet",
      n_analysis + ann[celltype_v3_regen == LQ, .N] == n_rows)

# The five C0 destination counts documented in v3_annotation_explainer_2026-06-29
c0_expected <- c(Low_Quality_Doublet = 51444L, Basal_Myoepithelial = 25670L,
                 Normal_Epithelium_Mixed = 29645L, Stromal_CAF = 13435L,
                 Endothelial = 3271L, Luminal = 633L)
c0_got <- table(ann[v2_celltype == C0_LABEL, celltype_v3_regen])
for (k in names(c0_expected)) {
  check(sprintf("C0 -> %s", k), isTRUE(as.integer(c0_got[k]) == c0_expected[[k]]),
        as.integer(c0_got[k]), c0_expected[[k]])
}
check("C0 relabelling is closed over 124,098 nuclei",
      sum(c0_got) == 124098L, sum(c0_got), 124098L)

# =============================================================================
# AGREEMENT with the shipped column
# =============================================================================
agree_pct <- NA_real_
if (has_shipped) {
  cat("\n--- agreement with the shipped celltype_v3 --------------------------\n")
  n_agree   <- ann[celltype_v3_regen == celltype_v3, .N]
  agree_pct <- 100 * n_agree / n_rows
  cat(sprintf("identical labels: %s / %s (%.6f%%)\n",
              format(n_agree, big.mark = ","), format(n_rows, big.mark = ","), agree_pct))
  if (n_agree < n_rows) {
    cat("\ndisagreements, shipped -> regenerated:\n")
    print(ann[celltype_v3_regen != celltype_v3, .N, by = .(celltype_v3, celltype_v3_regen)][order(-N)])
  }
  check("regeneration reproduces the shipped celltype_v3 exactly",
        n_agree == n_rows, n_agree, n_rows)
} else {
  cat("\nNote: cell_annotations.csv carries no shipped celltype_v3 column; ",
      "agreement could not be measured.\n", sep = "")
}

# =============================================================================
# WRITE
# =============================================================================
fwrite(ann[, .(cell, celltype_v3 = celltype_v3_regen)],
       file.path(OUT, "celltype_v3_regenerated.csv"))

audit <- merge(qc[, .(subC = as.character(subC), n, medTSS, medFrags)],
               map[, .(subC = as.character(subC), celltype_v3, basis, evidence)],
               by = "subC", all = TRUE)
audit[, n_cells_observed := subc[, .N, by = subC][match(audit$subC, subC), N]]
setorder(audit, -n)
fwrite(audit, file.path(OUT, "celltype_v3_regeneration_audit.csv"))
cat("\nwrote outputs/celltype_v3_regenerated.csv\n")
cat("wrote outputs/celltype_v3_regeneration_audit.csv\n")

if ("--write-back" %in% commandArgs(trailingOnly = TRUE)) {
  if (length(FAILURES)) die("refusing --write-back while assertions are failing")
  bak <- sprintf("%s.bak-%s", F_ANN, format(Sys.time(), "%Y%m%dT%H%M%S"))
  file.copy(F_ANN, bak, overwrite = FALSE)
  orig <- fread(F_ANN, showProgress = FALSE)
  orig[, celltype_v3 := ann[match(orig$cell, ann$cell), celltype_v3_regen]]
  fwrite(orig, F_ANN)
  cat("backed up to ", bak, " and rewrote celltype_v3 in cell_annotations.csv\n", sep = "")
}

# ---- composition, for the record ---------------------------------------------
cat("\n--- celltype_v3 composition ------------------------------------------\n")
print(ann[, .N, by = celltype_v3_regen][order(-N)])

cat("\n=======================================================================\n")
if (length(FAILURES)) {
  cat(sprintf("FAILED: %d assertion(s)\n", length(FAILURES)))
  for (f in FAILURES) cat("  - ", f, "\n", sep = "")
  quit(status = 1L)
}
cat("ALL ASSERTIONS PASSED\n")
if (!is.na(agree_pct)) cat(sprintf("agreement with shipped celltype_v3: %.6f%%\n", agree_pct))
quit(status = 0L)
