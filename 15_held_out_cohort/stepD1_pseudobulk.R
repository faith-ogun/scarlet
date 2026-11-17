.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(Matrix)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
ROOT <- Sys.getenv("SCARLET_ROOT"); if (!nzchar(ROOT)) stop("SCARLET_ROOT is not set")

# Step D1 of the Sundaram et al. 2024 TCGA breast holdout: pseudobulk count matrices for the post hoc
# Follow-ups to Step C2, all at the 627,812 discovery regions. Counting only: no statistic is computed
#
#   holdout, main set        per donor x authors' label (Tumour and the seven non-tumour categories)
#   holdout, sensitivity set per donor, nuclei both references call epithelial (the C2 sensitivity rule)
#   discovery                per sample x celltype_v3, every group with at least one nucleus; analyses
#                            apply the 20-nucleus floor and merge one donor's samples (HTAN HT088's two,
#                            Regner Patient14a/b) themselves, from the group tables
#
# Inputs : build/holdout_sundaram_archr/Project_authors_gate, Project_first_pass_gate (Steps B, C1)
#          build/holdout_sundaram_archr/stepC2/stepC2_cells_<set>.csv.gz (Step C2)
#          build/holdout_sundaram_archr/discovery_peakset_627812.rds (Step C1)
#          build/SCARLET_Atlas_full (discovery, read only: cellColData and the Arrow files' PeakMatrix)
# Outputs, under build/holdout_sundaram_archr/stepD1/:
#   stepD1_<name>_counts.rds   sparse regions x groups, rows in the 627,812-region order of Step C1
#   stepD1_<name>_groups.csv   one row per group: its fields, nuclei, reads in the regions
#   STEPD1_DONE (one level up), written last
#
# DRYRUN=1 counts two samples of each and writes to stepD1_dryrun/ instead.
#
# HOLDOUT AND DISCOVERY ARE NEVER MERGED. Nothing is written to the discovery project.

source(file.path(ROOT, "hpc", "holdout_sundaram", "stepD_functions.R"))

DRY  <- nzchar(Sys.getenv("DRYRUN"))
B    <- file.path(ROOT, "build")
DISC <- file.path(B, "SCARLET_Atlas_full")
OUT  <- normalizePath(file.path(B, "holdout_sundaram_archr"), mustWork = TRUE)
C2   <- file.path(OUT, "stepC2")
D1   <- file.path(OUT, if (DRY) "stepD1_dryrun" else "stepD1"); dir.create(D1, showWarnings = FALSE)
DONE <- file.path(OUT, "STEPD1_DONE")
SETS <- c(authors_gate = "Project_authors_gate", first_pass_gate = "Project_first_pass_gate")
N_AFTER <- c(authors_gate = 50514L, first_pass_gate = 67927L)    # Step B, job 5353497
EPI_HTAN <- c("Tumor", "Luminal mature", "Luminal progenitor", "Basal progenitor")   # stepC2_functions.R
EPI_WU   <- c("Cancer Epithelial", "Normal Epithelial")

cat("R      :", R.version.string, "\n")
cat("ArchR  :", as.character(packageVersion("ArchR")), "\n")
cat("dry run:", DRY, "\n\n")
stopifnot(file.exists(file.path(OUT, "STEPC2_DONE")))
if (!DRY && file.exists(DONE)) stop("STEPD1_DONE exists; Step D1 already finished")
setwd(OUT)

ps <- readRDS(file.path(OUT, "discovery_peakset_627812.rds"))
PEAK_KEYS <- paste0(seqnames(ps), ":", start(ps), "-", end(ps))
stopifnot(length(PEAK_KEYS) == 627812L, !anyDuplicated(PEAK_KEYS))

write_groups <- function(cnt, groups, name) {
  # Align by name: base sort() follows the locale and data.table order() does not (dry run 5358931).
  groups <- groups[match(colnames(cnt), groups$group)]
  stopifnot(identical(colnames(cnt), groups$group), identical(rownames(cnt), PEAK_KEYS))
  groups$reads_in_regions <- Matrix::colSums(cnt)
  save_part(cnt, file.path(D1, paste0("stepD1_", name, "_counts.rds")))
  fwrite(groups, file.path(D1, paste0("stepD1_", name, "_groups.csv")))
  cat(name, ":", ncol(cnt), "groups,", sum(groups$nuclei), "nuclei,",
      format(sum(groups$reads_in_regions), big.mark = ","), "reads in regions\n")
}
dry_cut <- function(tab, smp) if (DRY) tab[sub("#.*$", "", cellName) %in% head(sort(unique(smp)), 2)] else tab

# ---- 1. Holdout, main set: donor x authors' label ---------------------------------------------------
t0 <- Sys.time()
proj <- loadArchRProject(file.path(OUT, SETS[["authors_gate"]]), showLogo = FALSE)
stopifnot(nCells(proj) == N_AFTER[["authors_gate"]])
tab <- fread(file.path(C2, "stepC2_cells_authors_gate.csv.gz"))
stopifnot(nrow(tab) == 50514L, !anyNA(tab$AuthorLabel), all(tab$cellName %in% getCellNames(proj)))
tab <- dry_cut(tab, tab$Sample)
tab[, group := paste(Donor, AuthorLabel, sep = "|")]
cnt <- group_counts(proj, tab$cellName, tab$group, PEAK_KEYS)
g <- tab[, .(Donor = Donor[1], Subtype = Subtype[1], AuthorLabel = AuthorLabel[1], nuclei = .N), by = group][order(group)]
write_groups(cnt, g, "holdout_authors_gate_donor_label")
rm(cnt, proj); invisible(gc())
cat("holdout main set:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n\n")

# ---- 2. Holdout, sensitivity set: donor, epithelial by both references ------------------------------
t0 <- Sys.time()
proj <- loadArchRProject(file.path(OUT, SETS[["first_pass_gate"]]), showLogo = FALSE)
stopifnot(nCells(proj) == N_AFTER[["first_pass_gate"]])
tab <- fread(file.path(C2, "stepC2_cells_first_pass_gate.csv.gz"))
stopifnot(nrow(tab) == 67927L)
tab <- tab[predGroup_HTAN %in% EPI_HTAN & predGroup_WuMaj %in% EPI_WU]
if (!DRY) stopifnot(nrow(tab) == 35316L)                        # C2 sensitivity set, Table SM43
tab <- dry_cut(tab, tab$Sample)
tab[, group := paste(Donor, "Epithelial", sep = "|")]
cnt <- group_counts(proj, tab$cellName, tab$group, PEAK_KEYS)
g <- tab[, .(Donor = Donor[1], Subtype = Subtype[1], nuclei = .N), by = group][order(group)]
write_groups(cnt, g, "holdout_first_pass_gate_donor_epithelial")
rm(cnt, proj); invisible(gc())
cat("holdout sensitivity set:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n\n")

# ---- 3. Discovery: sample x celltype_v3 ------------------------------------------------------------
t0 <- Sys.time()
disc <- loadArchRProject(DISC, showLogo = FALSE)
cd <- getCellColData(disc, c("Sample", "celltype_v3"))
tab <- data.table(cellName = rownames(cd), Sample = cd$Sample, celltype_v3 = cd$celltype_v3)
stopifnot(nrow(tab) == 511503L, !anyNA(tab$celltype_v3), length(unique(tab$celltype_v3)) == 23L,
          length(unique(tab$Sample)) == 87L)
tab <- dry_cut(tab, tab$Sample)
tab[, group := paste(Sample, celltype_v3, sep = "|")]
cnt <- group_counts(disc, tab$cellName, tab$group, PEAK_KEYS)
g <- tab[, .(Sample = Sample[1], celltype_v3 = celltype_v3[1], nuclei = .N), by = group][order(group)]
write_groups(cnt, g, "discovery_sample_celltype_v3")
rm(cnt); invisible(gc())
cat("discovery:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n\n")

if (!DRY) writeLines(format(Sys.time()), DONE)
cat("DONE_MARKER\n")
