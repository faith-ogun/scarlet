# Section 5, THE CLAIM: do malignant cells re-open the luminal-progenitor programme?. Part of the SCARLET analysis code (05_peaks_and_differential_accessibility).
# Paths and the Slurm account are placeholders; see the repository README.

.libPaths('/path/to/project/R_libs')
suppressMessages({ library(ArchR); library(data.table) })
addArchRThreads(threads = 16); addArchRGenome("hg38"); set.seed(1)

ROOT  <- "/path/to/project/scarlet"
ATLAS <- file.path(ROOT, "build/SCARLET_Atlas_full")
S3    <- file.path(ROOT, "analysis/layer1_accessibility/outputs/s3_hierarchy/s3_per_nucleus_scores.csv")
OUT   <- file.path(ROOT, "analysis/reactivation/outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ts <- function(m) cat("[", format(Sys.time(), "%H:%M:%S"), "]", m, "\n")

# ---- preflight. Everything cheap that can fail is checked BEFORE the expensive call. ----
# Jobs 5212961 and 5213132 both died after minutes of setup on things checkable in one line.
if (!file.exists(S3)) stop("section 3 per-nucleus scores not found at ", S3)
if (!dir.exists(ATLAS)) stop("atlas not found at ", ATLAS)

ts("Loading the saved ArchR project")
proj <- loadArchRProject(ATLAS, showLogo = FALSE)
np <- length(getPeakSet(proj)); nc <- nCells(proj)
ts(sprintf("peakSet %s peaks, %s cells", format(np, big.mark=","), format(nc, big.mark=",")))
if (np != 627812) stop(sprintf("Expected 627,812 peaks, got %d. Refusing to run.", np))
if (nc != 511503) stop(sprintf("Expected 511,503 cells, got %d. Refusing to run.", nc))
cd <- getCellColData(proj)
if (!"celltype_v3" %in% colnames(cd)) stop("celltype_v3 not attached. Refusing to use the v2 map.")

# ---- attach the section 3 state call to the NEM nuclei ----
s3 <- fread(S3)
ts(sprintf("section 3 table: %s nuclei", format(nrow(s3), big.mark=",")))
nem <- s3[label == "Normal_Epithelium_Mixed"]
ts(sprintf("NEM nuclei in the section 3 table: %s", format(nrow(nem), big.mark=",")))
print(nem[, .N, by = state][order(-N)])

allc <- rownames(cd)
nem <- nem[cell %in% allc]
ts(sprintf("NEM nuclei present in the project: %s", format(nrow(nem), big.mark=",")))
if (nrow(nem) < 20000) stop("too few NEM nuclei matched the project; refusing to run")

grp <- setNames(paste0("NEM_", nem$state), nem$cell)
proj$s5grp <- unname(grp[allc])              # NA everywhere else
cat("\ns5grp:\n"); print(table(proj$s5grp, useNA = "ifany"))

# Guard the disjointness claim rather than asserting it in prose only
overlap <- sum(!is.na(proj$s5grp) & cd$celltype_v3 %in% c("Luminal", "Normal_Myoepithelial"))
cat(sprintf("\nNEM nuclei also labelled Luminal or Normal_Myoepithelial: %d\n", overlap))
if (overlap != 0) stop("the programme cells are NOT disjoint from the Layer 4b contrasts; stopping")
cat("Disjoint from both Layer 4b contrasts, as required.\n")

p_nem <- proj[!is.na(proj$s5grp), ]
ts(sprintf("subset to %s NEM nuclei", format(nCells(p_nem), big.mark=",")))

# ---- the two programme contrasts ----
CONTRASTS <- list(
  progenitor_vs_mature = c(use = "NEM_luminal_progenitor", bgd = "NEM_mature_luminal"),
  basal_vs_mature      = c(use = "NEM_basal_myoepithelial", bgd = "NEM_mature_luminal"))

for (nm in names(CONTRASTS)) {
  cc <- CONTRASTS[[nm]]
  ts(sprintf("contrast %s: %s vs %s", nm, cc[["use"]], cc[["bgd"]]))
  m <- getMarkerFeatures(ArchRProj = p_nem, useMatrix = "PeakMatrix", groupBy = "s5grp",
                         useGroups = cc[["use"]], bgdGroups = cc[["bgd"]],
                         bias = c("TSSEnrichment", "log10(nFrags)"),
                         testMethod = "wilcoxon", threads = 16)
  saveRDS(m, file.path(OUT, sprintf("s5_%s_v627812.rds", nm)))

  rd <- SummarizedExperiment::rowData(m)
  d <- data.table(seqnames = as.character(rd$seqnames), idx = rd$idx,
                  start = rd$start, end = rd$end,
                  Log2FC = as.numeric(SummarizedExperiment::assay(m, "Log2FC")[, 1]),
                  FDR    = as.numeric(SummarizedExperiment::assay(m, "FDR")[, 1]),
                  MeanDiff = as.numeric(SummarizedExperiment::assay(m, "MeanDiff")[, 1]))
  fwrite(d, file.path(OUT, sprintf("s5_%s_allpeaks.csv", nm)))
  # report the Layer 4b cut here purely so the log is readable; the test applies it itself
  up <- d[!is.na(FDR) & !is.na(Log2FC) & FDR <= 0.05 & Log2FC >=  1]
  dn <- d[!is.na(FDR) & !is.na(Log2FC) & FDR <= 0.05 & Log2FC <= -1]
  ts(sprintf("  at FDR<=0.05 and |Log2FC|>=1: %s up, %s down",
             format(nrow(up), big.mark=","), format(nrow(dn), big.mark=",")))
}

# ---- measured accessibility breadth across all 23 celltype_v3 groups ----
ts("getGroupSE over celltype_v3 for MEASURED accessibility breadth")
se <- getGroupSE(ArchRProj = proj, useMatrix = "PeakMatrix", groupBy = "celltype_v3",
                 divideN = TRUE, scaleTo = 10000)
M <- SummarizedExperiment::assay(se)
ts(sprintf("group matrix: %d peaks x %d groups", nrow(M), ncol(M)))
# each group scaled to its own total, then a peak is OPEN in a group when it clears that
# group's own median peak. Self-calibrating, so no absolute cut has to be defended.
Mn <- sweep(M, 2, pmax(colSums(M), 1), "/")
med <- apply(Mn, 2, median)
openmat <- sweep(Mn, 2, med, ">")
rd <- SummarizedExperiment::rowData(se)
bd <- data.table(seqnames = as.character(rd$seqnames), idx = rd$idx,
                 start = rd$start, end = rd$end,
                 breadth = as.integer(rowSums(openmat)),
                 mean_acc = as.numeric(rowMeans(Mn)))
fwrite(bd, file.path(OUT, "s5_peak_breadth_measured.csv"))
ts(sprintf("breadth: median %d, mean %.2f, max %d over %d groups",
           median(bd$breadth), mean(bd$breadth), max(bd$breadth), ncol(M)))
print(table(cut(bd$breadth, c(-1,0,1,2,4,8,16,Inf),
                labels = c("0","1","2","3-4","5-8","9-16","17+"))))

ts("done")
