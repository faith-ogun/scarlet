# =============================================================================. Part of the SCARLET analysis code (12_peak_to_gene_and_contact).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths('/path/to/project/R_libs')
suppressMessages(library(ArchR)); addArchRGenome("hg38")
set.seed(1)
addArchRThreads(threads = 16)

# PREFLIGHT. Load every fragile dependency up front. ArchR reaches TFBSTools through S4
# Dispatch inside getMarkerFeatures and the ArchRProject save path, so a missing libgsl
# surfaces at the END of an expensive call. A broken environment must cost seconds.
cat("preflight: loading dependencies\n"); flush.console()
for (pkg in c("ArchR","data.table","TFBSTools","DirichletMultinomial","SummarizedExperiment","Matrix")) {
  ok <- suppressMessages(requireNamespace(pkg, quietly = TRUE))
  cat(sprintf("  %-22s %s\n", pkg, if (ok) "ok" else "FAILED")); flush.console()
  if (!ok) stop(sprintf("preflight failed on '%s'. Fix the environment before burning compute.", pkg))
}
cat("preflight: all dependencies loaded\n"); flush.console()


CT   <- Sys.getenv("CELLTYPE", unset = "Luminal")
ROOT <- "/path/to/project/scarlet"
OUT  <- file.path(ROOT, "analysis/layer3_peak2gene/outputs/a8_circularity")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
cat("================ A8, cell type:", CT, "================\n")

proj <- loadArchRProject(file.path(ROOT, "build/SCARLET_Atlas_full"), showLogo = FALSE)
stopifnot(length(proj@peakSet) == 627812)
stopifnot(nCells(proj) == 511503)
cat(sprintf("guards passed: %s peaks, %s cells\n",
            format(length(proj@peakSet), big.mark=","), format(nCells(proj), big.mark=",")))

mats <- getAvailableMatrices(proj)
cat("available matrices:", paste(mats, collapse=", "), "\n")
if (!"GeneIntegrationMatrix" %in% mats)
  stop("GeneIntegrationMatrix absent. The released links used it; a GeneScoreMatrix substitute would not be like for like.")

# ---- the released links, as the baseline ------------------------------------
p2g_all <- metadata(proj@peakSet)$Peak2GeneLinks
keepAll <- which(p2g_all$FDR <= 1e-4 & p2g_all$VarQATAC > 0.25 & p2g_all$VarQRNA > 0.25 &
                 p2g_all$Correlation >= 0.45)
cat(sprintf("\nreleased positive links (same filter as getPeak2GeneLinks): %s\n",
            format(length(keepAll), big.mark=",")))
if (length(keepAll) != 67301)
  cat(sprintf("  NOTE: expected 67,301, got %s. Check before interpreting.\n",
              format(length(keepAll), big.mark=",")))

# ---- subset to one cell type and recompute ----------------------------------
cells <- getCellNames(proj)[which(getCellColData(proj)$celltype_v3 == CT)]
cat(sprintf("\n%s: %s nuclei\n", CT, format(length(cells), big.mark=",")))
if (length(cells) < 5000) stop("too few nuclei for 500 knn aggregates of 100")

sub <- subsetArchRProject(proj, cells = cells, outputDirectory = file.path(OUT, paste0("sub_", CT)),
                          dropCells = FALSE, force = TRUE, threads = 16)
cat("subset built\n")

# Same call as the released run. Nothing is tuned: a difference in r must come from
# removing cell-type identity, not from a different parameterisation.
sub <- addPeak2GeneLinks(sub, reducedDims = "Harmony", useMatrix = "GeneIntegrationMatrix")
p2g_ct <- metadata(sub@peakSet)$Peak2GeneLinks
cat(sprintf("within-%s links computed: %s rows\n", CT, format(nrow(p2g_ct), big.mark=",")))

# ---- compare THE SAME pairs -------------------------------------------------
# idxATAC and idxRNA index the same peak set and gene set in both runs, so a pair
# is comparable by its (idxATAC, idxRNA) key. Comparing two independently
# thresholded link sets would confound a change in r with a change in power.
key <- function(d) paste(d$idxATAC, d$idxRNA, sep = "_")
rel <- data.frame(key = key(p2g_all[keepAll, ]), r_all = p2g_all$Correlation[keepAll])
ct  <- data.frame(key = key(p2g_ct), r_ct = p2g_ct$Correlation, fdr_ct = p2g_ct$FDR)
m   <- merge(rel, ct, by = "key")
cat(sprintf("\nreleased links recoverable in the within-%s run: %s of %s (%.1f%%)\n",
            CT, format(nrow(m), big.mark=","), format(nrow(rel), big.mark=","),
            100*nrow(m)/nrow(rel)))
cat("  (a pair can be absent because maxDist aggregates differ, not only because it weakened)\n")

# NaN in r_ct is not a nuisance to drop: it means the peak or the gene has ZERO variance
# within this cell type, so the correlation is undefined. That is the strongest possible form
# of "the across-cell correlation was identity", and it must be counted, not silently removed.
# Luminal produced none; the smaller cell types do, which is why the first run of those died.
nNaN <- sum(!is.finite(m$r_ct))
cat(sprintf("\n  pairs with UNDEFINED r within %s: %s (%.1f%%) - zero variance in peak or gene\n",
            CT, format(nNaN, big.mark=","), 100*nNaN/nrow(m)))
m$r_ct_zeroed <- ifelse(is.finite(m$r_ct), m$r_ct, 0)   # undefined treated as no association
m_def <- m[is.finite(m$r_ct), ]
cat(sprintf("  the distribution below is over the %s pairs with a DEFINED r; the zero-filled\n",
            format(nrow(m_def), big.mark=",")))
cat("  version is reported after it, because dropping undefined pairs flatters the result.\n")
cat(sprintf("\n---- r for the SAME %s pairs ----\n", format(nrow(m_def), big.mark=",")))
cat(sprintf("  across all cells : median %.3f   mean %.3f   IQR %.3f to %.3f\n",
    median(m_def$r_all), mean(m_def$r_all), quantile(m_def$r_all,.25), quantile(m_def$r_all,.75)))
cat(sprintf("  within %-10s: median %.3f   mean %.3f   IQR %.3f to %.3f\n", CT,
    median(m_def$r_ct), mean(m_def$r_ct), quantile(m_def$r_ct,.25), quantile(m_def$r_ct,.75)))
cat(sprintf("\n  median drop      : %+.3f  (%.1f%% of the across-cell median retained)\n",
    median(m_def$r_ct) - median(m_def$r_all), 100*median(m_def$r_ct)/median(m_def$r_all)))
cat(sprintf("  still >= 0.45    : %s (%.1f%%)\n",
    format(sum(m_def$r_ct >= 0.45), big.mark=","), 100*mean(m_def$r_ct >= 0.45)))
cat(sprintf("  fallen below 0   : %s (%.1f%%)\n",
    format(sum(m_def$r_ct < 0), big.mark=","), 100*mean(m_def$r_ct < 0)))
cat(sprintf("  paired Wilcoxon  : p = %.3g\n",
    suppressWarnings(wilcox.test(m_def$r_ct, m_def$r_all, paired = TRUE)$p.value)))

cat(sprintf("\n  with undefined r counted as 0 (the honest version): median %.3f, %.1f%% retained\n",
            median(m$r_ct_zeroed), 100*median(m$r_ct_zeroed)/median(m$r_all)))
write.csv(m, file.path(OUT, sprintf("a8_paired_r_%s.csv", CT)), row.names = FALSE)
write.csv(data.frame(
    celltype = CT, n_nuclei = length(cells),
    n_released = nrow(rel), n_recovered = nrow(m),
    median_r_all = median(m_def$r_all), median_r_ct = median(m_def$r_ct),
    frac_retained = median(m_def$r_ct)/median(m_def$r_all),
    frac_still_significant = mean(m_def$r_ct >= 0.45)),
  file.path(OUT, sprintf("a8_summary_%s.csv", CT)), row.names = FALSE)
cat("\nDONE_A8\n")
