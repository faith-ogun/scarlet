# Regenerate the Figure 2B and 2C inputs from the RELEASED five-level subtype markers. Part of the SCARLET analysis code (06_benchmarks).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(SummarizedExperiment)})
set.seed(1)
ROOT <- "/path/to/project/scarlet"
IN   <- file.path(ROOT, "analysis/layer1_accessibility/outputs/Layer1a_epithelial_v627812",
                  "markersPeaks_Subtype_epithelial_v627812.rds")
OUT  <- file.path(ROOT, "analysis/layer1_accessibility/outputs")
SUBS <- c("Basal","HER2","Luminal","Luminal_TamR")
TOPN <- 150L

m <- readRDS(IN)
cat("marker object:", paste(dim(m), collapse=" x "), "\n")
cat("groups:", paste(colnames(m), collapse=", "), "\n")
stopifnot(nrow(m) == 627812)
cat("peak-set guard passed: 627,812\n\n")

l2  <- assays(m)[["Log2FC"]]
fdr <- assays(m)[["FDR"]]
rd  <- rowData(m)
pk  <- sprintf("%s:%d-%d", rd$seqnames, rd$start, rd$end)

have <- intersect(SUBS, colnames(m))
if (length(have) < length(SUBS))
  cat("NOTE: only", paste(have, collapse=", "), "present; Luminal-HER2 rests on 59 nuclei and is descriptive only\n\n")

# ---- 2C: one volcano per subtype, peak / Log2FC / FDR ----
for (s in have) {
  d <- data.table(peak = pk, Log2FC = l2[, s], FDR = fdr[, s])
  f <- file.path(OUT, sprintf("volcano_Subtype_%s.csv", gsub("_", "", s)))
  fwrite(d, f)
  cat(sprintf("  %-34s %s peaks, %s at FDR<=0.05 & |L2FC|>=1\n", basename(f),
      format(nrow(d), big.mark=","),
      format(sum(d$FDR <= 0.05 & abs(d$Log2FC) >= 1, na.rm=TRUE), big.mark=",")))
}

# ---- 2B: the top TOPN subtype-restricted peaks per subtype, with all four Log2FCs ----
# "Restricted" means highest in its own subtype AND that subtype is its argmax, so the blocks
# Are genuinely private rather than merely strong.
cat("\nblock-diagonal selection\n")
M <- as.matrix(l2[, have, drop = FALSE])
best <- max.col(M, ties.method = "first")
rows <- list()
for (i in seq_along(have)) {
  s   <- have[i]
  cand <- which(best == i & fdr[, s] <= 0.05 & M[, i] >= 1)
  cand <- cand[order(-M[cand, i])][seq_len(min(TOPN, length(cand)))]
  cat(sprintf("  %-14s %d candidates, taking %d\n", s, sum(best == i & fdr[, s] <= 0.05 & M[, i] >= 1), length(cand)))
  if (!length(cand)) next
  d <- data.table(peak = pk[cand], block = s)
  for (s2 in have) d[[s2]] <- M[cand, s2]
  rows[[s]] <- d
}
bd <- rbindlist(rows, fill = TRUE)
fwrite(bd, file.path(OUT, "blockdiag_Subtype.csv"))
cat(sprintf("\nwrote blockdiag_Subtype.csv, %d rows (July version had 600)\n", nrow(bd)))
cat("DONE_FIG2IN\n")
