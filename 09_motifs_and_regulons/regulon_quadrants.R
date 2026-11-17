# The regulon quadrant table: every TF-peak-gene edge, classified by BOTH the direction the. Part of the SCARLET analysis code (09_motifs_and_regulons).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(SummarizedExperiment); library(Matrix)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
ROOT <- "/path/to/project/scarlet"
OUT  <- file.path(ROOT, "analysis/layer2_motifs/outputs/regulon_quadrants")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

COR <- 0.45      # released magnitude threshold, applied to |r| so both signs are kept
FDR <- 1e-4      # released
VARQ <- 0.25     # the getPeak2GeneLinks variance filter, which is why 74,885 becomes 67,301

proj <- loadArchRProject(file.path(ROOT, "build/SCARLET_Atlas_full"), showLogo = FALSE)
ps <- getPeakSet(proj); np <- length(ps)
stopifnot(np == 627812, nCells(proj) == 511503)
cat(sprintf("guards passed: %s peaks, %s cells\n", format(np, big.mark=","), format(nCells(proj), big.mark=",")))
pkey <- paste0(as.character(seqnames(ps)), ":", start(ps), "-", end(ps))

# ---- 1. every stored link, both signs, at the released thresholds ----
p2g <- metadata(proj@peakSet)$Peak2GeneLinks
stopifnot(!is.null(p2g))
cat(sprintf("stored links: %s, correlation %.4f to %.4f\n", format(nrow(p2g), big.mark=","),
            min(p2g$Correlation, na.rm=TRUE), max(p2g$Correlation, na.rm=TRUE)))
keep <- !is.na(p2g$Correlation) & abs(p2g$Correlation) >= COR & p2g$FDR <= FDR &
        p2g$VarQATAC > VARQ & p2g$VarQRNA > VARQ
lk <- data.table(idxATAC = p2g$idxATAC[keep], idxRNA = p2g$idxRNA[keep],
                 Correlation = p2g$Correlation[keep], FDR = p2g$FDR[keep])
cat(sprintf("at released thresholds: %s links, %s positive and %s negative\n",
            format(nrow(lk), big.mark=","), format(sum(lk$Correlation > 0), big.mark=","),
            format(sum(lk$Correlation < 0), big.mark=",")))
# The positive side must reproduce the released 67,301 exactly, or the thresholds are not the
# Released ones and nothing below can be compared with the published regulons.
if (sum(lk$Correlation > 0) != 67301L)
  stop(sprintf("positive links are %d, not the released 67,301. Thresholds do not match.",
               sum(lk$Correlation > 0)))
cat("  guard passed: the positive side reproduces the released 67,301\n")

# gene names for idxRNA
gsm <- metadata(p2g)$geneSet
lk[, gene := if (!is.null(gsm)) as.character(mcols(gsm)$name)[idxRNA] else as.character(idxRNA)]
lk[, peak := pkey[idxATAC]]

# ---- 2. DAR direction per peak per subtype, from the consolidated table ----
tab <- fread(file.path(ROOT, "analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"),
             select = c("layer","group","direction","seqnames","start","end","Log2FC","FDR"))
tab <- tab[layer == "Layer1a"]                         # the four-level epithelial subtype family
tab[, peak := paste0(seqnames, ":", start, "-", end)]
cat(sprintf("subtype DARs: %s rows over %s groups (%s)\n", format(nrow(tab), big.mark=","),
            length(unique(tab$group)), paste(sort(unique(tab$group)), collapse=", ")))
stopifnot(nrow(tab) == 67015L)
cat("  guard passed: 67,015 subtype DARs\n")

# ---- 3. which peaks carry which TF motif ----
mm <- getMatches(proj, "Motif")
cat(sprintf("motif matches: %d peaks x %d motifs\n", nrow(mm), ncol(mm)))
stopifnot(nrow(mm) == np)
# the 36 regulon TFs, taken from the released edge table so the comparison is like for like
ed <- fread(file.path(ROOT, "writing/figures/regulon_network/data/Layer2x3_TF_gene_edges_subtypeDAR_5level.csv"))
TFS <- sort(unique(ed$TF))
cat(sprintf("regulon TFs: %d\n", length(TFS)))
mnames <- colnames(mm)
tf_col <- sapply(TFS, function(t) {
  hit <- grep(paste0("^", t, "_"), mnames)
  if (!length(hit)) hit <- grep(paste0("^", t, "$"), mnames)
  if (!length(hit)) NA_integer_ else hit[1]
})
miss <- TFS[is.na(tf_col)]
if (length(miss)) cat("  no motif column for:", paste(miss, collapse=", "), "\n")
TFS <- TFS[!is.na(tf_col)]; tf_col <- tf_col[!is.na(tf_col)]
cat(sprintf("  matched to a motif column: %d\n", length(TFS)))

# ---- 4. the join ----
setkey(lk, idxATAC)
res <- list()
for (i in seq_along(TFS)) {
  tf <- TFS[i]
  pk_idx <- which(as.matrix(assay(mm[, tf_col[i]]))[, 1])
  lkt <- lk[idxATAC %in% pk_idx]
  if (!nrow(lkt)) next
  m <- merge(tab, lkt, by = "peak", allow.cartesian = TRUE)
  if (!nrow(m)) next
  m[, TF := tf]
  res[[length(res) + 1L]] <- m[, .(subtype = group, TF, peak, gene, Log2FC, DAR_FDR = FDR.x,
                                   Correlation, link_FDR = FDR.y, direction)]
  cat(".", sep = ""); flush.console()
}
q <- rbindlist(res)
q[, quadrant := fifelse(direction == "opened" & Correlation > 0, "Q1 activation",
                 fifelse(direction == "opened" & Correlation < 0, "Q2 repression",
                  fifelse(direction == "closed" & Correlation < 0, "Q3 de-repression",
                                                                   "Q4 lost activation")))]
fwrite(q, file.path(OUT, "regulon_quadrant_edges.csv"))
cat(sprintf("\n\nquadrant table: %s edges over %d TFs, %d subtypes, %s peaks, %s genes\n",
            format(nrow(q), big.mark=","), length(unique(q$TF)), length(unique(q$subtype)),
            format(length(unique(q$peak)), big.mark=","), format(length(unique(q$gene)), big.mark=",")))

cat("\n=============== the four quadrants ===============\n")
s <- q[, .(edges = .N, peaks = uniqueN(peak), genes = uniqueN(gene), TFs = uniqueN(TF),
           median_r = round(median(Correlation), 3), median_l2fc = round(median(Log2FC), 3)),
       by = quadrant][order(quadrant)]
print(s)
fwrite(s, file.path(OUT, "regulon_quadrant_summary.csv"))

cat("\n--- by subtype ---\n")
print(dcast(q[, .N, by = .(subtype, quadrant)], subtype ~ quadrant, value.var = "N", fill = 0))
cat("\n--- the ten TFs with the most repressive (Q2) edges ---\n")
print(q[quadrant == "Q2 repression", .N, by = TF][order(-N)][1:min(10, .N)])
fwrite(dcast(q[, .N, by = .(TF, subtype, quadrant)], TF + subtype ~ quadrant,
             value.var = "N", fill = 0), file.path(OUT, "regulon_quadrant_by_TF.csv"))

cat("\nDONE_REGULON_QUADRANTS\n")
