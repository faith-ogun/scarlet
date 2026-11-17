# =============================================================================. Part of the SCARLET analysis code (13_germline_risk).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(GenomicRanges)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)

ROOT  <- "/path/to/project/scarlet"
DATA  <- file.path(ROOT, "analysis/layer5_gwas/data")
OUTD  <- file.path(ROOT, "analysis/layer5_gwas/outputs/rebuild_v627812")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
NPERM <- 10000L
MINSET <- 100L

proj <- loadArchRProject(file.path(ROOT, "build/SCARLET_Atlas_full"), showLogo = FALSE)
ps <- getPeakSet(proj); np <- length(ps)
stopifnot(np == 627812)
cat("peakset:", format(np, big.mark=","), "\n")
pkey <- paste0(as.character(seqnames(ps)), ":", start(ps), "-", end(ps))

# ---- variant sets, unchanged from the released run so numbers stay comparable ----
vs <- c(fachal_overall = "fachal_overall.bed", fachal_ERpos = "fachal_ERpos.bed",
        fachal_ERneg = "fachal_ERneg.bed", gwascat_overall = "gwas_breast_overall.bed",
        gwascat_ERpos = "gwas_breast_ERpos.bed", gwascat_ERneg = "gwas_breast_ERneg.bed")
hit <- list(); nvar <- list()
for (tr in names(vs)) {
  f <- file.path(DATA, vs[[tr]]); if (!file.exists(f)) { cat("MISSING:", f, "\n"); next }
  v <- fread(f, header = FALSE, col.names = c("chr","start","end","name"))
  hit[[tr]] <- overlapsAny(ps, GRanges(v$chr, IRanges(v$start + 1L, v$end)))
  nvar[[tr]] <- nrow(v)
  cat(sprintf("  %-16s %6d variants, %5d peaks hit\n", tr, nrow(v), sum(hit[[tr]])))
}
stopifnot(length(hit) > 0)

# ---- foregrounds from the consolidated table ----
tab <- fread(file.path(ROOT, "analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"),
             select = c("layer","group","direction","seqnames","start","end"))
tab[, key := paste0(seqnames, ":", start, "-", end)]
tab[, idx := match(key, pkey)]
matchrate <- mean(!is.na(tab$idx))
cat(sprintf("\nconsolidated table: %s rows, %s matched into the peak set (%.2f%%)\n",
    format(nrow(tab), big.mark=","), format(sum(!is.na(tab$idx)), big.mark=","), 100*matchrate))
# GUARD, added after a first attempt read the CLUSTER copy of this table, which was still the
# 5 July build at 423,216 rows on superseded peak sets. It matched 32.68% and would have run
# Happily to completion on the wrong input. Both checks are cheap and neither is optional.
if (nrow(tab) < 450000)
  stop(sprintf("consolidated table has %s rows, expected about 458,714. This is the superseded build; scp the current one to the cluster.", format(nrow(tab), big.mark=",")))
if (matchrate < 0.95)
  stop(sprintf("only %.1f%% of table rows match the released peak set. A current table matches essentially all of them, so this one was built on a different universe.", 100*matchrate))
cat("  guards passed: the table is current and matches the released peak set\n")
tab <- tab[!is.na(idx)]
tab[, setid := paste(layer, group, direction, sep = " | ")]
sets <- split(unique(tab, by = c("setid","idx"))$idx, unique(tab, by = c("setid","idx"))$setid)
sets <- sets[lengths(sets) >= MINSET]
cat(sprintf("foreground sets with at least %d regions: %d\n", MINSET, length(sets)))

# ---- BREADTH: how many sets each peak appears in. The A5 control rests on this. ----
breadth <- integer(np)
bt <- table(unique(tab, by = c("setid","idx"))$idx)
breadth[as.integer(names(bt))] <- as.integer(bt)
cat(sprintf("breadth: %d peaks in >=1 set, median %d, max %d\n",
            sum(breadth > 0), median(breadth[breadth > 0]), max(breadth)))
# Strata for matching. Peaks in no set are still legitimate background, so stratum 0 is kept.
bstrat <- cut(breadth, breaks = c(-1, 0, 1, 2, 4, 8, 16, Inf),
              labels = c("0","1","2","3-4","5-8","9-16","17+"))
byStrat <- split(seq_len(np), bstrat)
cat("breadth strata sizes:", paste(sprintf("%s=%s", names(byStrat),
    format(lengths(byStrat), big.mark=",")), collapse = ", "), "\n")

emp_p <- function(obs, null) (1 + sum(null >= obs)) / (length(null) + 1)

draw_uniform  <- function(n) sample.int(np, n, replace = TRUE)
draw_breadth  <- function(idx) {                      # match the foreground stratum by stratum
  s <- table(bstrat[idx])
  unlist(lapply(names(s)[s > 0], function(k)
    if (length(byStrat[[k]])) sample(byStrat[[k]], s[[k]], replace = TRUE) else integer(0)))
}

cat("\n---- enrichment, ", NPERM, " draws per test, three nulls ----\n", sep = "")
res <- list()
for (lab in names(sets)) {
  idx <- sets[[lab]]
  for (tr in names(hit)) {
    obs <- sum(hit[[tr]][idx])
    nU <- replicate(NPERM, sum(hit[[tr]][draw_uniform(length(idx))]))
    nB <- replicate(NPERM, sum(hit[[tr]][draw_breadth(idx)]))
    res[[paste(lab, tr)]] <- data.table(
      set = lab, trait = tr, n_regions = length(idx), n_variants = nvar[[tr]], observed = obs,
      null_uniform = mean(nU), fold_uniform = obs/max(mean(nU), 1e-9), p_uniform = emp_p(obs, nU),
      null_breadth = mean(nB), fold_breadth = obs/max(mean(nB), 1e-9), p_breadth = emp_p(obs, nB))
  }
  cat(".", sep = ""); flush.console()
}
out <- rbindlist(res)
out[, padj_uniform := p.adjust(p_uniform, "BH"), by = trait]
out[, padj_breadth := p.adjust(p_breadth, "BH"), by = trait]
fwrite(out, file.path(OUTD, "layer5_enrichment_v627812.csv"))
cat(sprintf("\n\n%d tests written\n", nrow(out)))

cat("\n---- CONTROL 2: shuffled-label null, set sizes preserved ----\n")
allidx <- unique(unlist(sets))
shuf <- list()
for (r in 1:100) {
  perm <- sample(allidx)
  pos <- 1L
  for (lab in names(sets)) {
    n <- length(sets[[lab]]); take <- perm[pos:min(pos+n-1L, length(perm))]; pos <- pos + n
    if (pos > length(perm)) break
    for (tr in names(hit)) shuf[[length(shuf)+1L]] <-
      data.table(rep = r, set = lab, trait = tr, observed = sum(hit[[tr]][take]), n = n)
  }
}
sh <- rbindlist(shuf)
shs <- sh[, .(shuffled_mean = mean(observed), shuffled_q95 = quantile(observed, .95)), by = .(set, trait)]
out2 <- merge(out, shs, by = c("set","trait"), all.x = TRUE)
out2[, exceeds_shuffled := observed > shuffled_q95]
fwrite(out2, file.path(OUTD, "layer5_enrichment_with_controls_v627812.csv"))

cat("\n---- the endothelial rows A5 exists to settle ----\n")
e <- out2[grepl("Endothelial", set)]
if (nrow(e)) {
  for (i in seq_len(nrow(e))) cat(sprintf("  %-44s %-16s obs %3d | uniform %5.2fx p %.4g | BREADTH %5.2fx p %.4g | shuffled q95 %5.1f %s\n",
      substr(e$set[i],1,44), e$trait[i], e$observed[i], e$fold_uniform[i], e$p_uniform[i],
      e$fold_breadth[i], e$p_breadth[i], e$shuffled_q95[i],
      if (isTRUE(e$exceeds_shuffled[i])) "" else "<- does NOT beat the shuffled null"))
} else cat("  no endothelial set reached the size floor\n")

cat("\n---- how many hits survive each control ----\n")
for (tr in names(hit)) {
  a <- out2[trait == tr & padj_uniform <= 0.05]
  b <- out2[trait == tr & padj_uniform <= 0.05 & padj_breadth <= 0.05]
  c_ <- out2[trait == tr & padj_uniform <= 0.05 & padj_breadth <= 0.05 & exceeds_shuffled == TRUE]
  cat(sprintf("  %-16s uniform %3d -> breadth-matched %3d -> also beats shuffled %3d\n",
              tr, nrow(a), nrow(b), nrow(c_)))
}
cat("\nDONE_L5REBUILD\n")
