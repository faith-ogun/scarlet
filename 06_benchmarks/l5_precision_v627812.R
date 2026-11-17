# =============================================================================. Part of the SCARLET analysis code (06_benchmarks).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(GenomicRanges)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)

ROOT   <- "/path/to/project/scarlet"
DATA   <- file.path(ROOT, "analysis/layer5_gwas/data")
OUTD   <- file.path(ROOT, "analysis/layer5_gwas/outputs/precision_v627812")
dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
MINSET <- 100L
NPERM  <- 20000L     # cross-check only; the reported p-values are exact
TOL    <- 1e-12      # truncated pmf must retain at least 1 - TOL of its mass

proj <- loadArchRProject(file.path(ROOT, "build/SCARLET_Atlas_full"), showLogo = FALSE)
ps <- getPeakSet(proj); np <- length(ps)
stopifnot(np == 627812)
cat("peakset:", format(np, big.mark = ","), "\n")
pkey <- paste0(as.character(seqnames(ps)), ":", start(ps), "-", end(ps))

# ---- variant sets: the six from the released run, plus the two that were missing ----
vs <- c(fachal_overall = "fachal_overall.bed", fachal_strong = "fachal_strong.bed",
        fachal_ERpos = "fachal_ERpos.bed", fachal_ERneg = "fachal_ERneg.bed",
        fachal_ERneutral = "fachal_ERneutral.bed",
        gwascat_overall = "gwas_breast_overall.bed", gwascat_ERpos = "gwas_breast_ERpos.bed",
        gwascat_ERneg = "gwas_breast_ERneg.bed")
hit <- list(); nvar <- list()
for (tr in names(vs)) {
  f <- file.path(DATA, vs[[tr]])
  if (!file.exists(f)) stop(sprintf("missing variant set %s at %s. Run build_fachal_extra_sets.py.", tr, f))
  v <- fread(f, header = FALSE, col.names = c("chr", "start", "end", "rsid"))
  gr <- GRanges(v$chr, IRanges(v$start + 1L, v$end))
  hit[[tr]]  <- countOverlaps(ps, gr) > 0
  nvar[[tr]] <- nrow(v)
  cat(sprintf("  %-17s %6d variants, %5d peaks hit\n", tr, nrow(v), sum(hit[[tr]])))
}

# ---- foregrounds from the consolidated table, with the same two guards as the rebuild ----
tab <- fread(file.path(ROOT, "analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"),
             select = c("layer", "group", "direction", "seqnames", "start", "end"))
tab[, key := paste0(seqnames, ":", start, "-", end)]
tab[, idx := match(key, pkey)]
matchrate <- mean(!is.na(tab$idx))
cat(sprintf("\nconsolidated table: %s rows, %s matched (%.2f%%)\n",
            format(nrow(tab), big.mark = ","), format(sum(!is.na(tab$idx)), big.mark = ","), 100 * matchrate))
if (nrow(tab) < 450000)
  stop(sprintf("consolidated table has %s rows, expected about 458,714. This is the superseded build.",
               format(nrow(tab), big.mark = ",")))
if (matchrate < 0.95)
  stop(sprintf("only %.1f%% of rows match the released peak set, so this table is a different universe.",
               100 * matchrate))
cat("  guards passed\n")
tab <- tab[!is.na(idx)]
tab[, setid := paste(layer, group, direction, sep = " | ")]
u <- unique(tab, by = c("setid", "idx"))
sets <- split(u$idx, u$setid)
sets <- sets[lengths(sets) >= MINSET]
cat(sprintf("foreground sets with at least %d regions: %d\n", MINSET, length(sets)))

# ---- breadth, and the strata both breadth nulls use ----
breadth <- integer(np)
bt <- table(u$idx); breadth[as.integer(names(bt))] <- as.integer(bt)
allidx <- which(breadth > 0)
cat(sprintf("breadth: %s peaks in >=1 set, median %d, max %d; set sizes sum to %s\n",
            format(length(allidx), big.mark = ","), median(breadth[breadth > 0]), max(breadth),
            format(sum(lengths(sets)), big.mark = ",")))
cat(sprintf("  the released shuffled null carved ONE permutation of %s into consecutive blocks\n",
            format(length(allidx), big.mark = ",")))
cat(sprintf("  totalling %s, so it ran out after %d of %d sets\n",
            format(sum(lengths(sets)), big.mark = ","),
            sum(cumsum(lengths(sets)[order(names(sets))]) + 1L <= length(allidx)), length(sets)))

bstrat  <- cut(breadth, breaks = c(-1, 0, 1, 2, 4, 8, 16, Inf),
               labels = c("0", "1", "2", "3-4", "5-8", "9-16", "17+"))
byStrat <- split(seq_len(np), bstrat)                 # background: every peak
byStratPool <- lapply(byStrat, function(i) i[breadth[i] > 0])   # pool: DAR peaks only
cat("strata (all peaks):", paste(sprintf("%s=%s", names(byStrat),
    format(lengths(byStrat), big.mark = ",")), collapse = ", "), "\n")

# ---- exact machinery -------------------------------------------------------------------------
# Direct convolution, never FFT: these pmfs are short because the hit rate is under 0.3%, and an
# FFT convolution loses the far upper tail to floating-point noise at exactly the magnitudes we
# Are trying to report.
conv2 <- function(a, b) {
  out <- numeric(length(a) + length(b) - 1L)
  nz <- which(a != 0)
  for (i in nz) out[i:(i + length(b) - 1L)] <- out[i:(i + length(b) - 1L)] + a[i] * b
  out
}
trunc_pmf <- function(d, lab) {          # drop negligible tail, then assert what was kept
  keep <- max(which(d > 1e-300)); d <- d[seq_len(keep)]
  if (sum(d) < 1 - TOL) stop(sprintf("truncated pmf for %s retains only %.15f of its mass", lab, sum(d)))
  d
}
pmf_binom <- function(n, p) {
  if (n == 0L || p <= 0) return(c(1))
  m <- min(n, qbinom(1 - 1e-18, n, p) + 50L)
  trunc_pmf(dbinom(0:m, n, p), sprintf("binom(%d,%.3g)", n, p))
}
pmf_hyper <- function(K, N, n) {         # K hits in a pool of N, draw n without replacement
  if (n == 0L || K == 0L) return(c(1))
  m <- min(n, K, qhyper(1 - 1e-18, K, N - K, n) + 50L)
  trunc_pmf(dhyper(0:m, K, N - K, n), sprintf("hyper(%d,%d,%d)", K, N, n))
}
tail_ge <- function(d, obs) if (obs > length(d) - 1L) 0 else sum(d[(obs + 1L):length(d)])
mean_pmf <- function(d) sum((seq_along(d) - 1L) * d)

# Each null returns its exact pmf for one foreground set and one trait.
null_pmfs <- function(idx, h) {
  s   <- table(bstrat[idx]); s <- s[s > 0]
  pmf <- list()
  pmf$uniform <- pmf_binom(length(idx), mean(h))
  pmf$breadth <- Reduce(conv2, lapply(names(s), function(k) pmf_binom(s[[k]], mean(h[byStrat[[k]]]))))
  pmf$breadth_nr <- Reduce(conv2, lapply(names(s), function(k)
    pmf_hyper(sum(h[byStrat[[k]]]), length(byStrat[[k]]), s[[k]])))
  pmf$shuffled <- pmf_hyper(sum(h[allidx]), length(allidx), length(idx))
  pmf$shuffled_breadth <- Reduce(conv2, lapply(names(s), function(k)
    pmf_hyper(sum(h[byStratPool[[k]]]), length(byStratPool[[k]]), s[[k]])))
  pmf
}

# ---- every set against every trait, under every null ------------------------------------------
NULLS <- c("uniform", "breadth", "breadth_nr", "shuffled", "shuffled_breadth")
cat("\n---- exact enrichment:", length(sets), "sets x", length(hit), "traits x", length(NULLS), "nulls ----\n")
res <- vector("list", length(sets) * length(hit)); z <- 0L
for (lab in names(sets)) {
  idx <- sets[[lab]]
  for (tr in names(hit)) {
    h <- hit[[tr]]; obs <- sum(h[idx]); pmf <- null_pmfs(idx, h)
    row <- data.table(set = lab, trait = tr, n_regions = length(idx),
                      n_variants = nvar[[tr]], observed = obs)
    for (nm in NULLS) {
      e <- mean_pmf(pmf[[nm]])
      set(row, j = paste0("exp_", nm),  value = e)
      set(row, j = paste0("fold_", nm), value = obs / max(e, 1e-9))
      set(row, j = paste0("p_", nm),    value = tail_ge(pmf[[nm]], obs))
    }
    z <- z + 1L; res[[z]] <- row
  }
  cat("."); flush.console()
}
out <- rbindlist(res)
for (nm in NULLS) out[, paste0("padj_", nm) := p.adjust(get(paste0("p_", nm)), "BH"), by = trait]
out[, survives_all := padj_uniform <= 0.05 & padj_breadth <= 0.05 & padj_breadth_nr <= 0.05 &
      padj_shuffled <= 0.05 & padj_shuffled_breadth <= 0.05]
setorder(out, padj_shuffled_breadth, padj_breadth)
fwrite(out, file.path(OUTD, "layer5_exact_v627812.csv"))
cat(sprintf("\n\n%d tests written, every set scored under every null\n", nrow(out)))

# ---- the funnel, now with no NA and no floor --------------------------------------------------
cat("\n---- how many rows survive each null, BH <= 0.05 within trait ----\n")
cat(sprintf("  %-17s %8s %8s %11s %9s %17s %9s\n", "trait", "uniform", "breadth",
            "breadth_nr", "shuffled", "shuffled_breadth", "all five"))
for (tr in names(hit)) {
  s <- out[trait == tr]
  cat(sprintf("  %-17s %8d %8d %11d %9d %17d %9d\n", tr,
              sum(s$padj_uniform <= 0.05), sum(s$padj_breadth <= 0.05),
              sum(s$padj_breadth_nr <= 0.05), sum(s$padj_shuffled <= 0.05),
              sum(s$padj_shuffled_breadth <= 0.05), sum(s$survives_all)))
}

cat("\n---- every row surviving all five nulls ----\n")
w <- out[survives_all == TRUE]
if (nrow(w)) {
  for (i in seq_len(nrow(w))) cat(sprintf("  %-46s %-17s obs %3d | breadth %5.2fx BH %.3g | strict %5.2fx BH %.3g\n",
      substr(w$set[i], 1, 46), w$trait[i], w$observed[i], w$fold_breadth[i], w$padj_breadth[i],
      w$fold_shuffled_breadth[i], w$padj_shuffled_breadth[i]))
} else cat("  none\n")

cat("\n---- the endothelial rows A5 exists to settle, now actually tested ----\n")
e <- out[grepl("Endothelial", set)][order(trait)]
for (i in seq_len(nrow(e))) cat(sprintf("  %-40s %-17s obs %3d | uniform %5.2fx p %.3g | breadth %5.2fx p %.3g | strict %5.2fx p %.3g\n",
    substr(e$set[i], 1, 40), e$trait[i], e$observed[i], e$fold_uniform[i], e$p_uniform[i],
    e$fold_breadth[i], e$p_breadth[i], e$fold_shuffled_breadth[i], e$p_shuffled_breadth[i]))

# ---- permutation cross-check: does the closed form reproduce the released sampling? -----------
# Only on a shortlist, because the point is to validate the machinery, not to re-estimate with it.
short <- unique(rbind(out[padj_breadth <= 0.10], out[grepl("Endothelial|Layer4b", set)]),
                by = c("set", "trait"))
cat(sprintf("\n---- permutation cross-check, %d draws, %d rows ----\n", NPERM, nrow(short)))
draw_breadth <- function(idx) {
  s <- table(bstrat[idx]); s <- s[s > 0]
  unlist(lapply(names(s), function(k) sample(byStrat[[k]], s[[k]], replace = TRUE)))
}
chk <- vector("list", nrow(short))
for (i in seq_len(nrow(short))) {
  idx <- sets[[short$set[i]]]; h <- hit[[short$trait[i]]]
  nU <- replicate(NPERM, sum(h[sample.int(np, length(idx), replace = TRUE)]))
  nB <- replicate(NPERM, sum(h[draw_breadth(idx)]))
  chk[[i]] <- data.table(
    set = short$set[i], trait = short$trait[i], observed = short$observed[i],
    exp_uniform_exact = short$exp_uniform[i], exp_uniform_perm = mean(nU),
    p_uniform_exact = short$p_uniform[i], p_uniform_perm = (1 + sum(nU >= short$observed[i])) / (NPERM + 1),
    exp_breadth_exact = short$exp_breadth[i], exp_breadth_perm = mean(nB),
    p_breadth_exact = short$p_breadth[i], p_breadth_perm = (1 + sum(nB >= short$observed[i])) / (NPERM + 1))
  cat("."); flush.console()
}
ck <- rbindlist(chk)
fwrite(ck, file.path(OUTD, "layer5_permcheck_v627812.csv"))
du <- max(abs(ck$exp_uniform_exact - ck$exp_uniform_perm))
db <- max(abs(ck$exp_breadth_exact - ck$exp_breadth_perm))
cat(sprintf("\n  worst disagreement between exact and permuted null MEAN: uniform %.4f, breadth %.4f\n", du, db))
cat("  (these are Monte Carlo error on 20,000 draws; a real disagreement would be a whole count)\n")
if (du > 1 || db > 1) stop("exact and permuted nulls disagree by more than one count. Do not trust the exact p-values.")
cat("  agreement holds, so the exact p-values describe the same null the released run sampled\n")

cat("\nDONE_L5PRECISION\n")
