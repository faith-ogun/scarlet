suppressMessages({library(data.table); library(Matrix)})
# Post hoc follow-ups 2 to 4 to the Sundaram TCGA breast holdout: test 3 with the controls discovery used
#
#   2  copy number, holdout and discovery alike
#      primary   local-background normalisation: each region's donor log2(CPM + 1) minus that donor's
#                median over all regions within 5 Mb either side (removes shifts of about 10 Mb and larger)
#      secondary copy-clean restriction, as P86: per donor per 10 Mb bin, log2(tumour / pooled non-tumour
#                coverage), centred per donor; a region is dropped if its bin reaches |value| >= 0.2 in
#                any Luminal or Basal donor
#   3  breadth-matched background, as Fig. 6g (s9_yost_contact_test.py): each risk class against
#      non-CCV peaks in the six breadth strata, 2,000 resamples, seed 1, two-sided add-one p, on the
#      test 3 element value (R's generator, so the draws differ from the numpy run; the design does not)
#   4  locus level, as l5_locus_level_null.py: peaks collapsed to deCODE EUR LD blocks, one median per
#      block per class, one-sided Mann-Whitney over blocks
#
# Holdout sets: main (authors' Tumour) and sensitivity (epithelial by both references), 15 donors.
# Discovery: the 1a donors and tumour epithelium of posthoc_1_discovery_test3.R.
#
# Usage: Rscript posthoc_2to4_test3_controls.R <stepD1 folder> <output folder>

args <- commandArgs(trailingOnly = TRUE)
D1  <- if (length(args) >= 1) args[1] else "hpc/holdout_sundaram/outputs/stepD1"
OUT <- if (length(args) >= 2) args[2] else "hpc/holdout_sundaram/outputs/posthoc"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

er <- fread("hpc/holdout_sundaram/inputs/stepC2_er_only_peaks.csv")
stopifnot(sum(er$class == "ERpos_only") == 186L, sum(er$class == "ERneg_only") == 84L)
parse_keys <- function(k) {
  p <- tstrsplit(k, "[:-]"); data.table(chr = p[[1]], start = as.integer(p[[2]]), end = as.integer(p[[3]]))
}
log_cpm <- function(m) log2(t(t(as.matrix(m)) / Matrix::colSums(m)) * 1e6 + 1)

t3 <- function(x, cls = er$class) {
  xp <- x[cls == "ERpos_only"]; xn <- x[cls == "ERneg_only"]
  if (length(xp) < 5L || length(xn) < 5L)          # too few left to test; reported, not computed
    return(data.table(n_ERpos = length(xp), n_ERneg = length(xn), median_ERpos = NA_real_,
                      median_ERneg = NA_real_, prob = NA_real_, p = NA_real_))
  wt <- suppressWarnings(wilcox.test(xp, xn, alternative = "greater"))
  data.table(n_ERpos = length(xp), n_ERneg = length(xn), median_ERpos = median(xp), median_ERneg = median(xn),
             prob = unname(wt$statistic) / (length(xp) * length(xn)), p = wt$p.value)
}

# ---- donor matrices -----------------------------------------------------------------------------------
load_holdout <- function() {
  cnt <- readRDS(file.path(D1, "stepD1_holdout_authors_gate_donor_label_counts.rds"))
  g <- fread(file.path(D1, "stepD1_holdout_authors_gate_donor_label_groups.csv"))
  stopifnot(identical(colnames(cnt), g$group))
  keys <- rownames(cnt)
  tum <- g[AuthorLabel == "Tumour"][order(Donor)]
  nt  <- g[AuthorLabel != "Tumour"]
  sens_c <- readRDS(file.path(D1, "stepD1_holdout_first_pass_gate_donor_epithelial_counts.rds"))
  sens_g <- fread(file.path(D1, "stepD1_holdout_first_pass_gate_donor_epithelial_groups.csv"))[order(Donor)]
  stopifnot(identical(rownames(sens_c), keys))
  list(keys = keys,
       main = list(m = cnt[, tum$group], donors = tum[, .(Donor, Subtype)]),
       sens = list(m = sens_c[, sens_g$group], donors = sens_g[, .(Donor, Subtype)]),
       nontumour = Matrix::rowSums(cnt[, nt$group, drop = FALSE]))
}

load_discovery <- function() {
  cnt <- readRDS(file.path(D1, "stepD1_discovery_sample_celltype_v3_counts.rds"))
  grp <- fread(file.path(D1, "stepD1_discovery_sample_celltype_v3_groups.csv"))
  dn  <- fread(file.path(OUT, "posthoc1_discovery_donors.csv"))           # written by posthoc 1
  md  <- fread("analysis/_shared/outputs/per_sample_metadata.csv"); setnames(md, sub("__.*$", "", names(md)))
  donor_of <- function(s) { d <- ifelse(grepl("HT[0-9]+", s), sub("^.*(HT[0-9]+).*$", "\\1", s), s)
                            d <- sub("^(Regner_Patient14)[ab]$", "\\1", d); sub("^PT_rep[0-9]$", "Fang_PT", d) }
  md[, Donor := donor_of(Sample)]
  TUMOUR_EPI <- c("Basal_like_EMT", "HER2_Epithelial", "HER2_Luminal", "Luminal", "Luminal_AR_high",
                  "Luminal_Proliferating", "Luminal_TamR")
  NONEPI <- c("B_cell", "CD4_T", "CD8_T", "Cycling_T", "DC", "Endothelial", "Macrophage", "Mast", "Monocyte",
              "NK", "Plasma", "Stromal_CAF", "Treg")
  g <- grp[celltype_v3 %in% TUMOUR_EPI]; g[md, on = "Sample", Donor := i.Donor]; g <- g[Donor %in% dn$Donor]
  agg <- sparseMatrix(i = match(g$group, colnames(cnt)), j = match(g$Donor, dn$Donor), x = 1,
                      dims = c(ncol(cnt), nrow(dn)))
  m <- cnt %*% agg; colnames(m) <- dn$Donor
  ntg <- grp[celltype_v3 %in% NONEPI & Sample %in% md[TissueType_curated == "Tumour", Sample]]
  list(keys = rownames(cnt), main = list(m = m, donors = dn[, .(Donor, Subtype)]),
       nontumour = Matrix::rowSums(cnt[, ntg$group, drop = FALSE]))
}

# ---- 2. copy number -----------------------------------------------------------------------------------
local_background <- function(L, pk, idx, half = 5e6) {
  # L: regions x donors (all regions); returns L[idx, ] minus the donor median within +/- half of each
  mid <- (pk$start + pk$end) %/% 2
  out <- L[idx, , drop = FALSE]
  for (j in seq_along(idx)) {
    i <- idx[j]; w <- which(pk$chr == pk$chr[i] & abs(mid - mid[i]) <= half)
    out[j, ] <- L[i, ] - apply(L[w, , drop = FALSE], 2, median)
  }
  out
}
copy_clean <- function(m, nontumour, pk, donors, bin = 1e7, cut = 0.2) {
  b <- paste(pk$chr, (pk$start %/% bin))
  tb <- rowsum(as.matrix(m), b); nb <- rowsum(as.numeric(nontumour), b)
  r <- log2((t(t(tb) / colSums(tb)) + 1e-12) / (as.numeric(nb) / sum(nb) + 1e-12))
  r[!is.finite(r)] <- NA
  r <- sweep(r, 2, apply(r, 2, median, na.rm = TRUE))
  use <- donors$Subtype %in% c("Luminal", "Basal")
  bad <- rownames(r)[apply(abs(r[, use, drop = FALSE]) >= cut, 1, function(v) any(v, na.rm = TRUE))]
  list(drop_bin = b %in% bad, bins_flagged = length(bad), bins = nrow(r))
}

run_cn <- function(set, tag, keys, nontumour) {
  pk <- parse_keys(keys); idx <- match(er$peak, keys)
  L <- log_cpm(set$m); dn <- set$donors
  lum <- dn$Subtype == "Luminal"; bas <- dn$Subtype == "Basal"
  diff <- function(M) rowMeans(M[, lum, drop = FALSE]) - rowMeans(M[, bas, drop = FALSE])
  x_raw <- diff(L[idx, , drop = FALSE])
  x_lb  <- diff(local_background(L, pk, idx))
  cc <- copy_clean(set$m, nontumour, pk, dn)
  keep <- !cc$drop_bin[idx]
  rbind(cbind(data.table(set = tag, analysis = "test 3 as run (raw)"), t3(x_raw)),
        cbind(data.table(set = tag, analysis = "2 primary: local background, +/- 5 Mb"), t3(x_lb)),
        cbind(data.table(set = tag, analysis = sprintf("2 secondary: copy-clean, %d of %d bins flagged",
                                                      cc$bins_flagged, cc$bins)), t3(x_raw[keep], er$class[keep])))
}

# ---- 3. breadth-matched background ---------------------------------------------------------------------
breadth_matched <- function(set, tag, keys) {
  br <- fread("analysis/reactivation/outputs/s5_peak_breadth_measured.csv")
  br[, key := paste0(seqnames, ":", start, "-", end)]
  stopifnot(nrow(br) == 627812L, setequal(br$key, keys))
  ccv <- function(f) {
    v <- fread(file.path("analysis/layer5_gwas/data", f), header = FALSE, select = 1:3, col.names = c("chr", "s", "e"))
    pk <- parse_keys(keys); pk[, i := .I]; setkey(pk, chr, start, end)
    v[, `:=`(start = s, end = e - 1L)]; setkey(v, chr, start, end)
    unique(foverlaps(v, pk, nomatch = 0L)$i)
  }
  any_ccv <- union(ccv("fachal_ERpos.bed"), ccv("fachal_ERneg.bed"))
  L <- log_cpm(set$m); dn <- set$donors
  x <- rowMeans(L[, dn$Subtype == "Luminal", drop = FALSE]) - rowMeans(L[, dn$Subtype == "Basal", drop = FALSE])
  strat <- findInterval(br$breadth[match(keys, br$key)], c(1, 2, 3, 5, 9, 17))
  ctl <- setdiff(seq_along(keys), any_ccv)
  rbindlist(lapply(c("ERpos_only", "ERneg_only"), function(cl) {
    i <- match(er$peak[er$class == cl], keys); obs <- median(x[i])
    draws <- vapply(seq_len(2000), function(b) {
      picks <- unlist(lapply(unique(strat[i]), function(s) {
        k <- sum(strat[i] == s); pool <- ctl[strat[ctl] == s]
        if (length(pool) && k) pool[sample.int(length(pool), k, replace = TRUE)] else integer(0)
      }))
      median(x[picks])
    }, numeric(1))
    pv <- (1 + sum(abs(draws - mean(draws)) >= abs(obs - mean(draws)))) / (length(draws) + 1)
    data.table(set = tag, analysis = "3 breadth-matched non-CCV background", class = cl, n = length(i),
               observed_median = obs, matched_mean = mean(draws), p_two_sided = pv)
  }))
}

# ---- 4. locus level -------------------------------------------------------------------------------------
locus_level <- function(set, tag, keys) {
  blk <- fread("analysis/layer5_gwas/data/ldblocks/deCODE_EUR_LD_blocks_GRCh38.bed", header = FALSE,
               select = 1:3, col.names = c("chr", "a", "b"))
  stopifnot(nrow(blk[chr %in% paste0("chr", 1:22)]) == 1361L)
  pk <- parse_keys(er$peak)
  unit <- vapply(seq_len(nrow(pk)), function(j) {
    h <- blk[chr == pk$chr[j] & a <= pk$start[j] & pk$start[j] < b]
    if (nrow(h)) paste0(pk$chr[j], ":", h$a[1]) else paste0(pk$chr[j], ":", pk$start[j] %/% 1e6, "Mb_unblocked")
  }, character(1))
  idx <- match(er$peak, keys)
  L <- log2(t(t(as.matrix(set$m[idx, , drop = FALSE])) / Matrix::colSums(set$m)) * 1e6 + 1)
  dn <- set$donors
  x <- rowMeans(L[, dn$Subtype == "Luminal", drop = FALSE]) - rowMeans(L[, dn$Subtype == "Basal", drop = FALSE])
  d <- data.table(unit = unit, class = er$class, x = x)[, .(x = median(x)), by = .(unit, class)]
  cbind(data.table(set = tag, analysis = "4 locus level (LD blocks)", loci_in_both_classes = sum(duplicated(d$unit))),
        t3(d$x, d$class))
}

# ---- run ----------------------------------------------------------------------------------------------
H <- load_holdout()
cn <- list(run_cn(H$main, "holdout main", H$keys, H$nontumour), run_cn(H$sens, "holdout sensitivity", H$keys, H$nontumour))
bm <- list(breadth_matched(H$main, "holdout main", H$keys), breadth_matched(H$sens, "holdout sensitivity", H$keys))
ll <- list(locus_level(H$main, "holdout main", H$keys), locus_level(H$sens, "holdout sensitivity", H$keys))
if (file.exists(file.path(OUT, "posthoc1_discovery_donors.csv"))) {
  Dd <- load_discovery()
  cn[[3]] <- run_cn(Dd$main, "discovery 1a donors", Dd$keys, Dd$nontumour)
  bm[[3]] <- breadth_matched(Dd$main, "discovery 1a donors", Dd$keys)
  ll[[3]] <- locus_level(Dd$main, "discovery 1a donors", Dd$keys)
}
cn <- rbindlist(cn); bm <- rbindlist(bm); ll <- rbindlist(ll, fill = TRUE)
fwrite(cn, file.path(OUT, "posthoc2_copy_number.csv")); fwrite(bm, file.path(OUT, "posthoc3_breadth_matched.csv"))
fwrite(ll, file.path(OUT, "posthoc4_locus_level.csv"))
cat("=== 2. copy number ===\n"); print(cn)
cat("\n=== 3. breadth-matched background ===\n"); print(bm)
cat("\n=== 4. locus level ===\n"); print(ll)
