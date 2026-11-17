suppressMessages({library(data.table); library(Matrix)})
# Post hoc follow-up 1 to the Sundaram TCGA breast holdout (guesses 1 and 2): the exact test 3 statistic,
#
# Test 3 as pre-specified (stepC2_tests.R): per region, mean donor log2(CPM + 1) in Luminal donors minus
# Basal donors, among tumour nuclei; ER-positive-only against ER-negative-only Fachal peaks (186, 84),
# One-sided Mann-Whitney, ER-positive greater. CPM is over all 627,812 regions, per donor.
#
#   1a      all discovery Luminal against Basal tumour donors, tumour epithelium (the seven SubtypeDerived states)
#   1a-alt  the same, plus the normal-named epithelial states in tumour samples (nearer the authors' "Tumour")
#   1b      HTAN WUSTL donors only (one cohort, platform and pipeline)
#   1c      cohort-adjusted: per region, log2(CPM + 1) ~ subtype + cohort over cohorts holding both subtypes;
#           the subtype coefficient replaces the raw difference
#   1d      2,000 draws of 5 Luminal against 5 Basal donors at seed 1, within HTAN WUSTL and across cohorts:
#           share of draws with p < 0.05, and the spread of the probability statistic
#
# Donors: TissueType_curated Tumour samples with clinical Subtype Luminal or Basal. HTAN donor is the HT
# number; Regner Patient14a/b merge; Fang PT_rep1 to 3 are one donor. A donor enters with at least 20
# tumour-epithelium nuclei.
#
# Usage: Rscript posthoc_1_discovery_test3.R <stepD1 folder> <output folder>

args <- commandArgs(trailingOnly = TRUE)
D1  <- if (length(args) >= 1) args[1] else "hpc/holdout_sundaram/outputs/stepD1"
OUT <- if (length(args) >= 2) args[2] else "hpc/holdout_sundaram/outputs/posthoc"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

TUMOUR_EPI <- c("Basal_like_EMT", "HER2_Epithelial", "HER2_Luminal", "Luminal", "Luminal_AR_high",
                "Luminal_Proliferating", "Luminal_TamR")
NORMAL_EPI <- c("Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial")
MIN_NUCLEI <- 20L

er  <- fread("hpc/holdout_sundaram/inputs/stepC2_er_only_peaks.csv")
stopifnot(sum(er$class == "ERpos_only") == 186L, sum(er$class == "ERneg_only") == 84L)
cnt <- readRDS(file.path(D1, "stepD1_discovery_sample_celltype_v3_counts.rds"))
grp <- fread(file.path(D1, "stepD1_discovery_sample_celltype_v3_groups.csv"))
stopifnot(identical(colnames(cnt), grp$group), nrow(cnt) == 627812L, all(er$peak %in% rownames(cnt)))

md <- fread("analysis/_shared/outputs/per_sample_metadata.csv")
setnames(md, sub("__.*$", "", names(md)))
donor_of <- function(s) {
  d <- s
  d <- ifelse(grepl("HT[0-9]+", d), sub("^.*(HT[0-9]+).*$", "\\1", d), d)
  d <- sub("^(Regner_Patient14)[ab]$", "\\1", d)
  d <- sub("^PT_rep[0-9]$", "Fang_PT", d)
  d
}
md[, Donor := donor_of(Sample)]
tum <- md[TissueType_curated == "Tumour" & Subtype %in% c("Luminal", "Basal")]
chk <- tum[, .(n_subtype = uniqueN(Subtype)), by = Donor]
stopifnot(all(chk$n_subtype == 1L))

donor_matrix <- function(states) {
  g <- grp[Sample %in% tum$Sample & celltype_v3 %in% states]
  g[tum, on = "Sample", `:=`(Donor = i.Donor, Subtype = i.Subtype, Dataset = i.Dataset)]
  dn <- g[, .(nuclei = sum(nuclei)), by = .(Donor, Subtype, Dataset)][nuclei >= MIN_NUCLEI][order(Donor)]
  g <- g[Donor %in% dn$Donor]
  agg <- sparseMatrix(i = match(g$group, colnames(cnt)), j = match(g$Donor, dn$Donor), x = 1,
                      dims = c(ncol(cnt), nrow(dn)))
  m <- cnt %*% agg; colnames(m) <- dn$Donor
  L <- log2(t(t(as.matrix(m[er$peak, , drop = FALSE])) / Matrix::colSums(m)) * 1e6 + 1)
  list(L = L, donors = dn)
}

# The probability statistic: P(ER-positive peak > ER-negative peak), W / (n1 n2).
t3 <- function(x) {
  xp <- x[er$class == "ERpos_only"]; xn <- x[er$class == "ERneg_only"]
  wt <- suppressWarnings(wilcox.test(xp, xn, alternative = "greater"))
  data.table(median_ERpos = median(xp), median_ERneg = median(xn),
             prob = unname(wt$statistic) / (length(xp) * length(xn)), p = wt$p.value)
}
raw_diff <- function(L, dn) rowMeans(L[, dn$Subtype == "Luminal", drop = FALSE]) -
                            rowMeans(L[, dn$Subtype == "Basal", drop = FALSE])

res <- list()
dm  <- donor_matrix(TUMOUR_EPI)
dmA <- donor_matrix(c(TUMOUR_EPI, NORMAL_EPI))
fwrite(dm$donors, file.path(OUT, "posthoc1_discovery_donors.csv"))
cat("donors, tumour epithelium:\n"); print(dm$donors[, .N, by = .(Dataset, Subtype)][order(Dataset, Subtype)])

run <- function(tag, d, keep) {
  dn <- d$donors[keep]; L <- d$L[, dn$Donor, drop = FALSE]
  cbind(data.table(analysis = tag, n_luminal = sum(dn$Subtype == "Luminal"), n_basal = sum(dn$Subtype == "Basal")),
        t3(raw_diff(L, dn)))
}
res[["1a"]]     <- run("1a all cohorts", dm, rep(TRUE, nrow(dm$donors)))
res[["1a-alt"]] <- run("1a-alt with normal-named epithelium", dmA, rep(TRUE, nrow(dmA$donors)))
res[["1b"]]     <- run("1b HTAN WUSTL only", dm, dm$donors$Dataset == "HTAN_WUSTL")

# 1c: cohort-adjusted subtype coefficient, over cohorts holding both subtypes
both <- dm$donors[, .(k = uniqueN(Subtype)), by = Dataset][k == 2L, Dataset]
dn <- dm$donors[Dataset %in% both]; L <- dm$L[, dn$Donor, drop = FALSE]
X <- model.matrix(~ factor(Subtype, levels = c("Basal", "Luminal")) + factor(Dataset), data = dn)
beta <- t(qr.coef(qr(X), t(L)))[, 2]
res[["1c"]] <- cbind(data.table(analysis = paste0("1c cohort-adjusted (", paste(both, collapse = ", "), ")"),
                                n_luminal = sum(dn$Subtype == "Luminal"), n_basal = sum(dn$Subtype == "Basal")),
                     t3(beta))

# 1d: power at the holdout's size
draws <- function(dn_pool, tag, B = 2000L) {
  lum <- dn_pool[Subtype == "Luminal", Donor]; bas <- dn_pool[Subtype == "Basal", Donor]
  if (length(lum) < 5L || length(bas) < 5L) return(NULL)
  set.seed(1)
  out <- rbindlist(lapply(seq_len(B), function(b) {
    l <- sample(lum, 5L); s <- sample(bas, 5L)
    x <- rowMeans(dm$L[, l, drop = FALSE]) - rowMeans(dm$L[, s, drop = FALSE])
    t3(x)[, .(prob, p)]
  }))
  fwrite(out, file.path(OUT, paste0("posthoc1d_draws_", gsub("[^A-Za-z]", "", tag), ".csv")))
  data.table(analysis = paste("1d 5 v 5,", tag), n_luminal = length(lum), n_basal = length(bas),
             draws = B, share_p_below_0.05 = mean(out$p < 0.05),
             prob_q05 = quantile(out$prob, 0.05), prob_median = median(out$prob), prob_q95 = quantile(out$prob, 0.95))
}
pw <- rbindlist(list(draws(dm$donors[Dataset == "HTAN_WUSTL"], "HTAN WUSTL"), draws(dm$donors, "all cohorts")))

tab <- rbindlist(res, fill = TRUE)
fwrite(tab, file.path(OUT, "posthoc1_discovery_test3.csv"))
fwrite(pw, file.path(OUT, "posthoc1d_power.csv"))
cat("\n=== Test 3 statistic in discovery (holdout, pre-specified: probability 0.53, p = 0.21) ===\n"); print(tab)
cat("\n=== Five against five ===\n"); print(pw)
