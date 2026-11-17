# =============================================================================. Part of the SCARLET analysis code (07_normal_hierarchy).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths('/path/to/project/R_libs')
suppressMessages({library(ArchR); library(data.table)})
addArchRGenome("hg38"); addArchRThreads(threads = 16); set.seed(1)

ROOT <- "/path/to/project/scarlet"
PROJ <- file.path(ROOT, "build/SCARLET_Atlas_full")
OUT  <- file.path(ROOT, "analysis/layer1_accessibility/outputs/s3_hierarchy")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- the three canonical programmes. Published markers, not derived from this atlas. ----
# Lim et al. Nat Med 2009; Nguyen et al. Nat Commun 2018; Pal et al. EMBO J 2021.
MARKERS <- list(
  basal_myoepithelial = c("KRT5","KRT14","TP63","ACTA2","MYLK","OXTR","KRT17","DST","MYH11","CNN1"),
  luminal_progenitor  = c("KIT","ELF5","ALDH1A3","SLPI","LTF","KRT23","CD14","PROM1","SOX9","BCL11A"),
  mature_luminal      = c("ESR1","PGR","FOXA1","GATA3","TFF1","AREG","ANKRD30A","AGR2","XBP1","SPDEF")
)
EPI <- c("Basal_Myoepithelial","Normal_Myoepithelial","Luminal","Luminal_Proliferating",
         "Luminal_AR_high","Normal_Epithelium_Mixed")
# The whitelist, copied verbatim from layer4b_percelltype_v627812.R lines 45-48
NORMAL_FIXED <- c("NT_rep1","NT_rep2","Regner_Patient1","Regner_Patient2","Regner_Patient3",
                  "Regner_Patient4","ENCODE_Breast_51F","ENCODE_Breast_53F")

cat("################ SECTION 3: the normal differentiation hierarchy ################\n")
cat(format(Sys.time()), "\n\n")

proj <- loadArchRProject(PROJ, showLogo = FALSE)
cd <- getCellColData(proj)
samples <- unique(as.character(cd$Sample))
NORMAL <- c(NORMAL_FIXED, grep("^Pool", samples, value = TRUE))
cat(sprintf("normal whitelist: %d samples (%d fixed + %d Pool)\n",
            length(NORMAL), length(NORMAL_FIXED), length(NORMAL) - length(NORMAL_FIXED)))
stopifnot("whitelist matched no samples" = length(intersect(NORMAL, samples)) > 0)

keep <- as.character(cd$Sample) %in% NORMAL & as.character(cd$celltype_v3) %in% EPI
cells <- rownames(cd)[keep]
cat(sprintf("normal epithelial nuclei: %s\n\n", format(length(cells), big.mark = ",")))
print(table(droplevels(factor(as.character(cd$celltype_v3)[keep])),
            droplevels(factor(as.character(cd$Dataset)[keep]))))

# ---- gene activity scores for the marker genes only ----
cat("\nfetching GeneScoreMatrix ...\n")
gs <- getMatrixFromProject(proj[cells, ], useMatrix = "GeneScoreMatrix")
gnames <- rowData(gs)$name
M <- assay(gs)
rownames(M) <- gnames
want <- unlist(MARKERS, use.names = FALSE)
have <- intersect(want, gnames)
cat(sprintf("  markers present: %d of %d. missing: %s\n", length(have), length(want),
            paste(setdiff(want, gnames), collapse = ", ")))
stopifnot("too few markers present" = length(have) >= 18)

# depth-normalise per nucleus, then z-score per gene across nuclei, so a score is a
# relative statement and cannot be driven by one deeply sequenced cohort
M <- M[have, , drop = FALSE]
libsz <- Matrix::colSums(assay(gs)); rm(gs); gc()
M <- sweep(as.matrix(M), 2, pmax(libsz, 1), "/") * median(libsz)
M <- log1p(M)
Z <- t(scale(t(M)))
Z[is.na(Z)] <- 0

score <- sapply(MARKERS, function(g) {
  gg <- intersect(g, rownames(Z))
  if (!length(gg)) return(rep(NA_real_, ncol(Z)))
  colMeans(Z[gg, , drop = FALSE])
})
dt <- data.table(cell = colnames(Z),
                 sample = as.character(cd[colnames(Z), "Sample"]),
                 dataset = as.character(cd[colnames(Z), "Dataset"]),
                 label = as.character(cd[colnames(Z), "celltype_v3"]),
                 as.data.table(score))
dt[, state := c("basal_myoepithelial","luminal_progenitor","mature_luminal")[
      max.col(as.matrix(.SD), ties.method = "first")],
   .SDcols = names(MARKERS)]
# one continuous axis: mature luminal minus basal, with progenitor expected in between
dt[, differentiation_axis := mature_luminal - basal_myoepithelial]
fwrite(dt, file.path(OUT, "s3_per_nucleus_scores.csv"))

# ---- 1. do the labels order as the hierarchy predicts? ----
cat("\n=============== label means, pooled over all four normal cohorts ===============\n")
agg <- dt[, c(lapply(.SD, mean), .(n = .N)), by = label,
          .SDcols = c(names(MARKERS), "differentiation_axis")]
setorder(agg, differentiation_axis)
print(agg)
cat("\nPREDICTED ORDER, most basal to most luminal:\n")
cat("  Basal_Myoepithelial < Normal_Myoepithelial < Luminal_Proliferating < Luminal / Luminal_AR_high\n")

# ---- 2. THE CONTROL: does it hold inside each cohort on its own? ----
cat("\n=============== per-cohort replication, the control that decides this ===============\n")
res <- list()
for (ds in sort(unique(dt$dataset))) {
  d <- dt[dataset == ds]
  labs <- d[, .N, by = label][N >= 200]$label
  if (length(labs) < 2) { cat(sprintf("  %-20s only %d label(s) with n>=200, skipped\n", ds, length(labs))); next }
  a <- d[label %in% labs, .(n = .N, axis = mean(differentiation_axis)), by = label]
  setorder(a, axis)
  cat(sprintf("  %-20s %s\n", ds, paste(sprintf("%s %.2f (n=%s)", a$label, a$axis,
        format(a$n, big.mark=",")), collapse = "  <  ")))
  res[[ds]] <- a[, .(dataset = ds, label, n, axis)]
}
rep_tab <- rbindlist(res)
fwrite(rep_tab, file.path(OUT, "s3_per_cohort_ordering.csv"))

# Spearman between the pooled label ordering and each cohort's own ordering
cat("\n  rank agreement with the pooled ordering:\n")
pooled <- setNames(agg$differentiation_axis, agg$label)
for (ds in unique(rep_tab$dataset)) {
  a <- rep_tab[dataset == ds]
  if (nrow(a) < 3) { cat(sprintf("    %-20s %d labels, too few to correlate\n", ds, nrow(a))); next }
  rho <- suppressWarnings(cor(a$axis, pooled[a$label], method = "spearman"))
  cat(sprintf("    %-20s rho = %+.3f over %d labels\n", ds, rho, nrow(a)))
}

# ---- 3. does Normal_Epithelium_Mixed resolve? ----
cat("\n=============== does Normal_Epithelium_Mixed resolve onto the hierarchy? ===============\n")
nem <- dt[label == "Normal_Epithelium_Mixed"]
if (nrow(nem) > 100) {
  print(nem[, .N, by = state][order(-N)])
  cat(sprintf("  NEM axis: mean %.3f, sd %.3f, against all other epithelium mean %.3f\n",
              mean(nem$differentiation_axis), sd(nem$differentiation_axis),
              mean(dt[label != "Normal_Epithelium_Mixed"]$differentiation_axis)))
  cat("  If NEM splits across states rather than sitting in one, it is a mixture and can be\n")
  cat("  resolved by score rather than discarded, which turns a known limitation into a result.\n")
} else cat("  too few NEM nuclei in normal tissue\n")

# ---- 4. is the axis continuous or discrete? ----
cat("\n=============== continuum or discrete states? ===============\n")
q <- quantile(dt$differentiation_axis, seq(0, 1, 0.1))
cat("  deciles of the differentiation axis:\n    ", paste(sprintf("%.2f", q), collapse = "  "), "\n")
cat(sprintf("  progenitor score at the axis extremes: bottom decile %.3f, middle %.3f, top decile %.3f\n",
    mean(dt[differentiation_axis <= q[2]]$luminal_progenitor),
    mean(dt[differentiation_axis > q[5] & differentiation_axis <= q[7]]$luminal_progenitor),
    mean(dt[differentiation_axis > q[10]]$luminal_progenitor)))
cat("  A hierarchy predicts the progenitor score PEAKS IN THE MIDDLE. A simple two-state\n")
cat("  split predicts it does not.\n")

fwrite(agg, file.path(OUT, "s3_label_means.csv"))
cat(sprintf("\nwrote three tables to %s\n", OUT))
cat(format(Sys.time()), "\nDONE_S3_HIERARCHY\n")
