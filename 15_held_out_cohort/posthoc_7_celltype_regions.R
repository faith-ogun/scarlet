suppressMessages({library(data.table); library(Matrix)})
# Post hoc follow-up 7 to the Sundaram TCGA breast holdout: a test 2 for the non-tumour compartments.
#
# The atlas's released cell-state region sets (Layer 1b, celltype_v3, one state against the other 22,
# FDR 0.05 and |log2FC| 1, both directions) are read in the holdout, grouped by the AUTHORS' labels, so
# This tests the atlas's regions and not its labels.
#
# Fixed here, before running:
#   pairing  Stromal_CAF -> Fibroblast; Endothelial -> Endothelial cells; Macrophage, Monocyte -> myeloid
#            (Macrophages plus Microglia); CD4_T, CD8_T, Treg, Cycling_T -> T cells; B_cell -> B cells;
#            Plasma -> Plasma cells. NK, DC and Mast have no authors' category and are not read.
#   effect   per region, log2(CPM + 1) of the category's pooled pseudobulk (all donors summed, because
#            most donors hold few non-tumour nuclei) minus the equally weighted mean over the other
#            holdout categories (Tumour and the other non-tumour ones), the analogue of one state
#            against the rest
#   test     concordant fraction (opened: effect > 0; closed: effect < 0), one-sided exact binomial
#            against 0.5, per set
#
# Usage: Rscript posthoc_7_celltype_regions.R <stepD1 folder> <region-set folder> <output folder>

args <- commandArgs(trailingOnly = TRUE)
D1  <- if (length(args) >= 1) args[1] else "hpc/holdout_sundaram/outputs/stepD1"
SET <- if (length(args) >= 2) args[2] else "hpc/holdout_sundaram/inputs/v3_both_directions"
OUT <- if (length(args) >= 3) args[3] else "hpc/holdout_sundaram/outputs/posthoc"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

PAIR <- list(Fibroblast = "Stromal_CAF", Endothelial = "Endothelial", Myeloid = c("Macrophage", "Monocyte"),
             T = c("CD4_T", "CD8_T", "Treg", "Cycling_T"), B = "B_cell", Plasma = "Plasma")
CAT <- c("Tumour" = "Tumour", "Fibroblast" = "Fibroblast", "Endothelial cells" = "Endothelial",
         "Macrophages" = "Myeloid", "Microglia" = "Myeloid", "T cells" = "T", "B cells" = "B",
         "Plasma cells" = "Plasma")

cnt <- readRDS(file.path(D1, "stepD1_holdout_authors_gate_donor_label_counts.rds"))
g <- fread(file.path(D1, "stepD1_holdout_authors_gate_donor_label_groups.csv"))
stopifnot(identical(colnames(cnt), g$group), all(g$AuthorLabel %in% names(CAT)))
g[, category := CAT[AuthorLabel]]
cats <- sort(unique(g$category))
agg <- sparseMatrix(i = seq_len(nrow(g)), j = match(g$category, cats), x = 1, dims = c(nrow(g), length(cats)))
m <- cnt %*% agg; colnames(m) <- cats
L <- log2(t(t(as.matrix(m)) / Matrix::colSums(m)) * 1e6 + 1)
nuc <- g[, .(nuclei = sum(nuclei), donors_with_any = uniqueN(Donor)), by = category]
print(nuc[order(-nuclei)])

res <- rbindlist(lapply(names(PAIR), function(k) {
  eff <- L[, k] - rowMeans(L[, setdiff(cats, k), drop = FALSE])
  rbindlist(lapply(PAIR[[k]], function(st) rbindlist(lapply(c("opened", "closed"), function(dir) {
    f <- file.path(SET, sprintf("CellType_v3_%s_%s_FDR05FC1.csv", st, dir))
    pk <- fread(f)$peak; stopifnot(all(pk %in% rownames(L)))
    e <- eff[pk]; k_conc <- if (dir == "opened") sum(e > 0) else sum(e < 0)
    data.table(holdout_category = k, atlas_state = st, direction = dir, regions = length(pk),
               holdout_nuclei = nuc[category == k, nuclei], concordant = k_conc, fraction = k_conc / length(pk),
               median_effect = median(e),
               p_binomial = binom.test(k_conc, length(pk), 0.5, alternative = "greater")$p.value)
  }))))
}))
fwrite(res, file.path(OUT, "posthoc7_celltype_region_concordance.csv"))
cat("\n=== 7. Atlas cell-state regions in the holdout's non-tumour compartments ===\n"); print(res)
