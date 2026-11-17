# Functions shared by Steps D1 and D2 of the Sundaram et al. 2024 TCGA breast holdout: the post hoc
# Sourced on MeluXina by stepD1_pseudobulk.R and stepD2_cellstates.R.

row_keys <- function(se) {                          # copied from stepC2_tests.R
  rr <- tryCatch(rowRanges(se), error = function(e) NULL)
  if (!is.null(rr) && length(rr) == nrow(se) && inherits(rr, "GRanges"))
    return(paste0(seqnames(rr), ":", start(rr), "-", end(rr)))
  rd <- rowData(se); paste0(rd$seqnames, ":", rd$start, "-", rd$end)
}

# Summed PeakMatrix counts per group, in PEAK_KEYS row order, as a sparse matrix. Generalises
# StepC2_tests.R's donor_counts() from donors to any grouping, and reads one Arrow file at a time, so
# the 511,503-nucleus discovery atlas never has to be held in memory at once.
group_counts <- function(proj, cells, group_of_cell, peak_keys) {
  arrows <- getArrowFiles(proj); smp <- sub("#.*$", "", cells)
  stopifnot(all(smp %in% names(arrows)), length(cells) == length(group_of_cell), !anyNA(group_of_cell))
  # C-locale (radix) order, the order data.table uses, so group tables built with order() line up.
  groups <- sort(unique(group_of_cell), method = "radix"); out <- list()
  for (s in intersect(names(arrows), unique(smp))) {
    cs <- cells[smp == s]
    se <- getMatrixFromArrow(ArrowFile = arrows[[s]], useMatrix = "PeakMatrix", cellNames = cs,
                             ArchRProj = proj, binarize = FALSE, verbose = FALSE)
    k <- row_keys(se); m <- match(peak_keys, k)
    if (anyNA(m) || length(k) != length(peak_keys)) stop(s, ": PeakMatrix rows do not match the 627,812 regions")
    a <- assays(se)[[1]][m, , drop = FALSE]
    g <- group_of_cell[match(colnames(a), cells)]; gl <- sort(unique(g), method = "radix")
    ind <- Matrix::sparseMatrix(i = seq_along(g), j = match(g, gl), x = 1, dims = c(length(g), length(gl)))
    s_cnt <- as(a %*% ind, "CsparseMatrix"); colnames(s_cnt) <- gl
    out[[s]] <- s_cnt
    rm(se, a, ind); invisible(gc())
  }
  # A group can span Arrow files (a donor with two libraries), so sum by name across them.
  allg <- unlist(lapply(out, colnames))
  big <- do.call(cbind, out)
  agg <- Matrix::sparseMatrix(i = seq_along(allg), j = match(allg, groups), x = 1,
                              dims = c(length(allg), length(groups)))
  res <- as(big %*% agg, "CsparseMatrix")
  dimnames(res) <- list(peak_keys, groups)
  res
}

save_part <- function(obj, path) {                  # write .part, rename on success
  saveRDS(obj, paste0(path, ".part"))
  if (!file.rename(paste0(path, ".part"), path)) stop("could not rename ", path)
  invisible(path)
}
