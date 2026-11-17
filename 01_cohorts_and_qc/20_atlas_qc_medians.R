# Atlas-wide median TSS enrichment and median fragments per nucleus, straight from the data. Part of the SCARLET analysis code (01_cohorts_and_qc).
# Paths and the Slurm account are placeholders; see the repository README.

.libPaths("/path/to/project/R_libs")
suppressMessages({library(rhdf5); library(data.table)})

R      <- "/path/to/project/scarlet"
ARROWD <- file.path(R, "build/SCARLET_Atlas_full/ArrowFiles")
ANN    <- file.path(R, "build/annotation_rna/outputs/cell_annotations.csv")
OUTD   <- file.path(R, "analysis/_shared/outputs")
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)

ann <- fread(ANN, select = c("cell", "celltype_v3"))
setkey(ann, cell)
cat(sprintf("atlas cell_annotations.csv: %d cells\n", nrow(ann)))

arrows <- sort(list.files(ARROWD, pattern = "\\.arrow$", full.names = TRUE))
cat(sprintf("Arrow files found: %d\n\n", length(arrows)))

acc <- list()
for (a in arrows) {
  S <- sub("\\.arrow$", "", basename(a))
  nm <- tryCatch(as.character(h5read(a, "Metadata/CellNames")), error = function(e) character(0))
  if (!length(nm)) { cat(sprintf("  %-24s no CellNames, skipped\n", S)); next }
  nf <- tryCatch(as.numeric(h5read(a, "Metadata/nFrags")),        error = function(e) rep(NA_real_, length(nm)))
  ts <- tryCatch(as.numeric(h5read(a, "Metadata/TSSEnrichment")), error = function(e) rep(NA_real_, length(nm)))
  if (length(nf) != length(nm) || length(ts) != length(nm)) {
    cat(sprintf("  %-24s length mismatch, skipped\n", S)); next
  }
  full <- if (grepl("#", nm[1], fixed = TRUE)) nm else paste0(S, "#", nm)
  acc[[S]] <- data.table(sample = S, cell = full, nFrags = nf, TSS = ts)
  H5close()
}
d <- rbindlist(acc)
cat(sprintf("\nbarcodes read out of the Arrows: %d\n", nrow(d)))

d[, in_atlas := cell %in% ann$cell]
cat(sprintf("of those, present in cell_annotations.csv: %d\n", sum(d$in_atlas)))
cat(sprintf("atlas cells with no Arrow row: %d\n\n", nrow(ann) - sum(d$in_atlas)))

atl <- d[in_atlas == TRUE]
q <- function(x) quantile(x, c(.25, .5, .75), na.rm = TRUE)

cat("================ ATLAS-WIDE (cells in cell_annotations.csv) ================\n")
cat(sprintf("n cells            : %d\n", nrow(atl)))
cat(sprintf("median nFrags      : %.1f   (q25 %.1f, q75 %.1f)\n", median(atl$nFrags, na.rm=TRUE), q(atl$nFrags)[1], q(atl$nFrags)[3]))
cat(sprintf("mean   nFrags      : %.1f\n", mean(atl$nFrags, na.rm=TRUE)))
cat(sprintf("median TSSEnrich   : %.4f  (q25 %.4f, q75 %.4f)\n", median(atl$TSS, na.rm=TRUE), q(atl$TSS)[1], q(atl$TSS)[3]))
cat(sprintf("mean   TSSEnrich   : %.4f\n\n", mean(atl$TSS, na.rm=TRUE)))

cat("================ UNFILTERED (every barcode in the Arrows) ================\n")
cat(sprintf("n barcodes         : %d\n", nrow(d)))
cat(sprintf("median nFrags      : %.1f\n", median(d$nFrags, na.rm=TRUE)))
cat(sprintf("median TSSEnrich   : %.4f\n\n", median(d$TSS, na.rm=TRUE)))

per <- atl[, .(n = .N, med_nFrags = median(nFrags, na.rm=TRUE), med_TSS = median(TSS, na.rm=TRUE)), by = sample][order(sample)]
cat("================ PER SAMPLE, atlas cells only ================\n")
print(per, nrows = 200)

fwrite(per, file.path(OUTD, "atlas_qc_medians_by_sample.csv"))
fwrite(atl[, .(cell, sample, nFrags, TSS)], file.path(OUTD, "atlas_percell_nfrags_tss.csv"))
cat(sprintf("\nwrote %s\n", file.path(OUTD, "atlas_qc_medians_by_sample.csv")))
cat(sprintf("wrote %s\n", file.path(OUTD, "atlas_percell_nfrags_tss.csv")))
cat("DONE_MARKER\n")
