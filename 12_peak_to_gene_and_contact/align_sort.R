# Atlas export, step 3: re-sort the activity tables into the peak BED's order. Part of the SCARLET analysis code (12_peak_to_gene_and_contact).
# Paths and the Slurm account are placeholders; see the repository README.
## Re-sort the exported activity matrices into the SAME coordinate order as
## scarlet_peaks.bed, so BED row i and matrix row i are the same peak.
## (getGroupSE returns peaks in Arrow storage order, not peakSet order.)
.libPaths("/path/to/project/R_libs")
suppressMessages(library(data.table))
OUT <- "/path/to/project/FERR/atlas_export"

bed <- fread(file.path(OUT, "scarlet_peaks.bed"))
setnames(bed, sub("^#", "", colnames(bed)))
cat("peak BED rows:", nrow(bed), "\n")
ord <- bed$name
stopifnot(!anyDuplicated(ord))

for (f in list.files(OUT, pattern = "^peak_activity_.*\\.tsv\\.gz$", full.names = TRUE)) {
  dt <- fread(f)
  cat("\n", basename(f), ": ", nrow(dt), " x ", ncol(dt), sep = "")
  stopifnot(setequal(dt$peak, ord), nrow(dt) == length(ord))
  before <- identical(dt$peak, ord)
  dt <- dt[match(ord, dt$peak)]
  stopifnot(identical(dt$peak, ord), !anyNA(dt$peak))
  fwrite(dt, f, sep = "\t", compress = "gzip", quote = FALSE)
  cat("  | order matched BED before: ", before, " -> after: ", identical(dt$peak, ord), sep = "")
}
cat("\n\nALIGN_DONE\n")
