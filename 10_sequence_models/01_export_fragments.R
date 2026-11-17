#!/usr/bin/env Rscript
# Layer 2b step 1: export one cell type's fragments from the Arrow files as a TSV. Part of the SCARLET analysis code (10_sequence_models).
# Paths and the Slurm account are placeholders; see the repository README.
suppressPackageStartupMessages({library(ArchR); library(data.table)})
addArchRGenome("hg38")
addArchRThreads(threads = 8)

CT   <- Sys.getenv("CELLTYPE", unset = "Luminal")
ROOT <- "/path/to/project/scarlet"
L2B  <- "/path/to/project/layer2b"
OUT  <- file.path(L2B, "work", CT); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FRAG <- file.path(OUT, sprintf("%s_fragments.tsv.gz", CT))

cat(sprintf("################ Layer 2b step 1: export %s fragments ################\n", CT))
cat(format(Sys.time()), "\n\n")

proj <- loadArchRProject(file.path(ROOT, "build/SCARLET_Atlas_full"), showLogo = FALSE)
stopifnot(length(proj@peakSet) == 627812)
stopifnot(nCells(proj) == 511503)
cat(sprintf("guards passed: %s peaks, %s cells\n",
            format(length(proj@peakSet), big.mark = ","), format(nCells(proj), big.mark = ",")))

arrows <- getArrowFiles(proj)
cat(sprintf("%d Arrow files\n", length(arrows)))

fingerprint <- function(paths) {
  i <- file.info(paths)
  data.frame(path = paths, size = i$size, mtime = as.character(i$mtime),
             stringsAsFactors = FALSE)
}
before <- fingerprint(arrows)
cat(sprintf("fingerprinted %d Arrow files, %.1f GB total\n\n",
            nrow(before), sum(before$size) / 1e9))

cd    <- getCellColData(proj)
keep  <- rownames(cd)[which(cd$celltype_v3 == CT)]
cat(sprintf("%s: %s nuclei\n", CT, format(length(keep), big.mark = ",")))
if (length(keep) < 1000) stop("too few nuclei; check the CELLTYPE spelling against celltype_v3")

# Cell names are "Sample#barcode", so split the work by the sample each Arrow file holds
samp  <- sub("#.*$", "", keep)
bysamp <- split(keep, samp)
cat(sprintf("spanning %d samples\n\n", length(bysamp)))

# data.table::fwrite takes a PATH, not a connection: passing gzfile() fails its own
# is.character(file) assertion. So append to a plain TSV and gzip once at the end. Compressing
# per chunk would mean 75 concatenated gzip members, which most readers accept but ChromBPNet's
# does not need to be asked to.
TMP <- sub("\\.gz$", "", FRAG)
if (file.exists(TMP)) file.remove(TMP)
total <- 0L; nempty <- 0L
for (s in names(bysamp)) {
  af <- arrows[basename(arrows) == paste0(s, ".arrow")]
  if (length(af) != 1) { cat(sprintf("  %-28s NO ARROW FILE, skipped\n", s)); next }
  gr <- tryCatch(getFragmentsFromArrow(ArrowFile = af, cellNames = bysamp[[s]], verbose = FALSE),
                 error = function(e) NULL)
  if (is.null(gr) || length(gr) == 0) {
    nempty <- nempty + 1L
    cat(sprintf("  %-28s 0 fragments\n", s)); next
  }
  dt <- data.table(chrom = as.character(seqnames(gr)),
                   start = start(gr) - 1L,          # BED-style half-open, as 10x writes them
                   end   = end(gr),
                   barcode = as.character(mcols(gr)$RG),
                   count = 1L)
  fwrite(dt, file = TMP, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
  total <- total + nrow(dt)
  cat(sprintf("  %-28s %12s fragments  (running %s)\n", s,
              format(nrow(dt), big.mark = ","), format(total, big.mark = ",")))
  rm(gr, dt); gc(verbose = FALSE)
}
cat(sprintf("\n%s fragments written, compressing\n", format(total, big.mark = ",")))
if (file.exists(FRAG)) file.remove(FRAG)
system2("gzip", c("-1", shQuote(TMP)))   # -1: this is an intermediate, speed beats ratio
if (!file.exists(FRAG)) stop("gzip did not produce ", FRAG)
cat(sprintf("%s fragments written to %s\n", format(total, big.mark = ","), FRAG))
cat(sprintf("file size %.2f GB; %d samples returned nothing\n",
            file.info(FRAG)$size / 1e9, nempty))

after <- fingerprint(arrows)
changed <- which(before$size != after$size | before$mtime != after$mtime)
if (length(changed)) {
  cat("\nARROW FILES CHANGED. This must never happen.\n")
  print(cbind(before[changed, ], after_size = after$size[changed],
              after_mtime = after$mtime[changed]))
  stop("aborting: the atlas Arrow files were modified")
}
cat(sprintf("\nARROW FILES UNTOUCHED: all %d identical in size and mtime\n", nrow(before)))

summ <- data.frame(celltype = CT, nuclei = length(keep), samples = length(bysamp),
                   fragments = total, gb = round(file.info(FRAG)$size / 1e9, 3))
write.csv(summ, file.path(OUT, sprintf("%s_export_summary.csv", CT)), row.names = FALSE)
cat(format(Sys.time()), "\n")
cat(sprintf("DONE_L2B_EXPORT_%s\n", CT))
