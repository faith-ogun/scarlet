# Re-run epiAneufinder on a sample that was originally run at the wrong windowSize. Part of the SCARLET analysis code (04_copy_number).
# Paths and the Slurm account are placeholders; see the repository README.

args    <- commandArgs(trailingOnly = TRUE)
SAMPLE  <- if (length(args) >= 1) args[1] else "I_HT374B1"
OUTNAME <- if (length(args) >= 2) args[2] else paste0(SAMPLE, "_1MB")
stopifnot(nzchar(SAMPLE), nzchar(OUTNAME), SAMPLE != OUTNAME)

.libPaths("/path/to/project/R_libs")
suppressMessages({ library(ArchR); library(epiAneufinder); library(Rsamtools)
                   library(GenomicRanges); library(data.table) })
addArchRThreads(16); addArchRGenome("hg38")
source(file.path(Sys.getenv("SCARLET_ROOT", "/path/to/scarlet"),
                 "config", "scarlet_paths.R"))
ts <- function(m) cat("[", format(Sys.time(), "%H:%M:%S"), OUTNAME, "]", m, "\n")

OUTBASE <- Sys.getenv("CNV_OUTW", file.path(ANALYSIS, "cnv_malignancy", "outputs"))
SRC  <- file.path(OUTBASE, SAMPLE)     # where the original run (and its fragments) live
WORK <- file.path(OUTBASE, OUTNAME)    # where this 1Mb re-run is written

res_tsv <- file.path(WORK, "epiAneufinder_results", "results_table.tsv")
if (file.exists(res_tsv)) { ts("already done, skipping"); quit(save = "no", status = 0) }
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)

# Blacklist: the production copy used by cnv_fullrun.R for the other 51 samples
BL <- file.path(ANALYSIS, "cnv_malignancy", "reference", "hg38-blacklist.v2.bed")
stopifnot(file.exists(BL))

# ---- fragments: reuse the surviving export if there is one, else rebuild ----
ftgz <- file.path(SRC, "fragments.tsv.gz")
if (file.exists(ftgz) && file.exists(paste0(ftgz, ".tbi"))) {
    ts(sprintf("reusing existing fragments: %s (%.2f GB)", ftgz,
               file.info(ftgz)$size / 1024^3))
} else {
    ts("no surviving fragments file, exporting from the Arrow file")
    arrow <- file.path(ATLAS, "ArrowFiles", paste0(SAMPLE, ".arrow"))
    stopifnot(file.exists(arrow))
    frags <- getFragmentsFromArrow(ArrowFile = arrow, cellNames = NULL)
    fr <- data.table(chr = as.character(seqnames(frags)), start = start(frags) - 1L,
                     end = end(frags), barcode = as.character(mcols(frags)$RG), count = 1L)
    setorder(fr, chr, start)
    ftsv <- file.path(WORK, "fragments.tsv")
    fwrite(fr, ftsv, sep = "\t", col.names = FALSE)
    ftgz <- bgzip(ftsv, dest = paste0(ftsv, ".gz"), overwrite = TRUE)
    indexTabix(ftgz, format = "bed"); file.remove(ftsv)
    ts(sprintf("fragments: %s, cells: %s", format(nrow(fr), big.mark = ","),
               format(uniqueN(fr$barcode), big.mark = ",")))
}

# ---- epiAneufinder: parameters copied verbatim from cnv_fullrun.R ----
ts("running epiAneufinder (windowSize=1e6)")
epiAneufinder(input = ftgz, outdir = WORK, blacklist = BL,
              windowSize = 1e6, genome = "BSgenome.Hsapiens.UCSC.hg38",
              exclude = c("chrX", "chrY", "chrM"), minFrags = 1000,
              ncores = 16, k = 4, plotKaryo = FALSE)

# NB: the fragments file is intentionally kept. See the header.
stopifnot(file.exists(res_tsv))
r1 <- fread(res_tsv, nrows = 1)
ts(sprintf("wrote %s", res_tsv))
ts("DONE_RERUN_1MB")
