# Full-compartment CNV: run epiAneufinder on ONE tumour sample (per job-array task). Part of the SCARLET analysis code (04_copy_number).
# Paths and the Slurm account are placeholders; see the repository README.

args   <- commandArgs(trailingOnly = TRUE)
SAMPLE <- args[1]
stopifnot(nzchar(SAMPLE))

.libPaths("/path/to/project/R_libs")
suppressMessages({ library(ArchR); library(epiAneufinder); library(Rsamtools)
                   library(GenomicRanges); library(data.table) })
addArchRThreads(16); addArchRGenome("hg38")
source(file.path(Sys.getenv("SCARLET_ROOT", "/path/to/scarlet"),
                 "config", "scarlet_paths.R"))
ts <- function(m) cat("[", format(Sys.time(), "%H:%M:%S"), SAMPLE, "]", m, "\n")

# Write to CNV_OUTW ($HOME on MeluXina; /project is quota-full). Local runs default to the repo outputs.
OUTBASE <- Sys.getenv("CNV_OUTW", file.path(ANALYSIS, "cnv_malignancy", "outputs"))
WORK <- file.path(OUTBASE, SAMPLE)
res_tsv <- file.path(WORK, "epiAneufinder_results", "results_table.tsv")
if (file.exists(res_tsv)) { ts("already done, skipping"); quit(save="no", status=0) }
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)

BL <- file.path(ANALYSIS, "cnv_malignancy", "reference", "hg38-blacklist.v2.bed")
stopifnot(file.exists(BL))

arrow <- file.path(ATLAS, "ArrowFiles", paste0(SAMPLE, ".arrow"))
stopifnot(file.exists(arrow))

ts("exporting fragments")
frags <- getFragmentsFromArrow(ArrowFile = arrow, cellNames = NULL)
fr <- data.table(chr = as.character(seqnames(frags)), start = start(frags) - 1L,
                 end = end(frags), barcode = as.character(mcols(frags)$RG), count = 1L)
setorder(fr, chr, start)
ftsv <- file.path(WORK, "fragments.tsv")
fwrite(fr, ftsv, sep = "\t", col.names = FALSE)
ftgz <- bgzip(ftsv, dest = paste0(ftsv, ".gz"), overwrite = TRUE)
indexTabix(ftgz, format = "bed"); file.remove(ftsv)
ts(sprintf("fragments: %s, cells: %s", format(nrow(fr), big.mark=","),
           format(uniqueN(fr$barcode), big.mark=",")))

ts("running epiAneufinder (windowSize=1e6)")
epiAneufinder(input = ftgz, outdir = WORK, blacklist = BL,
              windowSize = 1e6, genome = "BSgenome.Hsapiens.UCSC.hg38",
              exclude = c("chrX","chrY","chrM"), minFrags = 1000,
              ncores = 16, k = 4, plotKaryo = FALSE)

# free disk: the fragments file is large and not needed after the run
file.remove(ftgz); file.remove(paste0(ftgz, ".tbi"))
ts("DONE_SAMPLE")
