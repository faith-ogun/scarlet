# Atlas export, step 2: per-state and per-subtype peak activity (PeakMatrix group means, and a CPM companion) and the TSS BEDs. Part of the SCARLET analysis code (12_peak_to_gene_and_contact).
# Paths and the Slurm account are placeholders; see the repository README.
## SCARLET atlas export for contact-aware enhancer-gene scoring
## Task 1: per-group PeakMatrix activity (FULL matrix, not rowMeans)
## Task 3: TSS BEDs (redo, with transcript-level alternative TSSs + symbols)
.libPaths("/path/to/project/R_libs")
suppressMessages({
  library(ArchR); library(data.table); library(SummarizedExperiment); library(GenomicRanges)
})

ATLAS   <- "/path/to/project/scarlet/build/SCARLET_Atlas_full"
OUT     <- "/path/to/project/FERR/atlas_export"
SCRATCH <- "/path/to/project/FERR/work/tmp/archr_readonly"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
setwd(SCRATCH)
addArchRThreads(16)
addArchRGenome("hg38")

cat("=== LOADING (read-only) ===\n"); flush.console()
proj <- loadArchRProject(ATLAS, showLogo = FALSE, force = FALSE)
proj@projectMetadata$outputDirectory <- SCRATCH
cat("outputDirectory:", getOutputDirectory(proj), "\n")
cat("nCells:", nCells(proj), "\n")
stopifnot(nCells(proj) == 511503L)

cd <- getCellColData(proj)
cat("\n--- SubtypeDerived (NA =", sum(is.na(cd$SubtypeDerived)), ") ---\n")
print(sort(table(cd$SubtypeDerived, useNA = "ifany"), decreasing = TRUE))

## ---------------------------------------------------------------- Task 1
ps  <- getPeakSet(proj)
chrlev <- seqlevels(ps)
psKey  <- paste0(as.character(seqnames(ps)), ":", start(ps), "-", end(ps))

export_activity <- function(groupBy, tag) {
  cat("\n=========== getGroupSE PeakMatrix by", groupBy, "===========\n"); flush.console()
  p <- proj
  x <- getCellColData(p, groupBy, drop = TRUE)
  if (any(is.na(x))) {
    cat("dropping", sum(is.na(x)), "cells with NA", groupBy, "\n")
    p <- p[!is.na(x), ]
  }
  t0 <- Sys.time()
  se <- getGroupSE(ArchRProj = p, useMatrix = "PeakMatrix", groupBy = groupBy, divideN = TRUE)
  cat("elapsed:", format(Sys.time() - t0), "\n")
  m  <- assay(se)
  cat("dim(assay):", nrow(m), "x", ncol(m), "\n")
  print(colData(se))

  rd <- as.data.frame(rowData(se))
  cat("rowData cols:", paste(colnames(rd), collapse = ","), "\n")
  if (all(c("seqnames", "start", "end") %in% colnames(rd))) {
    pk <- paste0(as.character(rd$seqnames), ":", rd$start, "-", rd$end)
    src <- "rowData(se)"
  } else {
    stopifnot(nrow(m) == length(psKey)); pk <- psKey; src <- "getPeakSet(proj)"
  }
  cat("peak key source:", src,
      "| setequal to peakSet:", setequal(pk, psKey),
      "| identical order:", identical(pk, psKey), "\n")
  stopifnot(!anyDuplicated(pk), setequal(pk, psKey))

  mm <- as.matrix(m)
  dt <- data.table(peak = pk)
  for (j in seq_len(ncol(mm))) set(dt, j = colnames(mm)[j], value = signif(mm[, j], 6))
  f <- file.path(OUT, sprintf("peak_activity_by_%s.tsv.gz", tag))
  fwrite(dt, f, sep = "\t", compress = "gzip", quote = FALSE)
  cat("wrote", f, "->", nrow(dt), "rows x", ncol(dt), "cols (1 key +", ncol(mm), "groups)\n")

  ## CPM companion: column-scaled to 1e6 so activity is comparable across groups
  cs <- colSums(mm)
  cpm <- sweep(mm, 2, cs, "/") * 1e6
  dt2 <- data.table(peak = pk)
  for (j in seq_len(ncol(cpm))) set(dt2, j = colnames(cpm)[j], value = signif(cpm[, j], 6))
  f2 <- file.path(OUT, sprintf("peak_activity_by_%s_CPM.tsv.gz", tag))
  fwrite(dt2, f2, sep = "\t", compress = "gzip", quote = FALSE)
  cat("wrote", f2, "\n")

  info <- data.table(group = colnames(mm),
                     nCells = as.integer(colData(se)$nCells),
                     colSum_meanFragPerCell = signif(cs, 6),
                     nPeaks_nonzero = as.integer(colSums(mm > 0)))
  setorder(info, -nCells)
  f3 <- file.path(OUT, sprintf("groupinfo_%s.tsv", tag))
  fwrite(info, f3, sep = "\t")
  print(info)
  cat("total cells across groups:", sum(info$nCells), "\n")
  invisible(NULL)
}

export_activity("celltype_v3", "celltype_v3")
export_activity("SubtypeDerived", "SubtypeDerived")

## ---------------------------------------------------------------- Task 3 (redo)
cat("\n=========== TSS export ===========\n")
ga <- getGeneAnnotation(proj)
g  <- ga$genes
mainChr <- paste0("chr", c(1:22, "X", "Y"))

sym  <- setNames(as.character(mcols(g)$symbol), as.character(mcols(g)$gene_id))

## (a) gene-level, one TSS per gene, all main chromosomes, NOT symbol-deduplicated
tp <- ifelse(as.character(strand(g)) == "-", end(g), start(g))
gdt <- data.table(chrom = as.character(seqnames(g)), start0 = as.integer(tp) - 1L,
                  end = as.integer(tp), name = as.character(mcols(g)$symbol),
                  gene_id = as.character(mcols(g)$gene_id), strand = as.character(strand(g)))
gdt <- gdt[chrom %in% mainChr & !is.na(name)]
gdt[, chrom := factor(chrom, levels = mainChr)]; setorder(gdt, chrom, start0)
gdt[, chrom := as.character(chrom)]
cat("gene-level TSS:", nrow(gdt), "rows,", uniqueN(gdt$name), "unique symbols\n")
f1 <- file.path(OUT, "gene_tss.bed")
writeLines(paste0("#", paste(colnames(gdt), collapse = "\t")), f1)
fwrite(gdt, f1, sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE, na = "NA")

## (b) transcript-level: the atlas's OWN ArchR TSS set (alternative TSSs kept)
tss <- ga$TSS
cat("ArchR geneAnnotation$TSS:", length(tss), "positions; mcols:",
    paste(colnames(mcols(tss)), collapse = ","), "\n")
txname <- as.character(mcols(tss)$tx_name)

symTx <- rep(NA_character_, length(tss))
res <- try({
  suppressMessages(library(TxDb.Hsapiens.UCSC.hg38.knownGene))
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
  map <- suppressMessages(AnnotationDbi::select(
    txdb, keys = unique(txname), keytype = "TXNAME", columns = "GENEID"))
  map <- as.data.table(map)[!is.na(GENEID)]
  map <- unique(map, by = "TXNAME")
  e <- map$GENEID[match(txname, map$TXNAME)]
  symTx <- unname(sym[e])
  cat("TxDb TXNAME->GENEID mapped:", sum(!is.na(e)),
      "; of those symbol-resolved:", sum(!is.na(symTx)), "\n")
}, silent = TRUE)
if (inherits(res, "try-error")) cat("TxDb mapping FAILED:\n", as.character(res), "\n")

## fallback for anything unmapped: which gene body contains this TSS
need <- which(is.na(symTx))
if (length(need)) {
  ov <- findOverlaps(tss[need], g, select = "first")
  symTx[need[!is.na(ov)]] <- as.character(mcols(g)$symbol)[ov[!is.na(ov)]]
  cat("gene-body-overlap fallback resolved:", sum(!is.na(ov)), "more\n")
}

tdt <- data.table(chrom = as.character(seqnames(tss)),
                  start0 = start(tss) - 1L, end = end(tss),
                  name = symTx, tx_name = txname, strand = as.character(strand(tss)))
cat("total TSS:", nrow(tdt), "| symbol-resolved:", sum(!is.na(tdt$name)),
    "| unresolved (kept, name=NA):", sum(is.na(tdt$name)), "\n")
tdt <- tdt[chrom %in% mainChr]
tdt[, chrom := factor(chrom, levels = mainChr)]; setorder(tdt, chrom, start0)
tdt[, chrom := as.character(chrom)]
cat("on main chromosomes:", nrow(tdt), "| unique symbols:", uniqueN(tdt$name[!is.na(tdt$name)]), "\n")
pg <- tdt[!is.na(name), .N, by = name]
cat("TSS per gene: median", median(pg$N), " mean", round(mean(pg$N), 2), " max", max(pg$N), "\n")
cat("genes with >1 distinct TSS:", sum(pg$N > 1), "/", nrow(pg), "\n")
f2 <- file.path(OUT, "gene_tss_alltx.bed")
writeLines(paste0("#", paste(colnames(tdt), collapse = "\t")), f2)
fwrite(tdt, f2, sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE, na = "NA")
cat("wrote", f2, "\n")

cat("\nMAIN_DONE\n")
