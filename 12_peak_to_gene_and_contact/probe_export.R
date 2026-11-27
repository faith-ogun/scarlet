# Atlas export, step 1: the 627,812-peak BED and the TSS BED, from the atlas loaded read-only. Part of the SCARLET analysis code (12_peak_to_gene_and_contact).
# Paths and the Slurm account are placeholders; see the repository README.
## SCARLET atlas export -- PROBE + Tasks 2 & 3 (peak BED, TSS BED)
## Loads the canonical atlas READ-ONLY, prints diagnostics, writes BEDs.
.libPaths("/path/to/project/R_libs")
suppressMessages({
  library(ArchR); library(data.table); library(SummarizedExperiment); library(GenomicRanges)
})

ATLAS   <- "/path/to/project/scarlet/build/SCARLET_Atlas_full"
OUT     <- "/path/to/project/FERR/atlas_export"
SCRATCH <- "/path/to/project/FERR/work/tmp/archr_readonly"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
setwd(SCRATCH)                     # keep ArchRLogs out of the atlas
addArchRThreads(16)
addArchRGenome("hg38")

cat("=== LOADING (read-only) ===\n"); flush.console()
proj <- loadArchRProject(ATLAS, showLogo = FALSE, force = FALSE)
proj@projectMetadata$outputDirectory <- SCRATCH   # nothing writes back into the atlas
cat("outputDirectory now:", getOutputDirectory(proj), "\n")

cat("\n=== ATLAS IDENTITY ===\n")
cat("nCells:", nCells(proj), "\n")
cat("nSamples:", length(unique(proj$Sample)), "\n")
cd <- getCellColData(proj)
cat("cellColData columns:\n"); print(colnames(cd))

for (v in c("celltype_v3", "Subtype", "CellType", "Dataset", "Platform", "TissueType")) {
  if (v %in% colnames(cd)) {
    x <- cd[[v]]
    cat("\n--- ", v, " (NA = ", sum(is.na(x)), ") ---\n", sep = "")
    print(sort(table(x, useNA = "ifany"), decreasing = TRUE))
  } else cat("\n--- ", v, ": ABSENT ---\n", sep = "")
}

cat("\n=== MATRICES ===\n"); print(getAvailableMatrices(proj))

## ---------------------------------------------------------------- Task 2: peaks
cat("\n=== PEAK SET ===\n")
ps <- getPeakSet(proj)
cat("n peaks:", length(ps), "\n")
cat("mcols:\n"); print(colnames(mcols(ps)))
cat("seqlevels:\n"); print(seqlevels(ps))
cat("width summary:\n"); print(summary(width(ps)))
cat("genome:", unique(genome(ps)), "\n")
if ("peakType" %in% colnames(mcols(ps))) print(table(mcols(ps)$peakType))

pdt <- data.table(
  chrom = as.character(seqnames(ps)),
  start0 = start(ps) - 1L,          # BED is 0-based half-open
  end    = end(ps),
  name   = paste0(as.character(seqnames(ps)), ":", start(ps), "-", end(ps)),
  score  = if ("score" %in% colnames(mcols(ps))) round(mcols(ps)$score, 4) else 0,
  strand = ".",
  peakType    = if ("peakType"    %in% colnames(mcols(ps))) as.character(mcols(ps)$peakType)    else NA_character_,
  nearestGene = if ("nearestGene" %in% colnames(mcols(ps))) as.character(mcols(ps)$nearestGene) else NA_character_,
  distToTSS   = if ("distToTSS"   %in% colnames(mcols(ps))) mcols(ps)$distToTSS                 else NA_integer_,
  GC          = if ("GC"          %in% colnames(mcols(ps))) round(mcols(ps)$GC, 4)              else NA_real_
)
## karyotypic chrom order (chr1..chr22, chrX, chrY), then start
chrlev <- seqlevels(ps)
pdt[, chrom := factor(chrom, levels = chrlev)]
setorder(pdt, chrom, start0)
pdt[, chrom := as.character(chrom)]
stopifnot(!any(is.na(pdt$chrom)), all(pdt$start0 >= 0), all(pdt$end > pdt$start0))
cat("sorted OK; any duplicate name?", anyDuplicated(pdt$name) > 0, "\n")
hdr <- paste0("#", paste(colnames(pdt), collapse = "\t"))
bedf <- file.path(OUT, "scarlet_peaks.bed")
writeLines(hdr, bedf)
fwrite(pdt, bedf, sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE, na = "NA")
cat("wrote", bedf, "rows:", nrow(pdt), "\n")

## ---------------------------------------------------------------- Task 3: TSS
cat("\n=== GENE ANNOTATION ===\n")
ga <- getGeneAnnotation(proj)
cat("names(geneAnnotation):", paste(names(ga), collapse = ","), "\n")
for (n in names(ga)) {
  cat("  ", n, ": n =", length(ga[[n]]),
      " mcols =", paste(colnames(mcols(ga[[n]])), collapse = ","), "\n")
}

## (a) gene-level TSS from the atlas's own gene annotation -- NOT symbol-deduplicated
g <- ga$genes
tssPos <- ifelse(as.character(strand(g)) == "-", end(g), start(g))
gdt <- data.table(
  chrom  = as.character(seqnames(g)),
  start0 = as.integer(tssPos) - 1L,
  end    = as.integer(tssPos),
  name   = as.character(mcols(g)$symbol),
  gene_id = as.character(mcols(g)$gene_id),
  strand = as.character(strand(g))
)
gdt <- gdt[!is.na(name) & !is.na(chrom)]
gdt[, chrom := factor(chrom, levels = intersect(chrlev, unique(chrom)))]
gdt <- gdt[!is.na(chrom)]
setorder(gdt, chrom, start0)
gdt[, chrom := as.character(chrom)]
cat("gene-level TSS rows:", nrow(gdt), " unique symbols:", uniqueN(gdt$name), "\n")
f1 <- file.path(OUT, "gene_tss.bed")
writeLines(paste0("#", paste(colnames(gdt), collapse = "\t")), f1)
fwrite(gdt[, .(chrom, start0, end, name, gene_id, strand)], f1,
       sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE, na = "NA")

## (b) transcript-level TSS (alternative TSSs) from TxDb, symbols joined via Entrez
ok <- requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)
cat("TxDb available:", ok, "\n")
if (ok) {
  suppressMessages(library(TxDb.Hsapiens.UCSC.hg38.knownGene))
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
  cat("TxDb metadata:\n"); print(head(GenomicFeatures::metadata(txdb), 12))
  tx <- GenomicFeatures::transcripts(txdb, columns = c("tx_name", "gene_id"))
  tx <- keepSeqlevels(tx, intersect(chrlev, seqlevels(tx)), pruning.mode = "coarse")
  tp <- ifelse(as.character(strand(tx)) == "-", end(tx), start(tx))
  eg <- vapply(mcols(tx)$gene_id, function(z) if (length(z) == 0) NA_character_ else as.character(z[1]),
               character(1))
  sym <- setNames(as.character(mcols(g)$symbol), as.character(mcols(g)$gene_id))
  tdt <- data.table(
    chrom  = as.character(seqnames(tx)),
    start0 = as.integer(tp) - 1L,
    end    = as.integer(tp),
    name   = unname(sym[eg]),
    tx_name = as.character(mcols(tx)$tx_name),
    gene_id = eg,
    strand  = as.character(strand(tx))
  )
  cat("transcripts total:", nrow(tdt),
      " with Entrez:", sum(!is.na(tdt$gene_id)),
      " with symbol:", sum(!is.na(tdt$name)), "\n")
  tdt <- tdt[!is.na(name)]
  tdt <- unique(tdt, by = c("chrom", "start0", "name", "strand"))   # collapse identical TSS positions
  tdt[, chrom := factor(chrom, levels = intersect(chrlev, unique(chrom)))]
  setorder(tdt, chrom, start0)
  tdt[, chrom := as.character(chrom)]
  cat("transcript-level unique TSS rows:", nrow(tdt),
      " unique symbols:", uniqueN(tdt$name),
      " median TSS/gene:", median(tdt[, .N, by = name]$N), "\n")
  f2 <- file.path(OUT, "gene_tss_alltx.bed")
  writeLines(paste0("#", paste(colnames(tdt), collapse = "\t")), f2)
  fwrite(tdt, f2, sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE, na = "NA")
  cat("wrote", f2, "\n")
}

cat("\nPROBE_DONE\n")
