#!/usr/bin/env Rscript
# Gene models for the CDYL2 locus panel (Figure S25), cached beside this script so the panel builder
# needs no R at render time. Part of the SCARLET analysis code (figures). Paths are placeholders;
# see the repository README.
#
# The annotation has to be the one the distances were measured against, or the gene row and the
# panel's distances would come from two annotations and could disagree. Distances are measured
# against build/annotation_rna/outputs/gene_tss.csv; ArchR's geneAnnoHg38 reproduces every TSS in
# the window, so it is the same annotation with the gene bodies and strands the TSS table drops. The
# check below stops the script rather than writing a file that disagrees.
suppressMessages(library(ArchR))

ROOT  <- "/path/to/scarlet"
CHROM <- "chr16"; A <- 80450000; B <- 80900000
HERE  <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
OUT   <- file.path(HERE, "gtrack_genes_cdyl2.csv")

g <- geneAnnoHg38$genes
w <- g[seqnames(g) == CHROM & start(g) < B & end(g) > A]
df <- data.frame(chrom = CHROM, start = start(w), end = end(w),
                 strand = as.character(strand(w)), symbol = mcols(w)$symbol,
                 stringsAsFactors = FALSE)
df <- df[order(df$start), ]
df$tss <- ifelse(df$strand == "+", df$start, df$end)

ref <- read.csv(file.path(ROOT, "build/annotation_rna/outputs/gene_tss.csv"),
                stringsAsFactors = FALSE)
ref <- ref[ref$chr == CHROM & ref$tss >= A & ref$tss <= B, ]
m <- merge(df, ref, by.x = "symbol", by.y = "symbol", suffixes = c("", ".ref"))
bad <- m[m$tss != m$tss.ref, ]
if (nrow(bad) > 0) {
  print(bad)
  stop("ArchR geneAnnoHg38 disagrees with build/annotation_rna/outputs/gene_tss.csv on the TSS ",
       "of ", nrow(bad), " gene(s) in this window; the gene row would contradict panel f")
}
cat(sprintf("TSS check: %d of %d genes cross-checked against gene_tss.csv, all agree\n",
            nrow(m), nrow(df)))

write.csv(df, OUT, row.names = FALSE, quote = TRUE)
cat(sprintf("wrote %s  (%d genes)\n", OUT, nrow(df)))
print(df)
