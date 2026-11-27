# Per-subtype pseudobulk coverage bigWigs (ArchR getGroupBW, ReadsInTSS-normalised, 100 bp tiles) for the
# locus track panels (Figure 9e and Figure S25), and gene models in three windows. Read-only on the
# atlas: ArchR's output directory is redirected to $HOME. Part of the SCARLET analysis code (figures).
# Paths are placeholders; see the repository README. The builders read the bigWigs from
# <ROOT>/writing/figures/gtracks_data/<subtype>.bw: copy GroupBigWigs/Subtype/ there.
suppressMessages({library(ArchR); library(GenomicRanges)})
addArchRThreads(12)
OUT <- file.path(Sys.getenv("HOME"), "scarlet_gtracks"); dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
proj <- loadArchRProject("/path/to/project/scarlet/atlas", force=TRUE, showLogo=FALSE)
proj@projectMetadata$outputDirectory <- OUT
cc <- getCellColData(proj)
if (!"Subtype" %in% colnames(cc)) {
  m <- read.csv(file.path(OUT,"per_sample_metadata.csv"))
  s2sub <- setNames(as.character(m$Subtype), m$Sample); s2tis <- setNames(as.character(m$TissueType), m$Sample)
  samp <- as.character(cc$Sample); sub <- s2sub[samp]
  empty <- is.na(sub) | sub==""
  sub[empty] <- ifelse(s2tis[samp][empty] %in% "Normal", "Normal", "Unknown")
  proj <- addCellColData(proj, data=as.character(sub), name="Subtype", cells=rownames(cc), force=TRUE)
}
cat("Subtype counts:\n"); print(table(getCellColData(proj)$Subtype))
getGroupBW(proj, groupBy="Subtype", normMethod="ReadsInTSS", tileSize=100)
cat("bigWigs ->", file.path(OUT,"GroupBigWigs","Subtype"), "\n")
# gene models within the three flagship windows (hg38)
g <- getGenes(proj)
wins <- GRanges(c("chr17","chr14","chr12"),
                IRanges(c(39650000,37560000,52490000), c(39760000,37620000,52545000)),
                locus=c("ERBB2","FOXA1","KRT5"))
gi <- g[queryHits(findOverlaps(g, wins))]
write.csv(as.data.frame(gi)[,c("seqnames","start","end","strand","symbol")],
          file.path(OUT,"gtrack_genes.csv"), row.names=FALSE)
cat("DONE gtrack_genes.csv\n")
