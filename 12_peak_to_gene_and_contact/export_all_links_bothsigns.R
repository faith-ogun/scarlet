# Export EVERY peak-to-gene link at the released thresholds, BOTH SIGNS. Part of the SCARLET analysis code (12_peak_to_gene_and_contact).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({library(ArchR); library(data.table); library(SummarizedExperiment)})
addArchRThreads(8); addArchRGenome("hg38"); set.seed(1)
ROOT <- "/path/to/project/scarlet"
OUT  <- file.path(ROOT, "analysis/layer3_peak2gene/outputs")

COR <- 0.45; FDR <- 1e-4; VARQ <- 0.25   # the released thresholds, applied to |r| so both signs keep

proj <- loadArchRProject(file.path(ROOT, "build/SCARLET_Atlas_full"), showLogo = FALSE)
ps <- getPeakSet(proj); np <- length(ps)
stopifnot(np == 627812L, nCells(proj) == 511503L)
cat(sprintf("guards passed: %s peaks, %s cells\n", format(np, big.mark=","), format(nCells(proj), big.mark=",")))
pkey <- paste0(as.character(seqnames(ps)), ":", start(ps), "-", end(ps))

p2g <- metadata(proj@peakSet)$Peak2GeneLinks
stopifnot(!is.null(p2g))
cat(sprintf("stored links: %s, correlation %.4f to %.4f\n", format(nrow(p2g), big.mark=","),
            min(p2g$Correlation, na.rm=TRUE), max(p2g$Correlation, na.rm=TRUE)))

keep <- !is.na(p2g$Correlation) & abs(p2g$Correlation) >= COR & p2g$FDR <= FDR &
        p2g$VarQATAC > VARQ & p2g$VarQRNA > VARQ
lk <- data.table(idxATAC = p2g$idxATAC[keep], idxRNA = p2g$idxRNA[keep],
                 Correlation = p2g$Correlation[keep], FDR = p2g$FDR[keep],
                 VarQATAC = p2g$VarQATAC[keep], VarQRNA = p2g$VarQRNA[keep])
npos <- sum(lk$Correlation > 0); nneg <- sum(lk$Correlation < 0)
cat(sprintf("at released thresholds: %s links, %s positive and %s negative\n",
            format(nrow(lk), big.mark=","), format(npos, big.mark=","), format(nneg, big.mark=",")))

# THE GUARD. The positive side must reproduce the released 67,301 exactly, or the thresholds are not
# The released ones and the negatives cannot be appended to the published set.
if (npos != 67301L) stop(sprintf("positive links are %d, not the released 67,301. Thresholds differ.", npos))
if (nrow(lk) != 69540L) stop(sprintf("total is %d, not the 69,540 recorded for job 5207673.", nrow(lk)))
cat("  guard passed: positive side reproduces the released 67,301, total matches 69,540\n")

gsm <- metadata(p2g)$geneSet
lk[, gene := if (!is.null(gsm)) as.character(mcols(gsm)$name)[idxRNA] else as.character(idxRNA)]
lk[, peak := pkey[idxATAC]]
lk[, sign := ifelse(Correlation > 0, "positive", "negative")]
setcolorder(lk, c("peak","gene","Correlation","FDR","VarQATAC","VarQRNA","sign","idxATAC","idxRNA"))
setorder(lk, -Correlation)

f <- file.path(OUT, "Layer3_peak2gene_links_bothsigns.csv")
fwrite(lk, f)
cat(sprintf("\nwrote %s  (%s rows)\n", f, format(nrow(lk), big.mark=",")))
cat("distinct peaks:", length(unique(lk$peak)), " distinct genes:", length(unique(lk$gene)), "\n")
print(lk[, .(n = .N, median_r = round(median(Correlation),3)), by = sign])
cat("DONE_ALL_LINKS_BOTHSIGNS\n")
