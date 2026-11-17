# Layer 4b, per-cell-type tumour versus normal, RE-RUN on the released atlas. Part of the SCARLET analysis code (08_tumour_vs_normal).
# Paths and the Slurm account are placeholders; see the repository README.

.libPaths('/path/to/project/R_libs')
suppressMessages({ library(ArchR) })
addArchRThreads(threads = 16); addArchRGenome("hg38"); set.seed(1)

ATLAS <- "/path/to/project/scarlet/build/SCARLET_Atlas_full"
OUT   <- "/path/to/project/scarlet/analysis/layer4_tumour_normal/outputs/percelltype_v627812"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ts <- function(m) cat("[", format(Sys.time(), "%H:%M:%S"), "]", m, "\n")
MIN_PER_ARM <- 50     # the floor layer4.R used

ts("Loading the saved ArchR project")
proj <- loadArchRProject(ATLAS, showLogo = FALSE)
np <- length(getPeakSet(proj)); nc <- nCells(proj)
ts(sprintf("peakSet %s peaks, %s cells", format(np, big.mark=","), format(nc, big.mark=",")))
if (np != 627812) stop(sprintf("Expected 627,812 peaks, got %d. Refusing to run.", np))
if (nc != 511503) stop(sprintf("Expected 511,503 cells, got %d. Refusing to run.", nc))
cd <- getCellColData(proj)
if (!"celltype_v3" %in% colnames(cd)) stop("celltype_v3 not attached. Refusing to use the v2 map.")
proj$ct3 <- as.character(cd$celltype_v3)

NORMAL_TISSUE <- c("NT_rep1","NT_rep2","Regner_Patient1","Regner_Patient2","Regner_Patient3",
                   "Regner_Patient4","ENCODE_Breast_51F","ENCODE_Breast_53F")
samples <- proj$Sample
NORMAL_TISSUE <- c(NORMAL_TISSUE, grep("^Pool", unique(samples), value=TRUE))
proj$TissueType <- ifelse(samples %in% NORMAL_TISSUE, "Normal", "Tumour")
cat("\nTissueType:\n"); print(table(proj$TissueType))

# The epithelial restriction layer4.R applied before the per-cell-type loop.
EPITHELIAL <- c("Basal_like_EMT","Basal_Myoepithelial","HER2_Epithelial","HER2_Luminal",
                "Luminal","Luminal_AR_high","Luminal_Proliferating","Luminal_TamR",
                "Normal_Epithelium_Mixed","Normal_Myoepithelial")
epi_cells <- getCellNames(proj)[proj$ct3 %in% EPITHELIAL]
proj_epi  <- proj[epi_cells, ]
cat("\nEpithelial cells:", format(nCells(proj_epi), big.mark=","), "\n")
tab <- table(proj_epi$ct3, proj_epi$TissueType)
cat("\nepithelial celltype_v3 by TissueType:\n"); print(tab)

# The four contrasts layer4.R ran, kept as they were.
PAIRED <- c("Basal_Myoepithelial","Luminal","Normal_Epithelium_Mixed","Normal_Myoepithelial")
qualify <- rownames(tab)[tab[,"Tumour"] >= MIN_PER_ARM & tab[,"Normal"] >= MIN_PER_ARM]
extra <- setdiff(qualify, PAIRED)
cat("\nrunning the original four:", paste(PAIRED, collapse=", "), "\n")
if (length(extra))
  cat("NOTE: these epithelial types also clear the", MIN_PER_ARM, "floor and are NOT run,\n",
      "     because doing so would change the analysis rather than re-run it:",
      paste(extra, collapse=", "), "\n")
writeLines(c(paste("run:", paste(PAIRED, collapse=",")),
             paste("qualify_not_run:", paste(extra, collapse=","))),
           file.path(OUT, "layer4b_v627812_manifest.txt"))

# ArchR matches background without replacement and caps at min(500, 0.8 * nForeground), so the
# Effective n per arm is not the raw group size. Report it, and flag anything under the 500 the
# Methods describes, exactly as the Luminal-HER2 arm is flagged in Layer 1a.
eff <- function(nt, nn) min(500, floor(0.8 * nt), nn)

results <- list(); summ <- list()
for (ct in PAIRED) {
  nt <- tab[ct,"Tumour"]; nn <- tab[ct,"Normal"]
  if (nt < MIN_PER_ARM || nn < MIN_PER_ARM) {
    cat("  SKIP", ct, sprintf("(Tumour %d, Normal %d, below the floor)\n", nt, nn)); next
  }
  e <- eff(nt, nn)
  ts(paste("Layer 4b:", ct))
  cat(sprintf("  %s: Tumour %s / Normal %s, effective matched n ~%d%s\n", ct,
      format(nt, big.mark=","), format(nn, big.mark=","), e,
      if (e < 500) "   BELOW the 500-nucleus cap: descriptive, not a manuscript number" else ""))
  cells <- getCellNames(proj_epi)[proj_epi$ct3 == ct]
  p_ct  <- proj_epi[cells, ]
  m <- getMarkerFeatures(ArchRProj=p_ct, useMatrix="PeakMatrix", groupBy="TissueType",
                         useGroups="Tumour", bgdGroups="Normal",
                         bias=c("TSSEnrichment","log10(nFrags)"), testMethod="wilcoxon", threads=16)
  results[[ct]] <- m
  saveRDS(m, file.path(OUT, sprintf("Layer4b_%s_v627812.rds", gsub("[^A-Za-z0-9]","_",ct))))

  rd <- SummarizedExperiment::rowData(m)
  pk <- paste0(as.character(rd$seqnames), ":", rd$start, "-", rd$end)
  l2 <- SummarizedExperiment::assay(m,"Log2FC"); fd <- SummarizedExperiment::assay(m,"FDR")
  md <- SummarizedExperiment::assay(m,"MeanDiff")
  # Filenames match recount_dars_627812.py's parse rule Layer4b_{ct}_(Tumour|Normal)_DARs, and the
  # Normal side is NEGATED so its Log2FC is positive, matching every released reverse-direction file.
  for (side in c("Tumour","Normal")) {
    up <- side == "Tumour"
    sel <- !is.na(fd[,1]) & !is.na(l2[,1]) & fd[,1] <= 0.05 & (if (up) l2[,1] >= 1 else l2[,1] <= -1)
    d <- data.frame(seqnames=as.character(rd$seqnames)[sel], idx=rd$idx[sel],
                    start=rd$start[sel], end=rd$end[sel],
                    Log2FC = if (up) as.numeric(l2[sel,1]) else -as.numeric(l2[sel,1]),
                    FDR = as.numeric(fd[sel,1]),
                    MeanDiff = if (up) as.numeric(md[sel,1]) else -as.numeric(md[sel,1]),
                    peak=pk[sel])
    d <- d[order(-d$Log2FC), ]
    write.csv(d, file.path(OUT, sprintf("Layer4b_%s_%s_DARs.csv",
              gsub("[^A-Za-z0-9]","_",ct), side)), row.names=FALSE)
    cat(sprintf("    up in %-8s %8s\n", side, format(nrow(d), big.mark=",")))
    summ[[paste(ct,side)]] <- data.frame(celltype=ct, up_in=side, n=nrow(d),
                                         n_tumour=nt, n_normal=nn, effective_n=e,
                                         below_500_cap=e < 500)
  }
}
write.csv(do.call(rbind, summ), file.path(OUT, "layer4b_v627812_summary.csv"), row.names=FALSE)
ts("Done."); cat("DONE_LAYER4B_V627812\n")
