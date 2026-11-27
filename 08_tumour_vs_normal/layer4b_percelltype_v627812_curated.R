# Layer 4b sensitivity, 27 November 2026: the per-state tumour-versus-normal contrasts with the
# tumour arm restricted to samples of CURATED tumour tissue.
#
#   Rscript layer4b_percelltype_v627812_curated.R <state>      (one state per array task)
#
# WHY. The released contrasts (layer4b_percelltype_v627812.R) take every nucleus outside the normal
# whitelist as the tumour arm, so the five HTAN WUSTL samples of unrecorded tissue (TissueType_curated
# == "Unknown") sit in it: 8,955 of the 85,424 Luminal tumour-arm nuclei. Faith asked for the check
# that excluding them leaves the region sets and their risk enrichment intact (Draft 10 discloses the
# limitation). This script is the released one with ONE change: those five samples are dropped before
# the contrast. Everything else is kept like for like: the saved project, celltype_v3, the normal
# whitelist, the four states, getMarkerFeatures with the same bias terms and test, FDR <= 0.05 and
# |log2FC| >= 1, the same output format. Outputs go to a separate folder; nothing released is touched.
#
# The arm sizes are ASSERTED against the curated counts in Table SM12 before the expensive call,
# so a wrong exclusion stops the job in seconds rather than after two hours.

.libPaths('/path/to/project/R_libs')
suppressMessages({ library(ArchR) })
addArchRThreads(threads = 16); addArchRGenome("hg38"); set.seed(1)

args <- commandArgs(trailingOnly = TRUE)
PAIRED <- c("Basal_Myoepithelial","Luminal","Normal_Epithelium_Mixed","Normal_Myoepithelial")
ct <- if (length(args)) args[1] else stop("give one state: ", paste(PAIRED, collapse=", "))
if (!ct %in% PAIRED) stop("unknown state ", ct)

ATLAS <- "/path/to/project/scarlet/build/SCARLET_Atlas_full"
OUT   <- "/path/to/project/scarlet/analysis/layer4_tumour_normal/outputs/percelltype_v627812_curated"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ts <- function(m) cat("[", format(Sys.time(), "%H:%M:%S"), "]", m, "\n")

# Curated arm sizes (Table SM12; per_cell_cnv_score_v5.csv joined to TissueType_curated)
EXPECT <- list(Luminal = c(76469, 8042), Normal_Myoepithelial = c(12941, 20919),
               Normal_Epithelium_Mixed = c(10982, 46390), Basal_Myoepithelial = c(841, 24740))
UNKNOWN <- c("I_HT384B1", "T_HT384B1", "T_HT514B1", "T_HT517B1", "T_HT545B1")

ts("Loading the saved ArchR project")
proj <- loadArchRProject(ATLAS, showLogo = FALSE)
np <- length(getPeakSet(proj)); nc <- nCells(proj)
if (np != 627812) stop(sprintf("Expected 627,812 peaks, got %d. Refusing to run.", np))
if (nc != 511503) stop(sprintf("Expected 511,503 cells, got %d. Refusing to run.", nc))
cd <- getCellColData(proj)
if (!"celltype_v3" %in% colnames(cd)) stop("celltype_v3 not attached.")
proj$ct3 <- as.character(cd$celltype_v3)

# the whitelist, verbatim from layer4b_percelltype_v627812.R lines 45 to 48
NORMAL_TISSUE <- c("NT_rep1","NT_rep2","Regner_Patient1","Regner_Patient2","Regner_Patient3",
                   "Regner_Patient4","ENCODE_Breast_51F","ENCODE_Breast_53F")
samples <- proj$Sample
NORMAL_TISSUE <- c(NORMAL_TISSUE, grep("^Pool", unique(samples), value=TRUE))
if (!all(UNKNOWN %in% unique(samples))) stop("an Unknown sample is missing from the project")
proj$TissueType <- ifelse(samples %in% NORMAL_TISSUE, "Normal",
                          ifelse(samples %in% UNKNOWN, "Unknown", "Tumour"))

keep <- getCellNames(proj)[proj$ct3 == ct & proj$TissueType != "Unknown"]
p_ct <- proj[keep, ]
tab <- table(p_ct$TissueType)
nt <- as.integer(tab["Tumour"]); nn <- as.integer(tab["Normal"])
cat(sprintf("\n%s: curated Tumour %s / Normal %s (expected %s / %s); unrecorded-tissue nuclei dropped: %s\n",
    ct, format(nt, big.mark=","), format(nn, big.mark=","),
    format(EXPECT[[ct]][1], big.mark=","), format(EXPECT[[ct]][2], big.mark=","),
    format(sum(proj$ct3 == ct & proj$TissueType == "Unknown"), big.mark=",")))
if (nt != EXPECT[[ct]][1] || nn != EXPECT[[ct]][2]) stop("arm sizes do not match the curated counts. Refusing to run.")

e <- min(500, floor(0.8 * nt), nn)
ts(paste("Layer 4b curated:", ct, "effective matched n", e))
m <- getMarkerFeatures(ArchRProj=p_ct, useMatrix="PeakMatrix", groupBy="TissueType",
                       useGroups="Tumour", bgdGroups="Normal",
                       bias=c("TSSEnrichment","log10(nFrags)"), testMethod="wilcoxon", threads=16)
tag <- gsub("[^A-Za-z0-9]","_",ct)
saveRDS(m, file.path(OUT, sprintf("Layer4b_%s_v627812_curated.rds", tag)))
ts("marker result saved")

rd <- SummarizedExperiment::rowData(m)
pk <- paste0(as.character(rd$seqnames), ":", rd$start, "-", rd$end)
l2 <- SummarizedExperiment::assay(m,"Log2FC"); fd <- SummarizedExperiment::assay(m,"FDR")
md <- SummarizedExperiment::assay(m,"MeanDiff")
summ <- list()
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
  write.csv(d, file.path(OUT, sprintf("Layer4b_%s_%s_DARs.csv", tag, side)), row.names=FALSE)
  cat(sprintf("    up in %-8s %8s\n", side, format(nrow(d), big.mark=",")))
  summ[[side]] <- data.frame(celltype=ct, up_in=side, n=nrow(d), n_tumour=nt, n_normal=nn, effective_n=e)
}
write.csv(do.call(rbind, summ), file.path(OUT, sprintf("layer4b_curated_%s_summary.csv", tag)), row.names=FALSE)
ts("Done."); cat("DONE_LAYER4B_CURATED\n")
