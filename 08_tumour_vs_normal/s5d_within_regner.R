# Section 5d: the WITHIN-REGNER control, which is the blocker on section 5's positive half. Part of the SCARLET analysis code (08_tumour_vs_normal).
# Paths and the Slurm account are placeholders; see the repository README.

.libPaths('/path/to/project/R_libs')
suppressMessages({ library(ArchR); library(data.table) })
addArchRThreads(threads = 16); addArchRGenome("hg38"); set.seed(1)

ROOT  <- "/path/to/project/scarlet"
ATLAS <- file.path(ROOT, "build/SCARLET_Atlas_full")
OUT   <- file.path(ROOT, "analysis/reactivation/outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ts <- function(m) cat("[", format(Sys.time(), "%H:%M:%S"), "]", m, "\n")

if (!dir.exists(ATLAS)) stop("atlas not found at ", ATLAS)
ts("Loading the saved ArchR project")
proj <- loadArchRProject(ATLAS, showLogo = FALSE)
np <- length(getPeakSet(proj)); nc <- nCells(proj)
if (np != 627812) stop(sprintf("Expected 627,812 peaks, got %d. Refusing to run.", np))
if (nc != 511503) stop(sprintf("Expected 511,503 cells, got %d. Refusing to run.", nc))
cd <- getCellColData(proj)
if (!"celltype_v3" %in% colnames(cd)) stop("celltype_v3 not attached.")

# The SAME normal-sample list layer4b_percelltype_v627812.R line 47 uses, so the tissue call
# here cannot drift from the one the published Layer 4b sets were built on
NORMAL_TISSUE <- c("NT_rep1","NT_rep2","Regner_Patient1","Regner_Patient2","Regner_Patient3",
                   "Regner_Patient4","ENCODE_Breast_51F","ENCODE_Breast_53F")
samples <- as.character(proj$Sample)
NORMAL_TISSUE <- c(NORMAL_TISSUE, grep("^Pool", unique(samples), value = TRUE))
tissue <- ifelse(samples %in% NORMAL_TISSUE, "Normal", "Tumour")
ct <- as.character(cd$celltype_v3)
ds <- as.character(cd$Dataset)

CT <- c("Luminal", "Normal_Myoepithelial")
sel <- ds == "Regner2025" & ct %in% CT
cat(sprintf("\nRegner nuclei in the two cell types: %s\n", format(sum(sel), big.mark = ",")))
print(table(ct[sel], tissue[sel]))
if (sum(sel) < 20000) stop("far fewer Regner nuclei than expected; refusing to run")

# both arms must exist inside Regner for each cell type, or the control is not a control
for (k in CT) {
  n_n <- sum(sel & ct == k & tissue == "Normal")
  n_t <- sum(sel & ct == k & tissue == "Tumour")
  cat(sprintf("  %-24s normal %6s  tumour %6s\n", k,
              format(n_n, big.mark = ","), format(n_t, big.mark = ",")))
  if (n_n < 50 || n_t < 50) stop(sprintf("%s is below the 50-per-arm floor inside Regner", k))
}

grp <- rep(NA_character_, length(samples))
grp[sel] <- paste0(ct[sel], "__", tissue[sel], "__", samples[sel])
proj$s5dgrp <- grp
tab <- table(grp)
cat(sprintf("\n%d sample-by-celltype-by-tissue groups\n", length(tab)))
print(sort(tab, decreasing = TRUE))

p_reg <- proj[!is.na(proj$s5dgrp), ]
ts(sprintf("subset to %s Regner nuclei, ALL of which are used",
           format(nCells(p_reg), big.mark = ",")))

ts("getGroupSE over sample-by-celltype-by-tissue")
se <- getGroupSE(ArchRProj = p_reg, useMatrix = "PeakMatrix", groupBy = "s5dgrp",
                 divideN = TRUE, scaleTo = 10000)
M <- SummarizedExperiment::assay(se)
ts(sprintf("group matrix: %d peaks x %d groups", nrow(M), ncol(M)))

# scale each group to its own total so a deeply sequenced sample cannot dominate a difference
Mn <- sweep(M, 2, pmax(colSums(M), 1), "/") * 1e6
L  <- log1p(Mn)
rd <- SummarizedExperiment::rowData(se)
d <- data.table(seqnames = as.character(rd$seqnames), idx = rd$idx,
                start = rd$start, end = rd$end)
for (cn in colnames(L)) d[[cn]] <- as.numeric(L[, cn])
fwrite(d, file.path(OUT, "s5d_regner_group_means.csv"))
ts("wrote s5d_regner_group_means.csv")

# cell count per group, so the local step can drop thin samples in the open rather than silently
cnt <- data.table(group = names(tab), n = as.integer(tab))
fwrite(cnt, file.path(OUT, "s5d_regner_group_counts.csv"))
ts("wrote s5d_regner_group_counts.csv")
ts("done")
