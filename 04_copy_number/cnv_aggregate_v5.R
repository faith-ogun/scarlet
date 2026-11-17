# Aggregate per-sample epiAneufinder results on annotation v3 labels, v5 input set. Part of the SCARLET analysis code (04_copy_number).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({ library(data.table); library(ggplot2) })
source(file.path(Sys.getenv("SCARLET_ROOT", "/path/to/scarlet"), "config", "scarlet_paths.R"))
CNV  <- file.path(ANALYSIS, "cnv_malignancy"); PL <- file.path(CNV,"Plots"); OUT <- file.path(CNV,"outputs")
OUTW <- Sys.getenv("CNV_OUTW", OUT); dir.create(OUTW, recursive=TRUE, showWarnings=FALSE)
dir.create(PL, showWarnings=FALSE, recursive=TRUE)

ann <- fread(file.path(SCARLET_ROOT, "build", "annotation_rna", "outputs", "cell_annotations.csv"))
ct_lookup <- setNames(ann$celltype_v3, ann$cell)
MALIG   <- c("Luminal","Luminal_Proliferating","Luminal_AR_high","Luminal_TamR","Basal_like_EMT","HER2_Epithelial","HER2_Luminal")
NORMEPI <- c("Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial")
IMMUNE  <- c("CD4_T","CD8_T","Treg","NK","B_cell","Plasma","DC","Mast","Cycling_T","Monocyte","Macrophage")
STROMAL <- c("Stromal_CAF","Endothelial")
grp_of <- function(ct) fifelse(ct %in% MALIG,"malignant_epi",
                       fifelse(ct %in% NORMEPI,"normal_epi",
                       fifelse(ct %in% IMMUNE,"immune",
                       fifelse(ct %in% STROMAL,"stromal","exclude"))))

# ---- the v5 input set: DISCOVERED, not frozen ----
# WHY THIS CHANGED. v4 read a 52-line `cnv_samples.txt` plus one gap-fill sample, so every table
# Asserted "nothing at this level is stale" while the aggregates underneath it were still 53.
# Freezing the list is what let that happen, so the list is now derived from what actually has an
# epiAneufinder state matrix on disk. A sample that gets scored later is picked up automatically.
#
# CORRECTED 10 October 2026. This comment used to read: "18 of the 87 scored samples have no state
# matrix: the ENCODE_Breast pair and the Pool* libraries, which are the NORMAL libraries
# epiAneufinder was never run on ... the CNV panels describe the tumour-bearing samples." THAT IS
# WRONG, and left standing it would have been copied into a figure legend as a scope caveat that
# script's own v5 run produced 76 pseudobulk columns, and exactly 76 of the 87 samples clear the
# >=20 malignant_epi bar at line 113, whereas dropping the supposed 18 would give 64; and the v5
# single-cell meta came to 5,783 rows, which the 40/18/18 cap only reaches with all 87 samples in.
# What IS true is that the normal libraries contribute no malignant-epithelial pseudobulk column,
# which is an inclusion criterion, not an absence of data.
dirs <- list.dirs(OUT, recursive = FALSE, full.names = FALSE)
dirs <- dirs[file.exists(file.path(OUT, dirs, "epiAneufinder_results", "results_table.tsv"))]
DIRMAP  <- c(I_HT374B1 = "I_HT374B1_1MB")
dir_of  <- function(s) if (s %in% names(DIRMAP)) DIRMAP[[s]] else s
# the 1 Mb re-run supersedes the 100 kb directory, so keep the redirect and drop the shadowed name
samples <- setdiff(dirs, unname(DIRMAP))
samples <- unique(c(samples, names(DIRMAP)))
cat("v5 input samples (discovered):", length(samples), "\n")
cat("redirected:", paste(sprintf("%s -> %s", names(DIRMAP), unname(DIRMAP)), collapse=", "), "\n")
cat("source: epiAneufinder state matrices present under outputs/\n\n")

percell <- list(); binsum <- list(); ok <- 0
for (s in samples) {
    f <- file.path(OUT, dir_of(s), "epiAneufinder_results", "results_table.tsv")
    if (!file.exists(f)) { cat("MISSING:", s, "->", f, "\n"); next }
    r <- fread(f); ok <- ok + 1
    coordkey <- paste0(r$seq, ":", r$start)
    cells <- setdiff(names(r), c("seq","start","end")); ids <- sub("^cell-","",cells)
    ct <- unname(ct_lookup[ids]); g <- grp_of(ct)
    M <- as.matrix(r[, ..cells])
    keep <- which(g != "exclude")
    if(length(keep)) percell[[s]] <- data.table(cell=ids[keep], sample=s, CellType=ct[keep], group=g[keep],
                                                 aneuploidy = colMeans(M[,keep,drop=FALSE] != 1, na.rm=TRUE))
    for (gg in c("malignant_epi","normal_epi","immune")) {
        j <- which(g == gg); if (!length(j)) next
        binsum[[paste(s,gg)]] <- data.table(coordkey=coordkey, group=gg,
                                             s_state=rowSums(M[,j,drop=FALSE], na.rm=TRUE), n=length(j))
    }
}
cat("samples aggregated:", ok, "of", length(samples), "\n")
pc <- rbindlist(percell)
fwrite(pc, file.path(OUTW, "per_cell_aneuploidy_allsamples_v5.csv"))

# ---- VERIFY: no untouched sample's per-cell aneuploidy moved ----
oldf <- file.path(OUT, "per_cell_aneuploidy_allsamples_v3.csv")
old <- if (file.exists(oldf)) fread(oldf) else NULL
cat("\n=== VERIFICATION vs per_cell_aneuploidy_allsamples_v3.csv ===\n")
# The v3 table is in _deprecated/ and is not expected to be here. The whole block is a regression
# check against the previous build, not a dependency, so it is skipped rather than fatal when the
# comparator is absent. Leaving it unguarded is what failed job 5285559 AFTER a clean 87-of-87
# aggregation, which would have wasted the run.
if (is.null(old)) {
    cat("v3 comparator not present at", oldf, "- skipping the regression check.\n")
    cat("v5 rows:", format(nrow(pc), big.mark=","), "\n")
} else {
cat(sprintf("v3 rows: %s | v5 rows: %s | net %+d\n",
            format(nrow(old), big.mark=","), format(nrow(pc), big.mark=","), nrow(pc)-nrow(old)))
TOUCHED <- c("I_HT374B1","T_HT497B1")
cmp <- merge(pc[!sample %in% TOUCHED, .(cell, new=aneuploidy)],
             old[!sample %in% TOUCHED, .(cell, prev=aneuploidy)], by="cell")
maxd <- max(abs(cmp$new - cmp$prev), na.rm=TRUE)
cat(sprintf("untouched cells compared: %s | max |delta| = %.3e | exactly zero: %s\n",
            format(nrow(cmp), big.mark=","), maxd, maxd == 0))
stopifnot(nrow(cmp) > 0, maxd < 1e-12)
cat("PASS: every untouched sample's per-cell aneuploidy reproduces v3.\n")
cat(sprintf("cells only in v3: %s | cells only in v5: %s\n",
            format(length(setdiff(old$cell, pc$cell)), big.mark=","),
            format(length(setdiff(pc$cell, old$cell)), big.mark=",")))
}

# ---- immune-null threshold, re-derived exactly as v3 did ----
# `thr` is the live quantity and is always computed. thr_old is a comparison against a v3 file
# that lives in _deprecated/ and is normally absent, so it is reported only when present.
thr <- as.numeric(quantile(pc[group=="immune", aneuploidy], 0.99, na.rm=TRUE))
pc[, malignant := aneuploidy > thr]
if (is.null(old)) {
  cat(sprintf("\nimmune-null 99th pct aneuploidy threshold, v5 = %.5f (n=%d)\n",
              thr, pc[group=="immune",.N]))
} else {
  thr_old <- as.numeric(quantile(old[group=="immune", aneuploidy], 0.99, na.rm=TRUE))
  cat(sprintf("\nimmune-null 99th pct aneuploidy threshold: v3 = %.5f (n=%d) -> v5 = %.5f (n=%d)\n",
              thr_old, old[group=="immune",.N], thr, pc[group=="immune",.N]))
}

summ <- pc[, .(n=.N, mean_aneuploidy=round(mean(aneuploidy),3), pct_aneuploid=round(100*mean(malignant),1)),
            by=group][order(-pct_aneuploid)]
cat("\n=== aneuploidy / malignant-call rate by group (v5) ===\n"); print(summ)
cat("\n--- the same table from v3, for comparison ---\n")
if (file.exists(file.path(OUT, "cnv_malignancy_summary_by_group_v3.csv"))) print(fread(file.path(OUT, "cnv_malignancy_summary_by_group_v3.csv"))) else cat("  (no v3 comparator present)\n")
fwrite(summ, file.path(OUTW, "cnv_malignancy_summary_by_group_v5.csv"))

bt <- pc[group=="malignant_epi", .(n=.N, pct_aneuploid=round(100*mean(malignant),1)), by=CellType][order(-n)]
cat("\n=== % aneuploid within each malignant epithelial cell type (v4) ===\n"); print(bt)
if (file.exists(file.path(OUT, "cnv_aneuploid_by_celltype_v3.csv"))) print(fread(file.path(OUT, "cnv_aneuploid_by_celltype_v3.csv"))) else cat("  (no v3 comparator present)\n")
fwrite(bt, file.path(OUTW, "cnv_aneuploid_by_celltype_v5.csv"))

# ---- diagnostic only: normal_epi restricted to the CNV gate (no file written) ----
gatef <- file.path(OUT, "normal_epi_gate_v5.csv")
if (file.exists(gatef)) {
    gate <- fread(gatef)
    gl <- setNames(as.character(gate$normal_epi_diploid), gate$cell)
    pc[, nem := CellType == "Normal_Epithelium_Mixed"]
    pc[, gatev := gl[cell]]
    cat("\n=== diagnostic: Normal_Epithelium_Mixed cells by gate verdict (v4) ===\n")
    print(pc[nem == TRUE, .(n=.N, mean_aneuploidy=round(mean(aneuploidy),3),
                            pct_aneuploid=round(100*mean(malignant),1)), by=gatev][order(gatev)])
    cat("\nnormal_epi compartment with Normal_Epithelium_Mixed gated to diploid-TRUE only:\n")
    print(pc[group=="normal_epi" & (nem == FALSE | gatev == "TRUE"),
             .(n=.N, mean_aneuploidy=round(mean(aneuploidy),3),
               pct_aneuploid=round(100*mean(malignant),1))])
    pc[, c("nem","gatev") := NULL]
}

# ---- pseudobulk CN profile ----
bs <- rbindlist(binsum)
prof <- bs[, .(mean_state = sum(s_state)/sum(n)), by=.(coordkey, group)]
prof[, c("seq","start") := tstrsplit(coordkey, ":", fixed=TRUE)][, start := as.numeric(start)]
prof[, seq := factor(seq, levels=paste0("chr",1:22))]; prof <- prof[!is.na(seq)][order(seq,start)]
chrlen <- prof[, .(mx=max(start)), by=seq][order(seq)]; chrlen[, off := cumsum(c(0, head(mx,-1)))]
prof <- merge(prof, chrlen[,.(seq,off)], by="seq"); prof[, gpos := (start+off)/1e6]
fwrite(prof, file.path(OUTW, "atlas_pseudobulk_profile_v5.csv"))
cat(sprintf("\npseudobulk profile bins: %s (v3 file had %s)\n",
            format(uniqueN(prof$coordkey), big.mark=","),
            if (file.exists(file.path(OUT,"atlas_pseudobulk_profile_v3.csv")))
              format(uniqueN(fread(file.path(OUT,"atlas_pseudobulk_profile_v3.csv"))$coordkey), big.mark=",")
            else "n/a"))

pA <- ggplot(prof, aes(gpos, mean_state, colour=group)) + geom_line(linewidth=0.4) +
  scale_colour_manual(values=c(malignant_epi="#C8102E", normal_epi="#2E7D32", immune="#1A2744")) +
  geom_vline(data=chrlen, aes(xintercept=off/1e6), colour="grey85", linewidth=0.2) +
  theme_classic(base_size=12) + labs(x="genome position (Mb, chr1->22)", y="mean CN state (1=diploid)",
       title="Atlas-wide pseudobulk copy-number (v4): malignant vs normal epithelial vs immune")
ggsave(file.path(PL,"CNV_atlas_pseudobulk_profile_v4.pdf"), pA, width=13, height=4.5)

pB <- ggplot(pc[group %in% c("malignant_epi","normal_epi","immune")], aes(group, aneuploidy, fill=group)) +
  geom_violin(scale="width") + geom_boxplot(width=0.12, outlier.size=0.2) +
  geom_hline(yintercept=thr, linetype="dashed", colour="red") +
  scale_fill_manual(values=c(malignant_epi="#C8102E", normal_epi="#2E7D32", immune="#1A2744")) +
  theme_classic(base_size=12) + theme(legend.position="none") +
  labs(y="genome-wide aneuploidy", title="Per-cell aneuploidy by compartment (v4; red = malignant threshold)")
ggsave(file.path(PL,"CNV_atlas_aneuploidy_by_group_v4.pdf"), pB, width=6, height=4.5)
cat("\nDONE_AGG_V4\n")
