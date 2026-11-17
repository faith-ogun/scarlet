# Score a gap-fill sample against the FROZEN v3 malignancy direction. Part of the SCARLET analysis code (04_copy_number).
# Paths and the Slurm account are placeholders; see the repository README.

args   <- commandArgs(trailingOnly = TRUE)
SAMPLE <- if (length(args)) args[1] else "T_HT497B1"

.libPaths("/path/to/project/R_libs")
suppressMessages({ library(data.table) })
source(file.path(Sys.getenv("SCARLET_ROOT", "/path/to/scarlet"), "config", "scarlet_paths.R"))
CNV <- file.path(ANALYSIS, "cnv_malignancy"); OUT <- file.path(CNV, "outputs")

GATE <- 5.020   # 99th percentile of atlas immune cells, the anchor used elsewhere

# ---- v3 labels (identical to cnv_percell_score_v3.R) ----
ann <- fread(file.path(SCARLET_ROOT, "build", "annotation_rna", "outputs", "cell_annotations.csv"))
ctL <- setNames(ann$celltype_v3, ann$cell)
MALIG   <- c("Luminal","Luminal_Proliferating","Luminal_AR_high","Luminal_TamR","Basal_like_EMT","HER2_Epithelial","HER2_Luminal")
NORMEPI <- c("Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial")
IMMUNE  <- c("CD4_T","CD8_T","Treg","NK","B_cell","Plasma","DC","Mast","Cycling_T","Monocyte","Macrophage")
STROMAL <- c("Stromal_CAF","Endothelial")
grp_of <- function(ct) fifelse(ct %in% MALIG,"malignant_epi",
                       fifelse(ct %in% NORMEPI,"normal_epi",
                       fifelse(ct %in% IMMUNE,"immune",
                       fifelse(ct %in% STROMAL,"stromal","exclude"))))
samples <- readLines(file.path(CNV, "scripts", "cnv_samples.txt"))   # the frozen 52
stopifnot(!(SAMPLE %in% samples))   # a gap-fill sample must not already be in the direction set

read_sample <- function(s){
    f <- file.path(OUT, s, "epiAneufinder_results", "results_table.tsv")
    if(!file.exists(f)) return(NULL)
    r <- suppressWarnings(fread(f))
    cells <- grep("^cell-", names(r), value=TRUE)
    coordkey <- paste0(r[["seq"]], ":", r[["start"]])
    stopifnot(all(grepl("^chr", head(r[["seq"]], 5))))
    ids <- sub("^cell-","",cells)
    list(coordkey=coordkey, ids=ids, ct=unname(ctL[ids]), M=as.matrix(r[, ..cells])-1)
}

# ---- PASS 1: direction from the ORIGINAL 52 only ----
sum_m <- list(); sum_i <- list()
for (s in samples){
    d <- read_sample(s); if(is.null(d)) next
    g <- grp_of(d$ct)
    jm <- which(g=="malignant_epi"); ji <- which(g=="immune")
    if(length(jm)) sum_m[[s]] <- data.table(coordkey=d$coordkey, v=rowSums(d$M[,jm,drop=FALSE],na.rm=TRUE), n=length(jm))
    if(length(ji)) sum_i[[s]] <- data.table(coordkey=d$coordkey, v=rowSums(d$M[,ji,drop=FALSE],na.rm=TRUE), n=length(ji))
}
agg_mean <- function(L){ x <- rbindlist(L); x[, .(mean=sum(v)/sum(n)), by="coordkey"] }
mm <- agg_mean(sum_m); setnames(mm,"mean","malig_mean")
mi <- agg_mean(sum_i); setnames(mi,"mean","imm_mean")
dvec <- merge(mm, mi, by="coordkey", all=TRUE)
dvec[is.na(malig_mean), malig_mean:=0][is.na(imm_mean), imm_mean:=0][, d := malig_mean - imm_mean]
dmap <- setNames(dvec$d, dvec$coordkey)
cat("frozen direction bins:", length(dmap), "\n")

score_one <- function(d){
    keep <- which(grp_of(d$ct) != "exclude")
    if(!length(keep)) return(NULL)
    dd <- dmap[d$coordkey]; dd[is.na(dd)] <- 0
    nrm <- sqrt(sum(dd^2)); if(nrm==0) return(NULL)
    sc <- as.numeric(crossprod(d$M[,keep,drop=FALSE], dd)) / nrm
    data.table(cell=d$ids[keep], CellType=d$ct[keep], group=grp_of(d$ct[keep]), cnv_score=sc)
}

# ---- VERIFY: re-scoring the originals must reproduce the published file ----
pub <- fread(file.path(OUT, "per_cell_cnv_score_v3.csv"))
pub[, cell := sub(".*\\|", "", cell)]
chk <- list()
for (s in head(samples, 5)){
    d <- read_sample(s); if(is.null(d)) next
    r <- score_one(d); if(is.null(r)) next
    r[, sample := s]; chk[[s]] <- r
}
chk <- rbindlist(chk)
cmp <- merge(chk[, .(cell, new=cnv_score)], pub[, .(cell, old=cnv_score)], by="cell")
cat(sprintf("verification on %s cells from 5 original samples: max |new - old| = %.3e\n",
            format(nrow(cmp), big.mark=","), max(abs(cmp$new - cmp$old), na.rm=TRUE)))
stopifnot(nrow(cmp) > 0, max(abs(cmp$new - cmp$old), na.rm=TRUE) < 1e-8)
cat("direction vector reproduces the published scores exactly.\n\n")

# ---- PROJECT the gap-fill sample onto the frozen direction ----
d <- read_sample(SAMPLE)
if (is.null(d)) stop("no epiAneufinder results for ", SAMPLE)
cat(sprintf("%s: %s bins, %s cells\n", SAMPLE, format(length(d$coordkey), big.mark=","),
            format(length(d$ids), big.mark=",")))
matched <- sum(d$coordkey %in% names(dmap))
cat(sprintf("bins matching the frozen direction: %s of %s (%.1f%%)\n",
            format(matched, big.mark=","), format(length(d$coordkey), big.mark=","),
            100*matched/length(d$coordkey)))
if (matched / length(d$coordkey) < 0.5)
    stop("bin geometry does not match the direction vector; was this run at a different windowSize?")

res <- score_one(d)
res[, sample := SAMPLE]
res[, malignant := cnv_score > GATE]
setcolorder(res, c("cell","sample","CellType","group","cnv_score","malignant"))
outf <- file.path(OUT, paste0("per_cell_cnv_score_gapfill_", SAMPLE, ".csv"))
fwrite(res, outf)
cat("\nwrote", outf, "\n")

cat("\n=== scored cells by group ===\n")
print(res[, .(n=.N, mean_score=round(mean(cnv_score),3),
              pct_above_gate=round(100*mean(cnv_score > GATE),1)), by=group][order(-pct_above_gate)])

nem <- res[CellType == "Normal_Epithelium_Mixed"]
cat(sprintf("\nNormal_Epithelium_Mixed in %s: %d scored, %d above gate %.3f (%.1f%%)\n",
            SAMPLE, nrow(nem), sum(nem$cnv_score > GATE), GATE,
            100*mean(nem$cnv_score > GATE)))
cat("\nDONE_GAPFILL_SCORE\n")
