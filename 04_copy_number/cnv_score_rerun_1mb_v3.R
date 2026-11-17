# Score the 1Mb re-run of a sample against the FROZEN v3 malignancy direction,. Part of the SCARLET analysis code (04_copy_number).
# Paths and the Slurm account are placeholders; see the repository README.

args   <- commandArgs(trailingOnly = TRUE)
SAMPLE <- if (length(args) >= 1) args[1] else "I_HT374B1_1MB"
ORIG   <- if (length(args) >= 2) args[2] else "I_HT374B1"

.libPaths("/path/to/project/R_libs")
suppressMessages({ library(data.table) })
source(file.path(Sys.getenv("SCARLET_ROOT", "/path/to/scarlet"), "config", "scarlet_paths.R"))
CNV <- file.path(ANALYSIS, "cnv_malignancy"); OUT <- file.path(CNV, "outputs")

GATE <- 5.020   # 99th percentile of atlas immune cells, frozen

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
stopifnot(!(SAMPLE %in% samples), ORIG %in% samples)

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

# ---- PASS 1: direction from the ORIGINAL 52 only, keeping each sample's bin keys ----
sum_m <- list(); sum_i <- list(); keysets <- list()
for (s in samples){
    d <- read_sample(s); if(is.null(d)) next
    keysets[[s]] <- unique(d$coordkey)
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

# ---- bin geometry: what the shared coordinate space actually is ----
shared <- unique(unlist(keysets[setdiff(names(keysets), ORIG)], use.names = FALSE))
orig_keys <- keysets[[ORIG]]
cat("\n=== BIN GEOMETRY, BEFORE ===\n")
cat(sprintf("shared 1Mb grid (union of the other %d samples): %s bins\n",
            length(keysets) - 1L, format(length(shared), big.mark=",")))
cat(sprintf("%s (original run): %s bins, of which %s land on the shared grid (%.1f%%)\n",
            ORIG, format(length(orig_keys), big.mark=","),
            format(sum(orig_keys %in% shared), big.mark=","),
            100*mean(orig_keys %in% shared)))
cat(sprintf("shared-grid bins that %s covers: %s of %s (%.1f%%)\n",
            ORIG, format(sum(shared %in% orig_keys), big.mark=","),
            format(length(shared), big.mark=","), 100*mean(shared %in% orig_keys)))
priv <- setdiff(orig_keys, shared)
cat(sprintf("direction bins contributed by %s ALONE: %s of %s (%.1f%% of the direction vector)\n",
            ORIG, format(length(priv), big.mark=","), format(length(dmap), big.mark=","),
            100*length(priv)/length(dmap)))

score_one <- function(d){
    keep <- which(grp_of(d$ct) != "exclude")
    if(!length(keep)) return(NULL)
    dd <- dmap[d$coordkey]; dd[is.na(dd)] <- 0
    nrm <- sqrt(sum(dd^2)); if(nrm==0) return(NULL)
    sc <- as.numeric(crossprod(d$M[,keep,drop=FALSE], dd)) / nrm
    data.table(cell=d$ids[keep], CellType=d$ct[keep], group=grp_of(d$ct[keep]), cnv_score=sc)
}

# ---- VERIFY: re-scoring the originals must reproduce the published file exactly ----
pub <- fread(file.path(OUT, "per_cell_cnv_score_v3.csv"))
pub[, cell := sub(".*\\|", "", cell)]
chk <- list()
for (s in unique(c(head(samples, 5), ORIG))){
    d <- read_sample(s); if(is.null(d)) next
    r <- score_one(d); if(is.null(r)) next
    r[, sample := s]; chk[[s]] <- r
}
chk <- rbindlist(chk)
cmp <- merge(chk[, .(cell, new=cnv_score)], pub[, .(cell, old=cnv_score)], by="cell")
cat(sprintf("\nverification on %s cells from %d original samples (incl %s): max |new - old| = %.3e\n",
            format(nrow(cmp), big.mark=","), length(chk[, unique(sample)]), ORIG,
            max(abs(cmp$new - cmp$old), na.rm=TRUE)))
stopifnot(nrow(cmp) > 0, max(abs(cmp$new - cmp$old), na.rm=TRUE) < 1e-8)
cat("direction vector reproduces the published scores exactly; nothing already published moves.\n")

# ---- PROJECT the 1Mb re-run onto the frozen direction ----
d <- read_sample(SAMPLE)
if (is.null(d)) stop("no epiAneufinder results for ", SAMPLE)
cat("\n=== BIN GEOMETRY, AFTER ===\n")
matched <- sum(d$coordkey %in% names(dmap))
on_shared <- sum(d$coordkey %in% shared)
cat(sprintf("%s (1Mb re-run): %s bins, %s cells\n", SAMPLE,
            format(length(d$coordkey), big.mark=","), format(length(d$ids), big.mark=",")))
cat(sprintf("bins matching the frozen direction: %s (%.1f%%)\n",
            format(matched, big.mark=","), 100*matched/length(d$coordkey)))
cat(sprintf("bins landing on the shared 1Mb grid: %s (%.1f%%)\n",
            format(on_shared, big.mark=","), 100*on_shared/length(d$coordkey)))
cat(sprintf("shared-grid coverage: %s of %s (%.1f%%)\n",
            format(sum(shared %in% d$coordkey), big.mark=","),
            format(length(shared), big.mark=","), 100*mean(shared %in% d$coordkey)))
if (matched / length(d$coordkey) < 0.5)
    stop("bin geometry still does not match the direction vector; check the windowSize")

res <- score_one(d)
res[, sample := SAMPLE]
res[, malignant := cnv_score > GATE]
setcolorder(res, c("cell","sample","CellType","group","cnv_score","malignant"))
outf <- file.path(OUT, paste0("per_cell_cnv_score_rerun1mb_", ORIG, ".csv"))
fwrite(res, outf)
cat("\nwrote", outf, "\n")

# ---- BEFORE vs AFTER for this sample ----
old <- pub[sample == ORIG, .(cell, CellType, group, old_score = cnv_score)]
new <- res[, .(cell, new_score = cnv_score, new_CellType = CellType)]
both <- merge(old, new, by = "cell", all = TRUE)
cat("\n=== CELL OVERLAP ===\n")
cat(sprintf("scored in both runs: %s | only original (1e5): %s | only re-run (1e6): %s\n",
            format(sum(!is.na(both$old_score) & !is.na(both$new_score)), big.mark=","),
            format(sum(!is.na(both$old_score) &  is.na(both$new_score)), big.mark=","),
            format(sum( is.na(both$old_score) & !is.na(both$new_score)), big.mark=",")))
b <- both[!is.na(old_score) & !is.na(new_score)]
b[, `:=`(old_malig = old_score > GATE, new_malig = new_score > GATE)]

cat("\n=== SCORE SHIFT (cells present in both) ===\n")
cat(sprintf("Pearson r = %.4f | Spearman rho = %.4f\n",
            cor(b$old_score, b$new_score), cor(b$old_score, b$new_score, method="spearman")))
cat(sprintf("median old = %.3f | median new = %.3f | median delta = %.3f | median |delta| = %.3f\n",
            median(b$old_score), median(b$new_score),
            median(b$new_score - b$old_score), median(abs(b$new_score - b$old_score))))
print(b[, .(n=.N,
            median_old = round(median(old_score),3),
            median_new = round(median(new_score),3),
            pct_malig_old = round(100*mean(old_malig),1),
            pct_malig_new = round(100*mean(new_malig),1)), by=group][order(group)])

cat("\n=== MALIGNANCY CALL FLIPS at the frozen gate", GATE, "===\n")
print(b[, .N, by=.(old_malig, new_malig)][order(-N)])
cat(sprintf("calls unchanged: %s of %s (%.2f%%)\n",
            format(sum(b$old_malig == b$new_malig), big.mark=","), format(nrow(b), big.mark=","),
            100*mean(b$old_malig == b$new_malig)))

cat("\n=== BY CELL TYPE ===\n")
print(b[, .(n=.N, median_old=round(median(old_score),3), median_new=round(median(new_score),3),
            pct_malig_old=round(100*mean(old_malig),1), pct_malig_new=round(100*mean(new_malig),1)),
        by=CellType][order(-n)])

fwrite(b, file.path(OUT, paste0("cnv_rerun1mb_before_after_", ORIG, ".csv")))
cat("\nwrote", file.path(OUT, paste0("cnv_rerun1mb_before_after_", ORIG, ".csv")), "\n")
cat("\nDONE_RERUN_SCORE\n")
