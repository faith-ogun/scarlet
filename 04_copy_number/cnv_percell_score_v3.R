# Per-cell malignancy score on annotation v3 (celltype_v3). Part of the SCARLET analysis code (04_copy_number).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({ library(data.table); library(ggplot2) })
source(file.path(Sys.getenv("SCARLET_ROOT", "/path/to/scarlet"), "config", "scarlet_paths.R"))
CNV <- file.path(ANALYSIS, "cnv_malignancy"); OUT <- file.path(CNV,"outputs"); PL <- file.path(CNV,"Plots")
dir.create(PL, showWarnings = FALSE, recursive = TRUE)

# ---- v3 labels ----
ann <- fread(file.path(SCARLET_ROOT, "build", "annotation_rna", "outputs", "cell_annotations.csv"))
ctL <- setNames(ann$celltype_v3, ann$cell)
MALIG   <- c("Luminal","Luminal_Proliferating","Luminal_AR_high","Luminal_TamR","Basal_like_EMT","HER2_Epithelial","HER2_Luminal")
NORMEPI <- c("Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial")
IMMUNE  <- c("CD4_T","CD8_T","Treg","NK","B_cell","Plasma","DC","Mast","Cycling_T","Monocyte","Macrophage")
STROMAL <- c("Stromal_CAF","Endothelial")
grp_of <- function(ct) fifelse(ct %in% MALIG,"malignant_epi",
                       fifelse(ct %in% NORMEPI,"normal_epi",
                       fifelse(ct %in% IMMUNE,"immune",
                       fifelse(ct %in% STROMAL,"stromal","exclude"))))   # Low_Quality_Doublet / NA -> exclude
samples <- readLines(file.path(CNV,"scripts","cnv_samples.txt"))

read_sample <- function(s){
    f <- file.path(OUT,s,"epiAneufinder_results","results_table.tsv")
    if(!file.exists(f)) return(NULL)
    r <- suppressWarnings(fread(f))
    cells <- grep("^cell-", names(r), value=TRUE)
    coordkey <- paste0(r[["seq"]], ":", r[["start"]])
    stopifnot(all(grepl("^chr", head(r[["seq"]], 5))))
    ids <- sub("^cell-","",cells)
    list(coordkey=coordkey, ids=ids, ct=unname(ctL[ids]), M=as.matrix(r[, ..cells])-1)  # 0 dip,+1 gain,-1 loss
}

# ---- PASS 1: malignancy direction d = mean(malig) - mean(immune) on v3 groups ----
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
cat("direction bins:", length(dmap), "| |d|>0.05 regions:", sum(abs(dmap)>0.05,na.rm=TRUE), "\n")

# ---- PASS 2: per-cell projection score (all groups except exclude) ----
res <- list()
for (s in samples){
    d <- read_sample(s); if(is.null(d)) next
    keep <- which(grp_of(d$ct) != "exclude")
    if(!length(keep)) next
    dd <- dmap[d$coordkey]; dd[is.na(dd)] <- 0
    nrm <- sqrt(sum(dd^2)); if(nrm==0) next
    score <- as.numeric(crossprod(d$M[,keep,drop=FALSE], dd)) / nrm
    res[[s]] <- data.table(cell=d$ids[keep], sample=s, CellType=d$ct[keep], group=grp_of(d$ct[keep]), cnv_score=score)
}
pc <- rbindlist(res)
thr <- as.numeric(quantile(pc[group=="immune", cnv_score], 0.99, na.rm=TRUE))
pc[, malignant := cnv_score > thr]
fwrite(pc, file.path(OUT,"per_cell_cnv_score_v3.csv"))
cat(sprintf("\nscored cells: %s | immune 99th-pct threshold = %.3f\n", format(nrow(pc),big.mark=","), thr))

summ <- pc[, .(n=.N, mean_score=round(mean(cnv_score),3), pct_malignant=round(100*mean(malignant),1)), by=group][order(-pct_malignant)]
cat("\n=== per-cell malignant call by group (v3) ===\n"); print(summ)
bt <- pc[group=="malignant_epi", .(n=.N, pct_malignant=round(100*mean(malignant),1)), by=CellType][order(-pct_malignant)]
cat("\n=== % malignant within each tumour epithelial cell type (v3) ===\n"); print(bt)
fwrite(summ, file.path(OUT,"cnv_percell_summary_by_group_v3.csv"))
fwrite(bt,   file.path(OUT,"cnv_percell_by_celltype_v3.csv"))

p <- ggplot(pc[group %in% c("malignant_epi","normal_epi","immune")], aes(cnv_score, fill=group)) +
  geom_density(alpha=0.5) + geom_vline(xintercept=thr, linetype="dashed", colour="red") +
  scale_fill_manual(values=c(malignant_epi="#C8102E",normal_epi="#2E7D32",immune="#1A2744")) +
  theme_classic(base_size=12) + labs(x="CNV projection score (malignancy direction)", y="density",
       title="Per-cell CNV score by compartment — annotation v3",
       subtitle="red dashed = malignant threshold (99th pct of immune)")
ggsave(file.path(PL,"CNV_percell_score_density_v3.pdf"), p, width=8, height=4.5)
ggsave(file.path(PL,"CNV_percell_score_density_v3.png"), p, width=8, height=4.5, dpi=150, type="cairo")
cat("\nDONE_SCORE_V3\n")
