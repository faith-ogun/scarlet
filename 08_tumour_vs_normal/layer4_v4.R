# Layer 4 (v4): tumour vs normal regulatory REWIRING in the epithelial compartment,. Part of the SCARLET analysis code (08_tumour_vs_normal).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")

# PREFLIGHT. Job 5201200 spent 180 minutes computing pairwise tests and then died
# Because TFBSTools could not load (libgsl.so.28 missing, no GSL module). ArchR
# reaches TFBSTools through S4 dispatch inside getMarkerFeatures, so the failure
# surfaced at the END of the expensive call rather than at the start. Load every
# fragile dependency up front: a broken environment must cost seconds, not hours.
cat("preflight: loading dependencies\n"); flush.console()
for (pkg in c("ArchR", "data.table", "TFBSTools", "DirichletMultinomial",
              "SummarizedExperiment", "Matrix")) {
  ok <- suppressMessages(requireNamespace(pkg, quietly = TRUE))
  cat(sprintf("  %-22s %s\n", pkg, if (ok) "ok" else "FAILED")); flush.console()
  if (!ok) stop(sprintf("preflight failed on '%s'. Fix the environment before burning compute.", pkg))
}
cat("preflight: all dependencies loaded\n"); flush.console()

suppressMessages({library(ArchR); library(data.table)})
addArchRThreads(16); addArchRGenome("hg38"); set.seed(1)

ROOT <- Sys.getenv("SCARLET_ROOT", "/path/to/project/scarlet")
B    <- file.path(ROOT, "build")
OUT  <- file.path(ROOT, "analysis", "layer4_tumour_normal", "outputs")
V3OUT<- file.path(B, "annotation_rna", "outputs")      # where layer4_v3 wrote
# The gate file is a parameter, defaulting to v4 so the run this script already describes
# stays reproducible. Pass GATE_VERSION=v5 to re-run against complete CNV coverage, where
# nothing is unscored and the strict and gated arms therefore collapse into one definition.
GATEV <- Sys.getenv("GATE_VERSION", unset = "v4")
GATEF <- file.path(ROOT, "analysis", "cnv_malignancy", "outputs",
                   sprintf("normal_epi_gate_%s.csv", GATEV))
cat("gate version:", GATEV, "\n")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

ts <- function(...) cat("[", format(Sys.time(), "%H:%M:%S"), "]", ..., "\n")

proj <- loadArchRProject(file.path(B, "SCARLET_Atlas_full"), showLogo=FALSE)
stopifnot("PeakMatrix" %in% getAvailableMatrices(proj))
cn <- getCellNames(proj)
v3 <- as.character(getCellColData(proj)$celltype_v3)
cat("atlas cells:", length(cn), "\n")

MAL  <- c("Luminal","Basal_like_EMT","HER2_Luminal","HER2_Epithelial",
          "Luminal_TamR","Luminal_AR_high","Luminal_Proliferating")
NORM <- c("Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial")

# ---- the CNV gate sidecar --------------------------------------------------
if (!file.exists(GATEF)) stop("missing gate sidecar: ", GATEF)
# na.strings="" keeps the literal "NA" the builder writes for unscored cells, so the
# three verdicts stay distinguishable as strings instead of collapsing into R's NA.
gate  <- fread(GATEF, na.strings = "", colClasses = "character")
gate[is.na(normal_epi_diploid) | normal_epi_diploid == "", normal_epi_diploid := "NA"]
gateL <- setNames(gate$normal_epi_diploid, gate$cell)
cat("\n=== gate sidecar", basename(GATEF), "===\n")
print(table(gate$normal_epi_diploid, useNA="ifany"))
print(table(gate$normal_epi_diploid, gate$tissue, useNA="ifany"))

nem <- cn[v3 == "Normal_Epithelium_Mixed" & !is.na(v3)]
gv  <- unname(gateL[nem]); names(gv) <- nem
gv[is.na(gv)] <- "absent_from_sidecar"
cat("\nNormal_Epithelium_Mixed cells in the atlas:", length(nem), "\n")
print(table(gv))
if (sum(gv %in% c("TRUE","FALSE","NA")) < 0.99 * length(nem))
    stop("gate sidecar does not key against the atlas cell names; check the id format")

keep_strict <- names(gv)[gv == "TRUE"]                       # contrast A
keep_gated  <- names(gv)[gv %in% c("TRUE","NA")]             # contrast B

# ---- build the two group vectors ------------------------------------------
mk_groups <- function(nem_keep, label){
    g <- setNames(rep(NA_character_, length(cn)), cn)
    g[v3 %in% MAL] <- "TumourEpi"
    g[v3 %in% c("Normal_Myoepithelial","Basal_Myoepithelial")] <- "NormalEpi"
    g[nem_keep] <- "NormalEpi"
    cat("\n=== Layer 4 v4 groups,", label, "===\n")
    print(table(g, useNA="ifany"))
    g
}
# v3 baseline, for the numbers in the report
g_v3 <- setNames(rep(NA_character_, length(cn)), cn)
g_v3[v3 %in% MAL]  <- "TumourEpi"
g_v3[v3 %in% NORM] <- "NormalEpi"
cat("\n=== v3 baseline groups (no gate), for comparison ===\n")
print(table(g_v3, useNA="ifany"))

run_contrast <- function(g, tag){
    keep <- names(g)[!is.na(g)]
    p <- proj[keep, ]
    p <- addCellColData(p, data=unname(g[keep]), name="rewire", cells=keep, force=TRUE)
    ts(paste("getMarkerFeatures start:", tag))
    mk <- getMarkerFeatures(p, "PeakMatrix", groupBy="rewire",
                            useGroups="TumourEpi", bgdGroups="NormalEpi",
                            bias=c("TSSEnrichment","log10(nFrags)"),
                            testMethod="wilcoxon")   # BOTH explicit (ArchR #562)
    ts(paste("getMarkerFeatures done:", tag))
    saveRDS(mk, file.path(OUT, sprintf("Layer4_%s_%s_TumourVsNormal.rds", GATEV, tag)))
    up <- getMarkers(mk, cutOff="FDR<=0.05 & Log2FC>=1")
    dn <- getMarkers(mk, cutOff="FDR<=0.05 & Log2FC<=-1")
    nu <- if(length(up)) nrow(up[[1]]) else 0
    nd <- if(length(dn)) nrow(dn[[1]]) else 0
    cat(sprintf("\n=== %s: tumour-vs-normal epithelial DARs ===\nGAINED in tumour: %d | LOST in tumour: %d\n",
                tag, nu, nd))
    cat("v3 baseline for the same contrast was GAINED 3332 | LOST 1566 (job 4783507)\n")
    # GATEV, not a literal "v4". Line 132 interpolated it and these did not, so a GATE_VERSION=v5
    # run wrote its RDS under v5 and then overwrote the v4 CSVs with v5 numbers under v4 names.
    # export_v5_dars.R exists only because of this, and job 5207918/5207924 nearly repeated it.
    if(nu) fwrite(as.data.table(up[[1]])[order(-Log2FC)],
                  file.path(OUT, sprintf("DARs_Layer4_%s_%s_gained_tumour.csv", GATEV, tag)))
    if(nd) fwrite(as.data.table(dn[[1]])[order(Log2FC)],
                  file.path(OUT, sprintf("DARs_Layer4_%s_%s_lost_tumour.csv", GATEV, tag)))
    hm <- tryCatch(plotMarkerHeatmap(mk, cutOff="FDR<=0.05 & abs(Log2FC)>=1", transpose=TRUE),
                   error=function(e) NULL)
    if(!is.null(hm)) plotPDF(hm, name=sprintf("Layer4_%s_%s_Heatmap", GATEV, tag),
                             ArchRProj=p, addDOC=FALSE, width=8, height=7)
    data.table(contrast=tag, n_tumour=sum(g=="TumourEpi", na.rm=TRUE),
               n_normal=sum(g=="NormalEpi", na.rm=TRUE), gained=nu, lost=nd)
}

res <- list()
SUMF <- file.path(OUT, sprintf("Layer4_%s_summary.csv", GATEV))
res[["strict"]] <- run_contrast(mk_groups(keep_strict, "strict (normal_epi_diploid == TRUE only)"), "strict")
fwrite(rbindlist(res), SUMF)
res[["gated"]]  <- run_contrast(mk_groups(keep_gated,  "gated (drop only normal_epi_diploid == FALSE)"), "gated")
fwrite(rbindlist(res), SUMF)

# A PROVENANCE SIDECAR, because GATEV names the CNV COVERAGE version and not the gate VALUE, and
# those two came apart on 14 September: normal_epi_gate_v5.csv was a 5.020 file until the gate moved
# to the empirical 99th percentile 4.9062, so "v5" alone cannot tell the two runs apart on disk.
# Written from the gate file itself rather than from a constant, so it cannot drift from it.
gnum <- suppressWarnings(as.numeric(gate$cnv_score))
bound <- c(max(gnum[gate$normal_epi_diploid == "TRUE"], na.rm=TRUE),
           min(gnum[gate$normal_epi_diploid == "FALSE"], na.rm=TRUE))
writeLines(c(
  sprintf("gate_version: %s", GATEV),
  sprintf("gate_file: %s", basename(GATEF)),
  sprintf("gate_boundary_between: %.6f and %.6f", bound[1], bound[2]),
  sprintf("slurm_job: %s", Sys.getenv("SLURM_JOB_ID", unset="interactive")),
  sprintf("written: %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
  sprintf("n_tumour: %d", res[["gated"]]$n_tumour),
  sprintf("n_normal_strict: %d", res[["strict"]]$n_normal),
  sprintf("n_normal_gated: %d", res[["gated"]]$n_normal)
), file.path(OUT, sprintf("Layer4_%s_PROVENANCE.txt", GATEV)))

cat("\n=== SUMMARY ===\n"); print(rbindlist(res))
cat("\nwrote", SUMF, "\n")
cat("DONE_LAYER4_V4\n")
