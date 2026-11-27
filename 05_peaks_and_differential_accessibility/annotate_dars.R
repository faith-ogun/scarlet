# DAR annotation: nearest gene and genomic context (ChIPseeker) and ENCODE cCRE class for the Layer 1b and Layer 4 DAR tables. Part of the SCARLET analysis code (05_peaks_and_differential_accessibility).
# Paths are placeholders; see the repository README.
# Runs locally. Annotates Layer 1b (cell-type) and Layer 4 (tumour-vs-normal) DAR CSVs.
# Adds: nearest gene, genomic context (promoter/intron/distal), ENCODE cCRE class (dELS/pELS/PLS/...)

suppressMessages({
    library(data.table); library(GenomicRanges); library(ChIPseeker)
    library(TxDb.Hsapiens.UCSC.hg38.knownGene); library(org.Hs.eg.db)
})
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

# --- provenance capture -------------------------------------------------------
# The released annotation could not be attributed to an R release because neither
# annotation script captured sessionInfo() and no lockfile or stdout log survived.
# Re-running without capturing it would reproduce the same gap.
# Write the environment beside the outputs, every run, unconditionally.
.capture_env <- function(dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    f <- file.path(dir, "ANNOTATION_sessionInfo.txt")
    con <- file(f, "wt")
    writeLines(c(
        paste("annotate_dars.R provenance capture"),
        paste("captured   :", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
        paste("SCARLET_ROOT:", Sys.getenv("SCARLET_ROOT", "(unset)")),
        paste("R_LIBS_USER :", Sys.getenv("R_LIBS_USER", "(unset)")),
        paste("SLURM job   :", Sys.getenv("SLURM_JOB_ID", "(not under slurm)")),
        paste("host        :", Sys.info()[["nodename"]]),
        "", "--- key package versions ---"), con)
    for (pkg in c("ChIPseeker","TxDb.Hsapiens.UCSC.hg38.knownGene","org.Hs.eg.db",
                  "GenomicRanges","data.table"))
        writeLines(sprintf("%-38s %s", pkg,
            tryCatch(as.character(packageVersion(pkg)), error = function(e) "NOT INSTALLED")), con)
    writeLines(c("", "--- sessionInfo() ---"), con)
    capture.output(print(sessionInfo()), file = con)
    close(con)
    cat("provenance written to", f, "\n")
}


source(file.path(Sys.getenv("SCARLET_ROOT", "/path/to/scarlet"),
                 "config", "scarlet_paths.R"))
CCRE <- CCRE_BED   # config
cat("Loading ENCODE cCREs...\n")
cc <- fread(CCRE, header = FALSE,
            col.names = c("chr","start","end","rDHS","cCRE","class"))
ccre_gr <- GRanges(cc$chr, IRanges(cc$start + 1, cc$end), cCRE_class = cc$class)

# input DAR CSVs (one-vs-all Layer 1b + Layer 4)
inputs <- c(
    # v3_both_directions SUPERSEDES the Layer1b directory. Layer1b holds only the opened side
    # of each cell-type contrast (265,059 rows); v3_both_directions is the 13 September
    # re-extraction from Layer1b_v3_markersPeaks.rds on the released 627,812-peak set, with
    # BOTH directions across 23 cell types in 54 files (181,964 opened + 103,232 closed =
    # 285,196). Do not glob both: that double-counts the opened side of the whole family.
    list.files(file.path(layer_outputs("layer1_accessibility"), "v3_both_directions"), pattern="\\.csv$", full.names=TRUE),
    # pairwise_v627812 is the released pairwise set; the 509,116-era CSVs were moved into
    # outputs/pairwise/superseded_509116/, which this NON-RECURSIVE glob cannot see, so they
    # cannot be re-annotated as if current. Do not flatten them back out.
    list.files(file.path(layer_outputs("layer1_accessibility"), "pairwise"),          pattern="\\.csv$", full.names=TRUE),
    list.files(file.path(layer_outputs("layer1_accessibility"), "pairwise_v627812"),  pattern="\\.csv$", full.names=TRUE),
    # Layer1a_epithelial is the SUPERSEDED 509,116-peak run, kept only for comparison. The
    # released epithelial subtype DARs are in Layer1a_epithelial_v627812 (open item A1).
    # Do not re-add the old directory: both under this glob double-counts the family.
    list.files(file.path(layer_outputs("layer1_accessibility"), "Layer1a_epithelial_v627812"), pattern="\\.csv$", full.names=TRUE),
    list.files(layer_outputs("layer4_tumour_normal"),                                 pattern="\\.csv$", full.names=TRUE),
    # list.files is NOT recursive, so a subdirectory is invisible to it. percelltype_v627812 has
    # to be named explicitly; the superseded Layer4a and Layer4b CSVs live in
    # outputs/superseded_509116/ and are excluded for the same reason.
    list.files(file.path(layer_outputs("layer4_tumour_normal"), "percelltype_v627812"), pattern="\\.csv$", full.names=TRUE)
)
cat("Found", length(inputs), "DAR files\n")

OUT3 <- file.path(layer_outputs("layer1_accessibility"), "annotated")
OUT4 <- file.path(layer_outputs("layer4_tumour_normal"), "annotated")
dir.create(OUT3, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT4, showWarnings = FALSE, recursive = TRUE)

summary_rows <- list()

for (f in inputs) {
    d <- fread(f)
    if (nrow(d) == 0 || !all(c("seqnames","start","end") %in% names(d))) next
    gr <- GRanges(d$seqnames, IRanges(d$start, d$end))

    # ── ChIPseeker: context + nearest gene ──
    anno <- annotatePeak(gr, TxDb = txdb, tssRegion = c(-2000, 2000),
                         annoDb = "org.Hs.eg.db", verbose = FALSE)
    ad <- as.data.frame(anno)
    d$context     <- ad$annotation
    d$context_simple <- sub(" .*", "", ad$annotation)   # Promoter / Intron / Exon / Distal / etc.
    d$nearest_gene <- ad$SYMBOL
    d$dist_to_TSS  <- ad$distanceToTSS

    # ── ENCODE cCRE overlap ──
    ov <- findOverlaps(gr, ccre_gr)
    d$cCRE_class <- NA_character_
    if (length(ov) > 0) {
        # collapse multiple cCRE classes per DAR into unique, comma-sep
        cl_by_dar <- tapply(ccre_gr$cCRE_class[subjectHits(ov)], queryHits(ov),
                            function(x) paste(sort(unique(x)), collapse=","))
        d$cCRE_class[as.integer(names(cl_by_dar))] <- cl_by_dar
    }
    d$is_dELS  <- grepl("dELS", d$cCRE_class)   # distal enhancer-like
    d$is_pELS  <- grepl("pELS", d$cCRE_class)
    d$is_PLS   <- grepl("PLS",  d$cCRE_class)
    d$is_enhancer <- d$is_dELS | d$is_pELS      # candidate enhancer

    base <- basename(f)
    outdir <- if (grepl("Layer4", base)) OUT4 else OUT3
    fwrite(d, file.path(outdir, sub("\\.csv$", "_annotated.csv", base)))

    n <- nrow(d)
    summary_rows[[base]] <- data.table(
        file          = base,
        n_DARs        = n,
        pct_promoter  = round(100*mean(d$context_simple == "Promoter"), 1),
        pct_distal    = round(100*mean(grepl("Distal", d$context_simple)), 1),
        pct_dELS      = round(100*mean(d$is_dELS), 1),
        pct_enhancer  = round(100*mean(d$is_enhancer), 1),
        pct_PLS       = round(100*mean(d$is_PLS), 1)
    )
    cat(sprintf("  %-45s n=%-6d  prom=%4.1f%%  dELS=%4.1f%%  enh=%4.1f%%\n",
        base, n, summary_rows[[base]]$pct_promoter,
        summary_rows[[base]]$pct_dELS, summary_rows[[base]]$pct_enhancer))
}

summ <- rbindlist(summary_rows)
fwrite(summ, file.path(OUT3, "ANNOTATION_SUMMARY.csv"))
cat("\n=== SUMMARY ===\n"); print(summ)
cat("\nAnnotated CSVs written to:\n  ", OUT3, "\n  ", OUT4, "\n")

.capture_env(OUT3)
.capture_env(OUT4)
