# Figure 4 panel g: a within-Regner epithelial trajectory, Iglesia Fig. 4a grammar. Part of the SCARLET analysis code (08_tumour_vs_normal).
# Paths and the Slurm account are placeholders; see the repository README.

.libPaths('/path/to/project/R_libs')
suppressMessages({ library(ArchR); library(data.table) })
addArchRThreads(threads = 16); addArchRGenome("hg38"); set.seed(1)

ROOT  <- "/path/to/project/scarlet"
ATLAS <- file.path(ROOT, "build/SCARLET_Atlas_full")
OUT   <- file.path(ROOT, "analysis/layer4_tumour_normal/outputs")
TMP   <- "/path/to/tier2/scarlet_tmp/f4g_regner_epi"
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

NORMAL_TISSUE <- c("NT_rep1","NT_rep2","Regner_Patient1","Regner_Patient2","Regner_Patient3",
                   "Regner_Patient4","ENCODE_Breast_51F","ENCODE_Breast_53F")
samples <- as.character(proj$Sample)
NORMAL_TISSUE <- c(NORMAL_TISSUE, grep("^Pool", unique(samples), value = TRUE))
tissue <- ifelse(samples %in% NORMAL_TISSUE, "Normal", "Tumour")
ct <- as.character(cd$celltype_v3)
ds <- as.character(cd$Dataset)

EPI <- c("Basal_Myoepithelial","Normal_Myoepithelial","Luminal_Proliferating",
         "Luminal_AR_high","Normal_Epithelium_Mixed","Luminal")
sel <- ds == "Regner2025" & ct %in% EPI
cat(sprintf("\nRegner epithelial nuclei: %s\n", format(sum(sel), big.mark = ",")))
print(table(ct[sel], tissue[sel]))
if (sum(sel) < 40000) stop("far fewer Regner epithelial nuclei than the expected 52,684; refusing")

ts("Subsetting to the Regner epithelial compartment")
unlink(TMP, recursive = TRUE)
sub <- subsetArchRProject(proj, cells = rownames(cd)[sel], outputDirectory = TMP,
                          dropCells = TRUE, force = TRUE, logFile = NULL)
sub$tissue <- tissue[sel]

# FRESH LSI ON THE SUBSET. This is the whole point of the job: the iterative LSI is recomputed on
# These cells alone, so the components describe variation inside the Regner epithelium rather than
# variation between cohorts.
ts("addIterativeLSI on the subset")
sub <- addIterativeLSI(sub, useMatrix = "PeakMatrix", name = "LSI_regner_epi",
                       iterations = 4, varFeatures = 50000, dimsToUse = 1:30,
                       clusterParams = list(resolution = c(0.2, 0.4, 0.6), sampleCells = 20000,
                                            n.start = 10),
                       force = TRUE)
ts("addUMAP")
sub <- addUMAP(sub, reducedDims = "LSI_regner_epi", name = "UMAP_regner_epi",
               nNeighbors = 40, minDist = 0.4, metric = "cosine", force = TRUE)

emb <- getEmbedding(sub, embedding = "UMAP_regner_epi", returnDF = TRUE)
cdx <- getCellColData(sub)
out <- data.table(cell = rownames(emb),
                  UMAP1 = emb[[1]], UMAP2 = emb[[2]],
                  celltype_v3 = as.character(cdx$celltype_v3),
                  sample = as.character(cdx$Sample),
                  tissue = as.character(cdx$tissue))
# the LSI coordinates too, so a principal graph can be fitted in the space it was built in
# rather than in the 2-D projection of it
lsi <- getReducedDims(sub, reducedDims = "LSI_regner_epi")
stopifnot(identical(rownames(lsi), out$cell))
fwrite(out, file.path(OUT, "f4g_regner_epi_umap.csv"))
fwrite(data.table(cell = rownames(lsi), as.data.table(lsi)),
       file.path(OUT, "f4g_regner_epi_lsi.csv.gz"))
cat(sprintf("\nwrote %s rows to f4g_regner_epi_umap.csv and the %d-dim LSI\n",
            format(nrow(out), big.mark = ","), ncol(lsi)))
print(table(out$celltype_v3, out$tissue))
ts("done")
