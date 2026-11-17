# ─────────────────────────────────────────────────────────────────────────────. Part of the SCARLET analysis code (04_copy_number).
# Paths and the Slurm account are placeholders; see the repository README.

SCARLET_ROOT <- Sys.getenv("SCARLET_ROOT", unset = "/path/to/scarlet")

# The one atlas (symlink -> build/SCARLET_Atlas_full), shared by every layer.
# SCARLET_Atlas_full = the 511,503-cell annotated / RNA-integrated / peak2gene atlas (canonical).
# NB: build/SCARLET_Atlas is a stale 386K tumour-only leftover of the 2026-06 overwrite bug — do not use.
ATLAS        <- file.path(SCARLET_ROOT, "atlas")

# integration inputs that live with the atlas build
SNAPATAC2_IO <- file.path(SCARLET_ROOT, "build", "snapatac2_io")
SNAPATAC2_CLUSTERS <- file.path(SNAPATAC2_IO, "snapatac2_clusters.csv")
HARMONY_MATRIX     <- file.path(SNAPATAC2_IO, "harmony_matrix.csv")

# reference data (ENCODE cCREs, GWAS sets, ...)
REFERENCE    <- file.path(SCARLET_ROOT, "reference")
CCRE_BED     <- file.path(REFERENCE, "GRCh38-cCREs.bed")

# analysis tree: layer_dir("layer1_accessibility") etc.
ANALYSIS     <- file.path(SCARLET_ROOT, "analysis")
SHARED       <- file.path(ANALYSIS, "_shared")
layer_dir    <- function(name) file.path(ANALYSIS, name)

# convenience for a layer's standard subfolders
layer_outputs <- function(name) file.path(layer_dir(name), "outputs")
layer_plots   <- function(name) file.path(layer_dir(name), "Plots")
