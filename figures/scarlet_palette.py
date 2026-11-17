"""SCARLET master palette — one source of truth, imported by every figure script. Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
from matplotlib.colors import LinearSegmentedColormap

# --- RCSI brand / structure (from the pptx skill) ---
NAVY   = "#1A2744"   # titles, text, anchor
RED    = "#C8102E"   # accent, "up"/gain, malignant
REDLT  = "#F9E8EB"
INK    = "#1F1F1F"
GRAY   = "#6B7280"
GRAYLT = "#9CA3AF"
BG     = "#F5F6F8"
CARD   = "#FFFFFF"
BORDER = "#E5E7EB"

# --- Subtype (molecular) ---
SUBTYPE = {
    "Normal":       "#2E7D32",  # green
    "Luminal":      "#1F6FB2",  # blue
    "HER2":         "#E58A00",  # amber
    "Basal":        "#C8102E",  # RCSI red
    "Luminal_TamR": "#6A4C93",  # purple
    "Luminal-HER2": "#B5546F",  # muted magenta
    "Unknown":      "#9CA3AF",  # grey
}

# --- Dataset (6 discovery + TCGA holdout) — Okabe-Ito, colour-blind safe ---
DATASET = {
    "Kumegawa_2022":     "#E69F00",
    "Fang_2024":         "#56B4E9",
    "Regner_2025":       "#009E73",
    "BhatNakshatri_2024":"#CC79A7",
    "HTAN_WUSTL":        "#0072B2",
    "ENCODE_Zhang":      "#D55E00",
    "Sundaram_TCGA":     "#8A94A6",  # held-out (grey, set apart)
}

# --- Platform (3) ---
PLATFORM = {
    "10x_Chromium":  "#C8102E",
    "sci-ATAC":      "#1F6FB2",
    "Bio-Rad_ddSEQ": "#E58A00",
}

# --- TissueType ---
# Unknown added 2026-09-14. Five HTAN samples have no tissue call and the curated column in
# per_sample_metadata.csv deliberately refuses to make one; a Tissue track with only two colours
# forced them into Tumour. Grey, so it reads as absence rather than as a third tissue.
TISSUE = {"Normal": "#2E7D32", "Tumour": "#C8102E", "Unknown": "#9CA3AF"}

# --- Compartment ---
COMPARTMENT = {
    "Malignant epithelial": "#C8102E",
    "Normal epithelial":    "#2E7D32",
    "Immune":               "#E58A00",
    "Stromal":              "#1F6FB2",
    "Low-quality":          "#C9CED6",
}

# --- Immune fine states (11) ---
IMMUNE = {
    "CD4_T":"#1F6FB2","CD8_T":"#0072B2","Treg":"#6A4C93","Cycling_T":"#8FB3D9","NK":"#56B4E9",
    "B_cell":"#009E73","Plasma":"#2E7D32","Macrophage":"#C8102E","Monocyte":"#E58A00",
    "DC":"#CC79A7","Mast":"#D55E00",
}

# --- Cell type (celltype_v3): distinct colour PER cell type (tab20 + tab20b), so every type is
#     separable on the UMAP with a legend. Compartment shading (above) is only for the compartment grid. ---
CELLTYPE = {
    "B_cell":"#1f77b4","Basal_like_EMT":"#ff7f0e","Basal_Myoepithelial":"#2ca02c","CD4_T":"#d62728",
    "CD8_T":"#9467bd","Cycling_T":"#8c564b","DC":"#e377c2","Endothelial":"#7f7f7f","HER2_Epithelial":"#bcbd22",
    "HER2_Luminal":"#17becf","Low_Quality_Doublet":"#aec7e8","Luminal":"#ffbb78","Luminal_AR_high":"#98df8a",
    "Luminal_Proliferating":"#ff9896","Luminal_TamR":"#c5b0d5","Macrophage":"#c49c94","Mast":"#f7b6d2",
    "Monocyte":"#dbdb8d","NK":"#9edae5","Normal_Epithelium_Mixed":"#393b79","Normal_Myoepithelial":"#637939",
    "Plasma":"#8c6d31","Stromal_CAF":"#843c39","Treg":"#7b4173",
}

# --- Diverging map for ALL z-score / log2FC / CNV / NES (blue=loss/down, red=gain/up) ---
DIVERGING = LinearSegmentedColormap.from_list("scarlet_div", ["#2C5F8A", "#EDEDE8", "#8A1B2E"])
# --- Sequential for enrichment / -log10(padj) ---
SEQ_RED   = LinearSegmentedColormap.from_list("scarlet_reds", ["#FBEDEF", "#E4899A", "#8A1B2E"])

# status colours for concept mockups
STATUS = {"NOW": "#2E7D32", "JOB": "#E58A00", "LAYER": "#9CA3AF"}
