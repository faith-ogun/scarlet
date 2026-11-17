#!/usr/bin/env python3
"""Consolidate every per-set annotated DAR CSV into ONE supplementary table. Part of the SCARLET analysis code (05_peaks_and_differential_accessibility). Paths are placeholders; see the repository README."""
import csv, glob, os, re

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))  # repo/analysis/_shared/scripts -> repo
files = sorted(glob.glob(os.path.join(ROOT, "analysis", "*", "outputs", "annotated", "*_annotated.csv")))

# compact cell-type / subtype names (used by the DOWN files) -> canonical underscored form
CANON = {
    "BasalMyoepithelial": "Basal_Myoepithelial", "BasallikeEMT": "Basal_like_EMT",
    "Bcell": "B_cell", "CD4T": "CD4_T", "CD8T": "CD8_T", "CyclingT": "Cycling_T",
    "HER2Epithelial": "HER2_Epithelial", "HER2Luminal": "HER2_Luminal",
    "LuminalARhigh": "Luminal_AR_high", "LuminalProliferating": "Luminal_Proliferating",
    "LuminalTamR": "Luminal_TamR", "NormalEpitheliumMixed": "Normal_Epithelium_Mixed",
    "NormalMyoepithelial": "Normal_Myoepithelial", "StromalCAF": "Stromal_CAF",
}
def canon(g):
    return CANON.get(g, g)

def parse(fn):
    """Best-effort provenance from the filename; source_file remains the authoritative key."""
    b = os.path.basename(fn).replace("_annotated.csv", "")
    # Closed (DOWN) cell-type markers
    m = re.match(r"DARs_CellType_(.+)_DOWN$", b)
    if m:
        return ("Layer1b", "cell-type markers (one-vs-rest)", canon(m[1]), "closed")
    # Closed (DOWN) subtype markers
    m = re.match(r"DARs_Subtype_(.+)_DOWN$", b)
    if m:
        return ("Layer1a", "subtype vs other subtypes", canon(m[1]), "closed")
    # Layer 1a — the released epithelial subtype set (Layer1a_epithelial_v627812), both directions
    m = re.match(r"SubtypeDerived_(.+)_(opened|closed)_FDR05FC1$", b)
    if m:
        return ("Layer1a", "subtype vs other subtypes (epithelial, five-level)", canon(m[1]), m[2])
    # Layer 4a, gated and strict, on either CNV coverage version. Without this rule these four
    # sets, 15,008 rows and the ones the Methods actually quotes, fall through to "unknown" and
    # lose their layer, contrast and direction.
    #
    # The version token was v4 only. That is the single narrowest point in the whole cascade: the
    # consolidated table is the only input to both Layer 5 scripts, so a v5 re-gate that landed
    # under a v5 filename would have silently dropped the entire Layer 4a family rather than
    # failing. Both are matched now, and the superseded annotated files must be moved to
    # annotated/_deprecated/ so the family cannot be counted twice.
    # GATED ONLY, since 14 September. The strict arm dropped the unscored nuclei and the gated arm
    # kept them, a distinction that existed only while copy-number coverage was incomplete. With
    # coverage complete nothing is unscored, the two arms are the same contrast on the same 118,272
    # nuclei, and job 5207924 returns 3,374 / 1,599 for both. Matching both counted one contrast
    # twice: the family was 15,008 rows and is 4,973.
    m = re.match(r"DARs_Layer4_v[45]_gated_(gained|lost)_tumour$", b)
    if m:
        return ("Layer4a", "tumour vs normal (all epithelium)",
                "all epithelium", f"{m[1]} in tumour")
    # Layer 1b — the 13 September both-directions re-extraction on the released peak set.
    # These supersede the DARs_CellType_* files above, which carry only the closed side.
    m = re.match(r"CellType_v3_(.+)_(opened|closed)_FDR05FC1$", b)
    if m:
        return ("Layer1b", "cell-type markers (one-vs-rest)", canon(m[1]), m[2])
    # Layer 4a — tumour vs normal, all epithelium pooled
    m = re.match(r"Layer4a_DARs_(Tumour|Normal)$", b)
    if m:
        d = "gained in tumour" if m[1] == "Tumour" else "lost in tumour"
        return ("Layer4a", "tumour vs normal (all epithelium)", "all epithelium", d)
    # Layer 4b — tumour vs normal, per cell type
    m = re.match(r"Layer4b_(.+)_(Tumour|Normal)_DARs$", b)
    if m:
        d = "gained in tumour" if m[2] == "Tumour" else "lost in tumour"
        return ("Layer4b", "tumour vs normal (per cell type)", m[1], d)
    # Layer 1a — subtype (epithelial-restricted), one-vs-rest markers
    m = re.match(r"DARs_(.+)_epithelial_FDR05FC1$", b)
    if m:
        return ("Layer1a", "subtype vs other subtypes (epithelial)", m[1], "opened")
    # Layer 1b — pairwise cell-type contrasts
    m = re.match(r"Layer1b_pairwise_(.+?)_([A-Z].+)_DARs$", b)
    if m:
        return ("Layer1b (pairwise)", m[1].replace("_", " "), m[2], "opened")
    # Layer 1b — cell-type markers (one-vs-rest)
    m = re.match(r"Layer1b_DARs_(.+)$", b)
    if m:
        return ("Layer1b", "cell-type markers (one-vs-rest)", m[1], "opened")
    return ("unknown", "unknown", b, "unknown")

OUTCOLS = ["source_file", "layer", "contrast", "group", "direction",
           "seqnames", "start", "end", "width", "Log2FC", "FDR", "MeanDiff",
           "context", "context_simple", "nearest_gene", "dist_to_TSS",
           "cCRE_class", "is_PLS", "is_pELS", "is_dELS", "is_enhancer"]

outdir = os.path.join(ROOT, "analysis", "_shared", "outputs")
os.makedirs(outdir, exist_ok=True)
outpath = os.path.join(outdir, "SupplementaryTable_S_DAR_cCRE_annotation.csv")

n_rows = 0
per_set = []
with open(outpath, "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=OUTCOLS, extrasaction="ignore")
    w.writeheader()
    for fn in files:
        layer, contrast, group, direction = parse(fn)
        cnt = 0
        for r in csv.DictReader(open(fn)):
            try:
                width = int(float(r["end"])) - int(float(r["start"]))
            except Exception:
                width = ""
            w.writerow({**r, "source_file": os.path.basename(fn), "layer": layer,
                        "contrast": contrast, "group": group, "direction": direction, "width": width})
            cnt += 1
        n_rows += cnt
        per_set.append((os.path.basename(fn), layer, group, direction, cnt))

print(f"consolidated {len(files)} annotated DAR sets -> {n_rows:,} rows")
print(f"written: {outpath}")
print("\nper-set row counts:")
for b, layer, group, d, c in per_set:
    print(f"  {layer:20s} {group:28s} {d:18s} {c:6d}")
