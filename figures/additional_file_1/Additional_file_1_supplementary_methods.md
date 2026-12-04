# Additional file 1: Supplementary Methods

Parameter, provenance and control tables supporting the Methods, numbered Table SM1 to Table SM47 in the order they are first cited in the manuscript, so the Results set the order and the tables cited only in the Methods come last. Supplementary figures are Additional file 2. Supporting datasets for selected tables are provided in Additional file 3.

## Contents

**Study cohorts and data acquisition**

- Table SM1

**A common sample-level schema across six cohorts**

- Table SM2

**Differential accessibility**

- Table SM3

**Assessment of batch integration**

- Table SM4
- Table SM5

**Cell type annotation and the 23 chromatin-defined states**

- Table SM6
- Table SM7

**Label transfer from two external single-cell RNA references**

- Table SM8
- Table SM9

**Copy-number inference and malignancy assignment**

- Table SM10
- Table SM11

**Benchmarking at atlas scale**

- Table SM12

**Germline GWAS risk-variant enrichment**

- Table SM13

**Benchmarking at atlas scale (continued)**

- Table SM14
- Table SM15

**Held-out cohort**

- Table SM16

**Post hoc analyses of the held-out cohort**

- Table SM17

**Normal epithelial differentiation hierarchy**

- Table SM18
- Table SM19
- Table SM20
- Table SM21

**Patient composition of chromatin neighbourhoods**

- Table SM22
- Table SM23

**Tumour-versus-normal differential accessibility**

- Table SM24

**Lineage restriction of tumour-associated chromatin change**

- Table SM25

**Benchmarking at atlas scale (continued)**

- Table SM26

**Candidate transcription factor to enhancer to gene regulons and the four regulatory logics**

- Table SM27

**Sequence models of chromatin accessibility**

- Table SM28

**Motif discovery, cross-cell-type matching and naming**

- Table SM29

**Benchmarking at atlas scale (continued)**

- Table SM30

**Spacing and orientation grammar, and its controls**

- Table SM31
- Table SM32

**External validation of the predicted cistromes against ChIP-Atlas**

- Table SM33

**Peak-to-gene linkage**

- Table SM34

**Confidence tiering and external benchmarking of the link set**

- Table SM35
- Table SM36
- Table SM37
- Table SM38

**Chromosome-conformation maps of primary breast tumours**

- Table SM39

**Lineage-matched contact at fixed peak-gene pairs**

- Table SM40

**Candidate target gene nomination at risk loci**

- Table SM41

**Dimensionality reduction and batch correction**

- Table SM42

**Software**

- Table SM43

**Peak-to-gene linkage (continued)**

- Table SM44

**Chromosome-conformation maps of primary breast tumours (continued)**

- Table SM45

**Multiple-testing correction, thresholds and reproducibility**

- Table SM46

**Software (continued)**

- Table SM47

---

## Study cohorts and data acquisition

**Table SM1. Source cohorts, per-cohort quality floors, the nucleus accounting and the harmonised sample-level fields as instantiated.**

| Cohort | Platform | minFrags / minTSS | Samples, Arrow / atlas | At Arrow stage | Predicted doublets removed | Relabelled `Low_Quality_Doublet` | Analysis set | `TissueType_curated` | `Subtype` |
|---|---|---|---|---|---|---|---|---|---|
| Kumegawa et al. 2022 | Bio-Rad ddSEQ | 3,000 / 8 | 16 / 16 | 12,557 | 171 | 121 | 12,265 | 16 Tumour | 11 Luminal, 3 Basal, 1 HER2, 1 Luminal-HER2 |
| Fang et al. 2024 | 10x Chromium | 2,000 / 4 | 8 / 8 | 35,850 | 1,636 | 9 | 34,205 | 6 Tumour, 2 Normal | 3 Luminal, 3 Luminal_TamR, 2 unassigned |
| Regner et al. 2025 | 10x Chromium | 1,000 / 4 | 16 / 16 | 179,008 | 14,938 | 37,820 | 126,250 | 12 Tumour, 4 Normal | 10 Luminal, 2 Basal, 4 unassigned |
| Bhat-Nakshatri et al. 2024 | 10x Chromium multiome | 1,000 / 4 | 16 / 16 | 79,366 | 4,676 | 2,543 | 72,147 | 16 Normal | 16 unassigned |
| HTAN WUSTL (Terekhanova et al. 2023; Iglesia et al. 2024) | 10x Chromium | 1,000 / 4 | 30 / 29 | 311,965 | 27,323 | 13,038 | 249,530 | 24 Tumour, 5 Unknown | 13 Luminal, 6 Basal, 5 HER2, 5 unassigned |
| ENCODE, Zhang et al. 2021 | single-cell combinatorial indexing ATAC | 1,000 / 4 | 2 / 2 | 19,160 | 1,835 | 219 | 17,106 | 2 Normal | 2 unassigned |
| **Discovery total** | **3 platforms** | | **88 / 87** | **637,906** | **50,579** | **53,750** | **511,503** | **58 / 24 / 5** | **37 / 11 / 6 / 3 / 1 / 29** |
| Held out: Sundaram et al. 2024 | 10x Chromium | the authors' nuclei by barcode (main); 1,000 / 4 (sensitivity) | 16 libraries, 15 donors | 52,959 of the authors' 52,975 (main); 71,024 (sensitivity) | 2,445 (main); 3,097 (sensitivity, one library not scored) | not applicable, never clustered | 50,514 (main); 67,927 (sensitivity) | 16 Tumour | main set: Luminal 5 libraries / 17,506 nuclei, HER2 6 / 19,921, Basal 5 / 13,087; sensitivity set: 22,234, 29,059, 16,634 |
| liftOver | binary md5 85fcb6b6ba87720b6cc4b5a54c6c9d81 (no version string; build identifier `kent source version 494`), `-minMatch=0.95`, UCSC hg19-to-hg38 chain md5 35887f73fe5e2231656504d1f6430900 |  |  |  |  |  |  |  |  |
| T_HT1408, excluded | 23,186 nuclei; median TSS enrichment 6.155 and 1,838 unique fragments, against medians of 9.241 and 6,981 over all 587,327 nuclei after doublet removal; removed before iterative latent semantic indexing |  |  |  |  |  |  |  |  |
| Published counts | Regner et al. 91,048 (their gate: TSS enrichment 8, 1,000 to 100,000 unique fragments); ENCODE/Zhang 16,410; Fang et al. 31,393. Kumegawa et al.'s published gate was used unchanged |  |  |  |  |  |  |  |  |
| AMULET, software | AMULET (Thibodeau et al. 2021), 2021 release patched for NumPy 1.24 or later (`np.object` replaced by `object`), run per sample on all annotated barcodes |    |    |    |    |    |    |    |    |
| AMULET, fragments | I_HT374B1 from its retained file; the other four re-exported from the Arrow files, autosomes only, position-sorted |    |    |    |    |    |    |    |    |
| AMULET, odds ratio | per-sample logistic regression of the AMULET call on log10 valid reads and a `Stromal_CAF` indicator |    |    |    |    |    |    |    |    |
| AMULET, depth-adjusted odds ratio for `Stromal_CAF` | I_HT374B1 4.21, T_HT517B1 1.66 and I_HT365B1 0.12 (10x Chromium); P40 0.43 (Bio-Rad ddSEQ); ENCODE_Breast_53F 0.15 (combinatorial indexing). The two samples making up subcluster C15, I_HT374B1 and I_HT365B1, go in opposite directions |  |  |  |  |  |  |  |  |
| `Low_Quality_Doublet` against AMULET | 2 of 773 flagged, both in I_HT365B1. Median valid reads per sample 1,390 to 7,076, at or below AMULET's detection floor |  |  |  |  |  |  |  |  |
| Notes | Counts are nuclei unless stated. HTAN WUSTL also lost T_HT1408's 22,074 nuclei after doublet removal: 311,965 - 27,323 - 22,074 - 13,038 = 249,530. Bhat-Nakshatri et al.: ATAC half of 10x multiome only (GSE244585, within GSE244594) |  |  |  |  |  |  |  |  |

---

## A common sample-level schema across six cohorts

**Table SM2. The sample-level schema, its levels and the rule attached to each field.**

| Field | Levels | Samples per level | Rule |
|---|---|---|---|
| `Dataset` | 6 | HTAN WUSTL 29, Kumegawa 16, Regner 16, Bhat-Nakshatri 16, Fang 8, ENCODE/Zhang 2 | Cohort of origin, carried on every nucleus and corrected for in Harmony |
| `Platform` | 3 | 10x Chromium 69, Bio-Rad ddSEQ 16, sci-ATAC 2 | Capture chemistry, corrected jointly with `Dataset` rather than nested inside it |
| `Subtype` | 5, plus unassigned | Luminal 37, Basal 11, HER2 6, Luminal_TamR 3, Luminal-HER2 1, unassigned 29 | Unassigned sample-level subtypes are not pooled into a separate subtype. The released nucleus-level subtype contrasts instead use chromatin-derived SubtypeDerived labels (Table SM30) |
| `TissueType_curated` | 3 | Tumour 58, Normal 24, Unknown 5 | Never inferred from a blank cell; Unknown is excluded from analyses that use curated tissue (Table SM11, Fig. 5a). The per-state tumour-versus-normal contrasts define tissue by the normal-tissue whitelist and count Unknown in the tumour arm (Table SM24) |
| Tamoxifen exposure | carried inside `Subtype`, Fang cohort only | 3 `Luminal_TamR` (RT_rep1 to RT_rep3), 3 `Luminal` primary tumours (PT_rep1 to PT_rep3), 2 Normal (NT_rep1, NT_rep2) | `Luminal_TamR` designates tamoxifen-resistant recurrent samples and is treated as a subtype level. No treatment covariate exists in any released artefact; exposure is carried only as the `Subtype` value `Luminal_TamR` |
| The five tissue-unknown samples | I_HT384B1, T_HT384B1, T_HT514B1, T_HT517B1, T_HT545B1 | 5 | Recorded Unknown rather than Tumour; 34,930 analysis-set nuclei |

---

## Differential accessibility

**Table SM3. The consolidated differential-accessibility and annotation table.**

| Quantity | Value |
|---|---|
| Region-by-group rows; sets; distinct 501 bp regions | 448,679; 69; 183,694 |
| Rows by contrast family | cell-type markers 285,196; pairwise 74,447; epithelial subtype 67,015; per-cell-type tumour-versus-normal 17,048; pooled tumour-versus-normal 4,973 |
| Subtype and cell-type families, opened and closed | 220,128 opened, 132,083 closed, 352,211 in total |
| Rows with no nearest gene returned | 162 |
| Genomic context of the annotated rows | 40.69% intronic, 34.79% promoter-proximal, 14.77% distal intergenic; remainder exonic, untranslated-region and downstream |
| cCRE overlap | 444,277 of 448,679 rows (99.02%) and 180,499 of 183,694 regions (98.26%); 3,195 regions none; 91.62% of rows an enhancer-like element |
| Accessible background for comparison | 91.7% of atlas peaks overlap some cCRE, 81.5% enhancer-like, 5.5% promoter-like |
| Peak midpoint to nearest transcription start site, of 24,961 on the same chromosome (Fig. S2b) | 7.1% within 1 kb, 23.1% at 1 to 10 kb, 51.7% at 10 to 100 kb, 18.1% beyond 100 kb [script: build_S1_atlas_qc.py; TSS set `gene_tss.csv`] |
| Luminal_TamR cohort confounding | the underlying Leiden cluster is 94.1% from one cohort's three samples (other samples span 16 to 23 cell types); its 22,417 opened regions are led by a roughly 20 Mb chromosome 14 block at log2 fold change 7 to 9. Subtype and cohort cannot be separated, so the state is not interpreted as a tamoxifen-resistance signature |
| Peak calling background | ArchR's inherited `--nolambda` tests peaks against a global Poisson background only, so copy-number gain can raise a peak's chance of being called; the copy-number screen does not reach this |
| cCRE permutation test | 29 region sets, 229,780 regions (tumour arm from the 30 June baseline: 3,332 gained, 1,566 lost), each against 10,000 size-matched draws from the atlas peaks. These sets are a different revision from this table and are not joined to it on group |
| The 102 recurrent loci | differential in 15 or more of the 37 groups; 1,661 rows, 1,543 (92.9%) closed; chr20 20 loci, chr17 16. None overlaps the ENCODE hg38 version 2 exclusion list (910 regions, 71.6 Mb; 0.016% of all 627,812 peaks overlap it) or ArchR's list. Median MACS score 365.9 against 9.9 atlas-wide. Retained |
| Normalisation | `normBy = NULL`: each nucleus scaled by median(ReadsInTSS)/ReadsInTSS, median library rescaled to `scaleTo` |
| Test | presto `wilcoxauc()`, two-sided rank-sum, normal approximation with continuity and tie correction, equal-sized foreground and bias-matched background; marker motifs use the same test on chromVAR z scores |
| Log2 fold change | ArchR's (summed-count ratio, pseudocount 1 per arm), used for every reported value |
| Correction | Benjamini-Hochberg once per contrast over regions with a non-missing FDR, which is missing where both arm means are zero |
| Notes | All counts on the released 627,812-peak set |

---

## Assessment of batch integration

**Table SM4. Composition-robust integration metrics, three arms on the same nuclei.**

| Metric | Full atlas, unintegrated | Full atlas, Harmony | Balanced, unintegrated | Balanced, Harmony | Balanced, PeakVI |
|---|---|---|---|---|---|
| Principal component regression on `Dataset` | 0.2024 | 0.0188 | 0.3418 | 0.0683 | 0.1451 |
| Cohort variance removed | not applicable | 90.7% | not applicable | 80.0% | 57.6% |
| Graph connectivity | 0.9279 | 0.9277 | 0.8789 | 0.8501 | 0.8452 |
| Batch average silhouette width | 0.7373 | 0.7525 | 0.6969 | 0.7121 | 0.8442 |
| Isolated-label F1 | 0.9708 | 0.9751 | 0.9405 | 0.9481 | 0.8754 |
| Notes | Full atlas: 511,503 nuclei. Balanced: 109,371 nuclei over 50,000 peaks; PeakVI was run on this subsample only. Lower is better for principal component regression, higher for the other three [source: integration_scib_metrics.csv; integration_lisi_v3_by_celltype.csv] |   |   |   |   |

**Table SM5. Integration diagnostics based on the local inverse Simpson's index, and residual cohort structure.**

| Diagnostic | Value |
|---|---|
| Median iLISI over dataset identity, analysis set | 1.000, against a composition ceiling of 1/sum(f^2) = 3.077 |
| Cell states at exactly 1.000 | 22 of 23; Mast the only exception at 1.156 on 206 query nuclei |
| Per-state composition ceilings | 1.05 to 2.77 |
| Fraction of own ceiling reached, states drawn from 5 or 6 cohorts against 4 or fewer | 57.3% against 88.2% |
| `theta` sweep, median iLISI at theta 2, 4, 8 | 1.00, 1.00, 1.00 |
| PeakVI, balanced 109,371-nucleus subsample | 1.26 |
| Same-cohort fraction among 60 nearest neighbours, balanced 50/50 draw at 4,000 nuclei per side | immune 0.837, normal epithelium 0.870, malignant epithelium 0.877, stroma 0.908; across ten further draws each value varies by at most 0.008 |
| Label recovery across cohorts | all 23 states reach 50 or more nuclei in two or more cohorts, and nine of 23 in five or more |
| Notes | Same-cohort neighbour fraction: 0.50 is complete mixing, 1.00 complete separation |

---

## Cell type annotation and the 23 chromatin-defined states

**Table SM6. Resolution of cluster C0.**

| Destination of the 124,098 C0 nuclei | Subclusters | Nuclei | Median TSS enrichment, median fragments |
|---|---|---|---|
| `Low_Quality_Doublet`, below median TSS enrichment 6 | 8 | 51,444 | 4.85 to 5.39; 1,453 to 3,730 |
| `Normal_Epithelium_Mixed` | 8 | 29,645 | 6.07 to 8.28; 4,640 to 26,893 |
| `Basal_Myoepithelial` | 3 | 25,670 | not separately tabulated |
| `Stromal_CAF` | 4 | 13,435 | not separately tabulated |
| `Endothelial` | 1 | 3,271 | not separately tabulated |
| `Luminal` | 1 | 633 | not separately tabulated |
| Subclustering settings | iterative latent semantic indexing, 25,000 tiles, 30 dimensions, two iterations; `harmony::RunHarmony()` over dataset identity; `addClusters()` at resolution 2.0; `set.seed(1)` |  |  |
| Canonical adjudication panel, 24 markers | basal and myoepithelial KRT5, TP63, KRT14, ACTA2; luminal GATA3, ESR1, KRT18; HER2-enriched ERBB2, GRB7; luminal androgen receptor AR; proliferation MKI67, TOP2A; myeloid CD68, CD163; T cell CD3D, CD3E; B cell CD79A, MS4A1; endothelial VWF, PECAM1, CLDN5; fibroblast FAP, PDGFRB; epithelial EPCAM |  |  |
| Notes | Medians over the 565,253 integrated nuclei: TSS enrichment 9.40, 7,171 unique fragments; over the 511,503-nucleus analysis set, 9.88 and 8,110 |   |   |

**Table SM7. Compartment membership of the 23 chromatin-defined states.**

| Compartment | n states | States |
|---|---|---|
| Malignant epithelial | 7 | Basal_like_EMT, HER2_Epithelial, HER2_Luminal, Luminal, Luminal_AR_high, Luminal_Proliferating, Luminal_TamR |
| Normal epithelial | 3 | Basal_Myoepithelial, Normal_Epithelium_Mixed, Normal_Myoepithelial |
| Stromal | 2 | Endothelial, Stromal_CAF |
| Immune | 11 | B_cell, CD4_T, CD8_T, Cycling_T, DC, Macrophage, Mast, Monocyte, NK, Plasma, Treg |
| Nuclei per compartment in the analysis set | malignant epithelial 199,452 (39.0%); immune 119,963 (23.5%); normal epithelial 119,918 (23.4%); stromal 72,170 (14.1%) [script: build_E_compartment_umaps.py] |  |
| Notes | As defined for Figure 1 |   |

---

## Label transfer from two external single-cell RNA references

**Table SM8. The two shared single-cell RNA references and the transfer confidence they return.**

| | HTAN WUSTL Level 4 | Wu et al. 2021, GSE176078 |
|---|---|---|
| Reference cells | 135,083 labelled of 166,005, across 27 annotated objects | 100,064 |
| Vocabulary | `cell_type`, 13 categories | `celltype_major` 9; `celltype_minor` 29 |
| Cells after class-balance downsampling, at most 3,000 per label at a fixed seed | 27,419 | 27,000 major; 59,733 minor |
| Median prediction score, 565,253 integrated nuclei | 0.708 | 0.704 major; 0.526 minor |
| Median prediction score, 511,503-nucleus analysis set | 0.736 | 0.729 major |
| Nuclei above a prediction score of 0.5, analysis set | 73.7% | 79.3% (major) |
| Donor overlap with the discovery atlas | 27 of 27 donors also supply ATAC libraries | no donor in common with any discovery cohort |
| Highest state medians, analysis set | `Endothelial` 0.95, `Normal_Myoepithelial` 0.93 | lowest four in Table SM9 |
| Fine immune annotation, embedding | immune compartment re-embedded alone: iterative LSI, 25,000 variable tiles, 30 dimensions, two iterations; Harmony over dataset; resolution 2.0 |  |
| Fine immune annotation, transfer | against HTAN `cell_type_specific2`: 7 of 27 Level 4 objects, 30,922 cells, at most 1,500 per category |  |
| Fine immune annotation, consensus | subclusters assigned to eleven classes by consensus of four sources: HTAN `cell_type`, Wu `celltype_minor`, this fine HTAN transfer, and marker gene activity | `celltype_minor` is one of the four sources |

**Table SM9. The six cohort-dominated states, with their transfer confidence.**

| Cell state | Dominant cohort | Share | Median score, HTAN | Median score, Wu major |
|---|---|---|---|---|
| `Luminal_AR_high` | HTAN WUSTL | 97.6% | 0.37 | 0.61 |
| `Luminal_TamR` | Fang 2024 | 94.2% | 0.32 | 0.38 |
| `HER2_Luminal` | HTAN WUSTL | 93.5% | 0.41 | 0.87 |
| `HER2_Epithelial` | HTAN WUSTL | 93.0% | 0.46 | 0.79 |
| `Plasma` | HTAN WUSTL | 91.0% | 0.88 | 0.72 |
| `B_cell` | HTAN WUSTL | 90.0% | 0.59 | 0.58 |
| Vocabulary coverage | neither reference holds a category for `CD4_T`, `CD8_T`, `Treg`, `Cycling_T` or `NK`, and neither holds a HER2 category at all |  |  |  |

---

## Copy-number inference and malignancy assignment

**Table SM10. Copy-number inference: parameters, scope, the gate and its two limitations.**

| Item | Value |
|---|---|
| Caller and reference | epiAneufinder v1.1.5; BSgenome.Hsapiens.UCSC.hg38 |
| Parameters | `windowSize = 1e6`; ENCODE hg38 version 2 exclusion list; minimum 1,000 fragments per nucleus; chrX, chrY, chrM excluded; segmentation `k = 4`; all else default |
| Initial scope | 53 of 87 samples on a shared autosomal grid of 2,296 1 Mb bins; 370,612 scored nuclei |
| Extension to 87 samples | the other 34 samples projected onto the frozen scoring direction |
| Gate | score above 4.9062, the 99th percentile of the 119,963 atlas immune nuclei |
| Calibration | the 1.00% immune rate holds by construction; calibration rests on agreement between per-sample and global thresholds and on the reference-free two-component mixture crossover at 1.295 |
| Calls | 59,835 of 511,502 scored nuclei, 11.70% |
| Rate by compartment | malignant-candidate epithelial 25.63% of 199,451; normal epithelial 5.13% of 119,918; stromal 1.90% of 72,170; immune 1.00% of 119,963 |
| Normal-tissue samples, normal epithelium | Bhat-Nakshatri (16) 0.11% to 0.65%, median 0.32%; Regner (4) 0.1% to 0.4%; ENCODE (2) 0.18% to 0.20%. The two Fang normals are under Limitation 2 |
| Limitation 1, depth | in diploid immune nuclei the called fraction rises with depth, from 0.02% in the shallowest decile (median 1,356 fragments) to 4.25% in the deepest (26,669), while the median score stays nearly flat |
| Limitation 2, the two Fang normals: called rate | 43.2% and 46.9%, against 0.11% to 0.65% in other normal samples |
| Limitation 2, where the gain sits | a contiguous clonal gain over chr1:201 to 208 Mb in 76% of their nuclei, three to four times the rate in the same cohort's tumours |
| Limitation 2, causes excluded | depth, data quality and accessibility at the locus; the same samples' single-nucleus RNA does not reproduce the gain (RNA rows below) |
| Limitation 2, what the source study reports | Fang et al., with no copy-number analysis, report tumour-like expression in luminal cells of the same two samples |
| Limitation 2, age | both normals are older than the six tumours (60 to 70 against 50 to 60) |
| Limitation 2, donors | two donors, as independently prepared libraries: 47 shared among the top 5,343 barcodes, 39 expected by chance (GSM7681693 and GSM7681694) |
| Limitation 2, tissue | supplied fresh-frozen by NDRI; surgical procedure not recorded |
| Limitation 2, handling | no sample is excluded; Fang copy-number calls are flagged wherever used |
| RNA check, data | single-nucleus RNA-seq of the same eight samples, deposited by Fang et al. (GSE240112) |
| RNA check, method | infercnvpy 0.6.1: window 51 genes, step 5; genes with a mean count of at least 0.01 in the reference |
| RNA check, references | normal-breast single-nucleus RNA from two other studies, each used once as reference and once as null: Kumar et al. 2023 (20 women) and Bhat-Nakshatri et al. 2024 (16 pools of donors) |
| RNA check, design | basal nuclei compared with basal and luminal with luminal; the decision rule was fixed before the run |
| RNA check, result at chr1:201 to 208 Mb | 0.16% to 0.22% of NT7 and NT8 myoepithelial nuclei called gained, against a median of 0.68% to 0.86% (maximum 2.4% to 4.2%) in the 33 reference units [scripts: fang_rna_cnv_external.py; job 5434178] |
| RNA check, positive control | the same procedure called arm-level changes in all six Fang tumour samples, in both orders |
| RNA check, conclusion | the chromatin-inferred gain is not reproduced in RNA |
| Cohort-wide signal, location | focal, chr1:151 to 155 Mb, the same size in every Fang sample and cell type |
| Cohort-wide signal, median score over the region | normals' myoepithelial nuclei 0.41 to 0.44; their fibroblast nuclei 0.38 to 0.41; tumour nuclei 0.39 to 0.48; every reference unit 0.00 |
| Cohort-wide signal, spread | tumours and normals from three tissue sources [scripts: chr1_profile.py, band_summary.py, fang_rna_cnv_fibroblast.py; jobs 5434203, 5434213] |
| Cohort-wide signal, reading | shared across cell lineages and donors, so not a somatic clone; a property of this cohort's samples or their processing |
| BRCA1 | not reported: no 1 Mb bin covers chr17:43,044,295, so the per-gene tables report 19 genes |

**Table SM11. Percentage of nuclei above the 4.9062 gate, by curated tissue, with the number of scored nuclei in brackets.**

| Cell state | Tumour tissue | Normal tissue |
|---|---|---|
| `Luminal_Proliferating` | 44.32 (28,380) | 0.00 (167) |
| `HER2_Luminal` | 34.54 (7,666) | 0.00 (40) |
| `Luminal_TamR` | 29.92 (12,441) | 0.00 (41) |
| `Basal_like_EMT` | 29.27 (34,165) | 0.00 (233) |
| `HER2_Epithelial` | 27.06 (5,596) | 0.00 (36) |
| `Luminal_AR_high` | 15.51 (10,456) | 0.00 (48) |
| `Luminal` | 15.23 (76,469) | 0.19 (8,042) |
| `Normal_Epithelium_Mixed` | 12.01 (10,982) | 0.33 (46,390) |
| `Normal_Myoepithelial` | 0.64 (12,941) | 20.62 (20,919) |
| `Basal_Myoepithelial` | 0.36 (841) | 0.34 (24,740) |
| `Stromal_CAF` | 1.29 (31,337) | 0.25 (17,476) |
| `Endothelial` | 0.28 (8,202) | 0.06 (10,268) |
| Immune, 11 states | 0.38 to 1.59 | 0.00 to 1.85 |
| `Normal_Epithelium_Mixed`, pooled | 2.82%, 1,646 of 58,452 nuclei | aneuploid epithelium inside tumours; the state is not relabelled |
| `Normal_Myoepithelial`, provenance of its flagged nuclei | 4,289 of 4,415, 97.1%, from two Fang normal samples at 44.8% and 48.3% | `Basal_Myoepithelial` of the same lineage sits at 0.36% and 0.34% |
| Notes | The 34,930 tissue-unknown nuclei are excluded |   |

---

## Benchmarking at atlas scale

**Table SM12. The four subtype contrast groups and the data behind them.**

| Group | Nuclei | Total fragments | Mean fragments per nucleus | Opened regions | Closed regions | Opened regions in copy-gained bins |
|---|---|---|---|---|---|---|
| Luminal | 132,560 | 1.71 x 10^9 | 12,933 | 1,423 | 1,859 | 141 (9.9%) |
| Basal | 41,047 | 5.61 x 10^8 | 13,677 | 10,044 | 11,038 | 1,476 (14.7%) |
| HER2 | 13,358 | 2.17 x 10^8 | 16,227 | 4,280 | 1,099 | 2,779 (64.9%) |
| Luminal_TamR | 12,487 | 1.43 x 10^8 | 11,487 | 22,417 | 14,855 | 5,671 (25.3%) |
| All four | 199,452 | 2.64 x 10^9 | 13,216 | 38,164 | 28,851 | 10,067 (26.4%) |
| Copy-gain flag | a 1 Mb bin is gained for a subtype when its pseudobulk exceeds that subtype's own genome-wide median plus three scaled median absolute deviations (MAD x 1.4826); there is no normal reference column (48 of the 53 columns are tumour pseudobulks, the other 5 HTAN samples of unrecorded tissue). A subtype's profile is the mean over the first-pass samples assigned to it by the plurality `SubtypeDerived` label of their nuclei: Luminal 37, Basal 10, HER2 3, Luminal_TamR 3 [script: firstpass_sample_subtype.py] |   |   |   |   |   |
| Region count against data volume (Fig. 2a) | over the four subtype contrasts, Pearson r between nuclei and opened regions -0.61 (raw counts) and between log10 total fragments and log10 opened regions -0.78. The 23 cell-type contrasts are drawn behind and enter the fitted line, but neither coefficient |   |   |   |   |   |
| Flagged regions | flagged and retained |   |   |   |   |   |
| Notes | Regions at FDR <= 0.05 and absolute log2 fold change >= 1. The copy-gain flag uses the 53-sample first copy-number pass |   |   |   |   |   |

---

## Germline GWAS risk-variant enrichment

**Table SM13. Variant sets, screen design and the robustness of the lineage-matched omnibus.**

| Item | Value |
|---|---|
| Fine-mapped set (primary) | Fachal et al. (Nat Genet 2020;52:56-73), 11,289 credible causal variants across 149 regions, lifted GRCh37 to GRCh38 with `pyliftover`, 4 unmapped dropped; autosomal sets 11,276 overall, 1,236 ER-positive, 646 ER-negative (Fig. S16d) |
| Cross-check set | NHGRI-EBI GWAS Catalog release `2026/07/10`: 5,578 distinct breast positions, 179 ER-positive, 196 ER-negative or triple-negative; overall is their union rather than a complement |
| Variant-carrying peaks, overall / ER-positive / ER-negative | Fachal 1,750 / 186 / 84; Catalog 932 / 36 / 48 |
| Foregrounds in the released screen | 3 subtype-versus-subtype, 22 one-versus-rest of the 23 states (Normal_Epithelium_Mixed skipped at 1 region against a ten-region minimum), 2 tumour-versus-normal, Luminal_TamR tested at cell-type level only; 27 foregrounds by 6 variant sets, 162 rows [script: l5_measured_breadth_screen.py] |
| Omnibus on measured accessibility breadth | matched 64 observed against 28.43 expected, 2.251-fold; crossed 24 against 22.17, 1.082-fold; ratio 2.080 at exact p = 0.0012 over 4,096 arrangements |
| Omnibus on the released breadth proxy | 1.772-fold at p = 0.0073, against 0.0205 under the free shuffle; without the two tumour-derived foregrounds 1.547-fold at p = 0.0234 rather than 0.0522 |
| Locus structure | the 1,236 ER-positive variants fall in 51 distinct 1 Mb windows and the 646 ER-negative in 24, of which 42 and 22 contain a credible causal variant inside a peak |
| Leave-one-locus-out, 60 LD blocks, measured breadth | 0 of 60 single drops exceeds p = 0.05; worst chr2:18.0 Mb at 0.0076, then chr8:101 Mb 0.0049 and chr11:69 Mb 0.0046; dropping chr6:19.5 Mb gives 0.00024 [script: l5_locus_level_null.py] |
| Two strongest loci dropped together | 1.631-fold at p = 0.0322 |
| The same family on the DAR-set-membership proxy | worst single drop 0.0432; chr11:69 Mb 0.0193; two strongest together 0.1230 |
| Contact at the risk elements (Fig. 9b), data | Yost et al. TCGA-HiChIP deposited CNV-corrected FitHiChIP loop table, 8 luminal and 4 basal tumours |
| Contact at the risk elements, statistic | a peak's contact in an arm is the sum, over loops with an anchor in its 10 kb bin, of each loop's mean normalised count across that arm's tumours; statistic log2((luminal + 1) / (basal + 1)) |
| Contact at the risk elements, ER test | ER-positive-only peaks (183 at a loop anchor) against ER-negative-only (79), one-sided Mann-Whitney |
| Contact at the risk elements, background | each class also against breadth-matched peaks with no credible causal variant (564,519 at an anchor), within six measured-breadth strata, 2,000 resamples, two-sided add-one p, seed 1 [script: s9_yost_contact_test.py] |
| Luminal tumour-gained regions, measured-breadth null | the 1,832 regions Luminal cells gain in tumour (Table SM24) [script: l5_measured_breadth_screen.py] |
| Measured-breadth null, `fachal_strong` | 12 observed against 2.471 expected, 4.86-fold, permutation p 5.0e-05, Benjamini-Hochberg adjusted across all 528 tests 0.0066 |
| Measured-breadth null, `fachal_ERpos` | 6 against 0.563, 10.65-fold, adjusted 0.012 |
| Measured-breadth null, `fachal_overall` | 14 against 5.809, 2.41-fold, adjusted 0.078 |
| Measured-breadth null, controls | the 5,101 regions Luminal cells lose, 5 against 6.979 on `fachal_strong` (0.72-fold); Normal_Myoepithelial gained, 4 against 3.40 (1.18-fold) |
| Luminal tumour-gained regions, copy-clean | regions in copy-gained 1 Mb bins removed from the foreground and the null universe together (Table SM25) [script: l5_copyclean_rerun.py, 20,000 draws, seed 1] |
| Copy-clean, `fachal_strong` | 9 of 1,550 against 2.02, 4.45-fold, p 0.0003 |
| Copy-clean, `fachal_ERpos` | 3 against 0.45, 6.68-fold, p 0.0106 |
| Copy-clean, `fachal_overall` | 11 against 4.85, 2.27-fold, p 0.0100 |
| Copy-clean, share in copy-gained territory | 15.39% of the gained set against 3.45% of the lost set from the same samples |
| Without the five unrecorded-tissue samples | the 1,918 regions Luminal cells gain in tumour in the curated-tumour rerun (Table SM24), 637 shared with the primary 1,832, scored on the same null and copy-clean universe; nominal p [script: l5_curated_tumour_arm_sensitivity.py, 20,000 draws, seed 1] |
| Without them, `fachal_strong` | 8 against 2.58, 3.10-fold, p 0.0054; copy-clean 8 of 1,617 against 2.10, 3.81-fold, p 0.0011 |
| Without them, `fachal_ERpos` | 2 against 0.59, 3.39-fold, p 0.11; copy-clean 2 against 0.47, p 0.080 |
| Without them, `fachal_overall` | 11 against 6.07, 1.81-fold, p 0.044; copy-clean 11 against 5.03, 2.19-fold, p 0.014 |
| Without them, controls | the 4,726 lost regions, 4 against 6.47 on `fachal_strong` (0.62-fold); Normal_Myoepithelial gained, 3 against 2.34 (1.28-fold) |
| Without them, loci | the 8 `fachal_strong` regions lie at six loci, five of which also hold primary regions: 10q22 (chr10:79.13 Mb), 11q13.3 (the same element as the primary set), 19p13.11 (three regions), 2q35 and 5q11.2; the sixth is at chr14:36.77 Mb |
| Luminal tumour-gained regions, loci | the 12 `fachal_strong` regions lie at ten loci |
| Loci, chromosomes 1 to 8 | 1q22 (two regions, chr1:155.18 Mb), 2q31.1 (chr2:171.56 Mb), 2q35 (chr2:217.09 Mb), 5q11.2 (chr5:56.62 Mb), 8q22.3 (chr8:101.39 Mb) |
| Loci, chromosomes 10 to 19 | 10q22.3 (chr10:79.13 Mb), 11q13.3 (chr11:69,515,134-69,515,634, the element of Fig. 9d), 16q23.2 (chr16:80.62 Mb, inside the window of Fig. S25), 17q25.3 (two regions, chr17:79.79 to 79.81 Mb), 19p13.11 (chr19:18.43 Mb) |
| Regions carrying ER-positive variants | six: the two 1q22 regions and those at 2q31.1, 2q35, 8q22.3 and 11q13.3 |
| Scope of the variant sets | the fine-mapped ER flags mark strong signals only, and BCAC fine-mapping stratifies on oestrogen receptor status alone, so no HER2 set exists. The GWAS Catalog trait filter admits non-cancer breast traits, biasing the overall Catalog set towards the null; the ER-stratified Catalog sets and the Fachal sets are unaffected |
| Fachal oestrogen-receptor flags | `ERneg`, `ERpos` and `ERneutral` mark strong-signal rows only: 646, 1,238 and 3,233 of 5,117; the 5,973 moderate and 199 unlabelled rows carry none. Two of the four variants lost in liftOver were ER-positive, so 1,238 rows give the 1,236 positions used above |
| Partitioned heritability, breast arms | Luminal ranks first of 23 for the ER-positive and overall breast arms (p = 8.7e-07, 2.2e-06 and 8.6e-06); 9 of the 25 tests passing Bonferroni correction over 276 are breast traits, each in a luminal-lineage state. ER-negative: no cell type passes correction; strongest Luminal_Proliferating, p = 0.037 |
| Partitioned heritability, autoimmune and neurological | Luminal ranks 21st of 23 for inflammatory bowel disease (p = 0.977), 20th for rheumatoid arthritis (p = 0.990) and 19th for Alzheimer's disease (p = 0.797); immune states rank first for both autoimmune traits (p of order 1e-10) and myeloid states for Alzheimer's disease |
| Partitioned heritability, other cancers and endometriosis | ovarian cancer and endometriosis return no cell type at any threshold; prostate cancer returns HER2_Epithelial (p = 0.0041) and Luminal (p = 0.0057), neither passing correction |
| Partitioned heritability, strongest single result | Stromal_CAF on height (p = 5.2e-12) |
| ER-stratified contact (Fig. 9b) | deposited copy-number-corrected HiChIP loop table: peaks carrying only ER-positive credible causal variants (n = 183), median log2 luminal over basal contact +0.258; only ER-negative variants (n = 79), -0.101; one-sided Mann-Whitney U = 9,026, p = 0.000705; against breadth-matched peaks carrying no credible variant, ER-positive p = 0.0005 and ER-negative p = 0.075 |

---

## Benchmarking at atlas scale (continued)

**Table SM14. The six null models applied to the same 528 variant-enrichment tests.**

| Null | What it matches on | Draw | q < 0.05, BH within trait | q < 0.05, BH across 528 |
|---|---|---|---|---|
| Length only (uniform) | nothing beyond region count; all peaks are 501 bp | binomial over 627,812 peaks | 30 | 22 |
| Shuffled | membership of at least one differential set, set size preserved | hypergeometric over 183,694 peaks | 16 | 11 |
| Measured accessibility breadth | breadth across the 23 `celltype_v3` groups, seven strata | stratified hypergeometric over 627,812 peaks, 20,000 draws | 24 | 14 |
| Differential-set membership breadth | number of differential sets a peak belongs to | stratified binomial over 627,812 peaks | 4 | 3 |
| Differential-set breadth, without replacement | as above | stratified hypergeometric over 627,812 peaks | 4 | 3 |
| Shuffled plus differential-set breadth | set size and breadth profile together | stratified hypergeometric over 183,694 peaks | 4 | 3 |
| The 14 tests clearing the measured-accessibility null | 13 come from three of the five Fachal et al. credible sets (overall 5, ER-positive 4, strong 4) and one from GWAS Catalog ER-negative associations. All 14 also clear the length-only null when both are corrected across all 528 tests; under within-trait correction 13 do, the exception being the Layer4b Normal_Myoepithelial gained-in-tumour set against Catalog ER-negative variants (16.4-fold, q = 0.040 under the measured null; q = 0.069 within trait and 0.030 across 528 under length only) |   |   |   |
| Notes | 66 foregrounds by eight variant sets. The five released nulls are exact (direct convolution) and corrected within trait; the measured-accessibility null is stratified Monte Carlo, corrected across all 528, and is the one quoted throughout [script: l5_padj_flat528.py]. Fig. 2c draws rows 1, 3, 4 and 6 and Fig. S9a adds row 2, all from the across-528 column |   |   |   |

**Table SM15. Positive and negative controls for the breadth-matched null.**

| Factor (expected role) | Luminal | Basal | HER2 | Luminal_TamR |
|---|---|---|---|---|
| FOXA1 (luminal master regulator) | 3.84 | 0.81 n.s. | 2.24 | 3.62 |
| GATA3 (luminal master regulator) | 3.55 | 0.73 n.s. | 1.78 | 2.44 |
| TFAP2C (luminal-associated) | 3.27 | 1.18 | 2.60 | 2.72 |
| SOX9 (basal-associated) | 1.29 | 5.45 | 1.01 n.s. | 2.39 |
| RELA (immune, expected absent) | 1.21 | 1.95 | 1.66 | 2.46 |
| NFKB1 (immune, expected absent) | 1.01 n.s. | 2.16 | 2.18 | 3.05 |
| Notes | Fold enrichment of each factor's ChIP-Atlas peaks in each subtype's opened regions, under the measured-accessibility null (same strata, 20,000 draws, same seed), corrected across these 24 tests. n.s., not significant at q < 0.05. In Luminal, RELA q = 0.044 and SOX9 q = 0.035 |   |   |   |

---

## Held-out cohort

**Table SM16. The held-out cohort: source, cell gates, per-library counts and the pre-specified analyses.**

| Library | Subtype | Discovery first-pass gate, TSS 4 and 1,000 fragments (sensitivity) | Authors' Tables S1 and S2 | Authors' nuclei in the Arrow files (main) | Authors' fragment floor | Recount at that floor | After doublet removal, main | After doublet removal, sensitivity |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| BRCA_08499A64 | Luminal | 3,078 | 2,552 | 2,552 | 10,000 | 2,552 | 2,487 | 2,984 |
| BRCA_11D015DD | HER2 | 1,039 | 748 | 748 | 10,000 | 749 | 743 | 1,029 |
| BRCA_14AD76EE | Luminal | 3,967 | 3,209 | 3,209 | 10,000 | 3,209 | 3,107 | 3,810 |
| BRCA_1D939DC3 | HER2 | 3,153 | 2,620 | 2,620 | 10,000 | 2,620 | 2,552 | 3,054 |
| BRCA_2A65DC63 | Basal | 4,596 | 3,819 | 3,819 | 10,000 | 3,819 | 3,674 | 4,385 |
| BRCA_5C54B79C | Luminal | 3,559 | 2,812 | 2,811 | 16,000 | 2,811 | 2,732 | 3,433 |
| BRCA_7C6A3AE4 | Basal | 3,465 | 2,655 | 2,654 | 10,000 | 2,654 | 2,584 | 3,345 |
| BRCA_8D1E6006_T1 | HER2 | 4,267 | 3,408 | 3,406 | 10,000 | 3,407 | 3,290 | 4,085 |
| BRCA_8D1E6006_T2 | HER2 | 8,007 | 6,693 | 6,692 | about 6,400 | 6,696 | 6,245 | 7,366 |
| BRCA_94AF19F0 | HER2 | 6,505 | 2,190 | 2,190 | 10,000 | 2,192 | 2,143 | 6,082 |
| BRCA_A91AADEA | Luminal | 1,318 | 997 | 996 | 10,000 | 996 | 987 | 1,301 |
| BRCA_C147AAD5 | HER2 | 8,098 | 5,225 | 5,220 | 8,000 | 5,220 | 4,948 | 7,443 |
| BRCA_C9C8D426 | Luminal | 10,706 | 9,007 | 9,003 | 10,000 | 9,006 | 8,193 | 10,706 (not scored) |
| BRCA_CB96A542 | Basal | 3,566 | 2,773 | 2,773 | 10,000 | 2,774 | 2,697 | 3,439 |
| BRCA_CC102C17 | Basal | 927 | 653 | 653 | 10,000 | 653 | 649 | 919 |
| BRCA_DD69EDE9 | Basal | 4,773 | 3,614 | 3,613 | 10,000 | 3,613 | 3,483 | 4,546 |
| **Total, 16 libraries and 15 donors** | Luminal 5, HER2 6, Basal 5 | **71,024** | **52,975** | **52,959** | | **52,971** | **50,514** | **67,927** |
| Kept out of discovery | no iterative LSI, Harmony, clustering, annotation, reference transfer, copy-number or peak calling was run on these libraries in discovery; the 565,253-barcode, 87-sample discovery annotation table contains no held-out barcode |   |   |   |   |   |   |   |
| Source | Genomic Data Commons open-access archive `Cancer_scATACseq_data.tar.gz`: 16 tabix-indexed breast fragment files, MD5 recorded at staging, genome build hg38 (verified from the coordinates); controlled-access alignments and reads not used |   |   |   |   |   |   |   |
| Subtype | the source study's scmod2 call per library (its Tables S3 and S7), checked for all 16 |   |   |   |   |   |   |   |
| Main set | the source study's breast nuclei, matched by barcode to its Tables S1 (tumour, 49,425) and S2 (non-tumour, 3,550). 52,959 of the 52,975 are in the Arrow files; the other 16 fall just below the first-pass gate in our build (TSS enrichment 3.944 to 3.999 against the authors' 4.001 to 4.019; ArchR 1.0.3 against 0.9.4); fragment counts agree to within 2 |   |   |   |   |   |   |   |
| The authors' gate, recovered | per-library minima of Tables S1 and S2: TSS enrichment at least 4; fragment floor 10,000 to 10,121 in 13 libraries, 16,028 in BRCA_5C54B79C, 8,001 in BRCA_C147AAD5, 6,404 in BRCA_8D1E6006_T2. Cutting at those floors retains 52,971 nuclei against the authors' 52,975, no library differing by more than 5 |   |   |   |   |   |   |   |
| Choice of main set | 18,065 nuclei pass the discovery first-pass gate but are not in the authors' set, 4,315 of them from BRCA_94AF19F0, whose fragment counts are bimodal. Discovery followed that gate with a cluster-based clean-up (Table SM1), which cannot be applied to a cohort never clustered with the atlas, and these nuclei carry no author label |   |   |   |   |   |   |   |
| Doublet removal, call | `addDoubletScores(k = 10, knnMethod = "UMAP", LSIMethod = 1)` and `filterDoublets(filterRatio = 1)` as in discovery, per library, per set, one thread |    |    |    |    |    |    |    |
| Doublet removal, ceiling | `filterRatio x n^2 / 100,000`: at most 2,445 removals from the main set and 4,243 from the first-pass set |    |    |    |    |    |    |    |
| Doublet removal, removed | 2,445 from the main set (the ceiling in every library), leaving 50,514; 3,097 from the first-pass set, leaving 67,927 |    |    |    |    |    |    |    |
| Doublet removal, one library unscored | in the first-pass set ArchR returned no calls for BRCA_C9C8D426 (UMAP reprojection R² 0.807, below its 0.9 safeguard), so its 10,706 nuclei were kept unfiltered; it was scored in the main set |    |    |    |    |    |    |    |
| One donor, two libraries | BRCA_8D1E6006_T1 and _T2 come from one donor (TCGA-A2-A0EY): separate through Arrow creation and doublet removal, merged for every donor-level test, which therefore counts 15 donors |   |   |   |   |   |   |   |
| Region set | the 627,812 discovery regions, fixed before any held-out result was examined; accessibility counted from held-out fragments [jobs 5350775, 5353497, 5354274, 5355153] |   |   |   |   |   |   |   |
| Annotation test, embedding | `addIterativeLSI()` on each set at the discovery settings (Table SM42), 30 dimensions, no Harmony (one source cohort) |    |    |    |    |    |    |    |
| Annotation test, clusters | main set clustered by Leiden at resolution 0.4 on a k = 20 nearest-neighbour graph of the L2-normalised LSI, seed 0, giving 17 clusters |    |    |    |    |    |    |    |
| Annotation test, compartment calls | marker compartment per cluster from the 24-gene panel (Table SM6) by highest mean z-scored gene activity, a proliferation-led call taking the next-highest [scripts: stepC2_tests.R, stepC2_functions.R; source: stepC2_test1_marker_clusters.csv, stepC2_test1_marker_zscores.csv] |    |    |    |    |    |    |    |
| Reference transfer for the annotation test | `addGeneIntegrationMatrix()` on the holdout `GeneScoreMatrix` in each set's own LSI, against HTAN WUSTL `cell_type` (27,419 reference cells over 13 labels) and Wu et al. `celltype_major` (27,000 over 9), at most 3,000 cells per label at `set.seed(1)`, `addToArrow = FALSE`, Seurat v5.5.0, as in discovery (Table SM8) |  |  |  |  |  |
| Nuclei tested, main set | the 46,968 of 50,514 nuclei the authors label Tumour; per donor 411 (BRCA_CC102C17) to 9,030 (BRCA_8D1E6006, two libraries) |    |    |    |    |    |    |    |
| Nuclei tested, sensitivity set | the 35,316 of 67,927 nuclei both references call epithelial (HTAN Tumor, Luminal mature, Luminal progenitor or Basal progenitor; Wu Cancer Epithelial or Normal Epithelial) |    |    |    |    |    |    |    |
| Nuclei tested, sensitivity set labels | 30,119 carry the authors' Tumour label, 1 their Fibroblast label and 5,196 no label |    |    |    |    |    |    |    |
| Nuclei tested, sensitivity set per donor | 41 (BRCA_A91AADEA) to 9,038; BRCA_94AF19F0 contributes 273 nuclei holding 164,190 reads in the regions [source: stepC2_donors_authors_gate.csv, stepC2_donors_first_pass_gate.csv] |    |    |    |    |    |    |    |
| Pre-specification | the three analyses, their statistics, one-sided directions and comparison sets were fixed before any held-out statistic was computed [source: _brain/DECISION_holdout_stepC2_tests_2026-10-18.md] |   |   |   |   |   |   |   |
| Analysis (i), annotation agreement | compartment crosswalks from each reference vocabulary and from the marker calls to the authors' eight categories (Perivascular agrees with Fibroblast or Endothelial; the marker B-cell compartment with B or Plasma); agreement and Cohen's kappa, with recall per authors' category |   |   |   |   |   |   |   |
| Analysis (i), result | agreement 71.1% (kappa 0.262) for HTAN WUSTL transfer, 62.3% (0.208) for Wu et al. transfer, 90.2% (0.478) for the marker panel; marker-panel recall 0% for the authors' T, myeloid and endothelial categories, which fell in clusters called otherwise [source: stepC2_test1_summary.csv, stepC2_test1_recall.csv] |   |   |   |   |   |   |   |
| Analysis (ii), result, main set | 27,029 of 29,743 regions concordant (90.9%; 72.0% to 93.7% per set; one-sided binomial p <= 8.6e-50 per set); pooled donor permutation p = 9.9e-05 (75 of 756,756 assignments at or above the observed summed effect); per-set permutation p <= 0.0023 for five sets and 0.072 for HER2 closed (1,099 regions) [source: stepC2_test2.csv] |   |   |   |   |   |   |   |
| Analysis (ii), result, sensitivity set | 25,602 of 29,743 concordant (86.1%); pooled permutation p = 0.0011 |   |   |   |   |   |   |   |
| Analysis (iii), result | main set: medians 0.051 (ER-positive only) and 0.030 (ER-negative only), W = 8,283, one-sided p = 0.21, W/(n1 n2) = 0.530; sensitivity set: 0.055 and 0.061, W = 7,993, p = 0.38, 0.512 [source: stepC2_test3.csv] |   |   |   |   |   |   |   |

---

## Post hoc analyses of the held-out cohort

**Table SM17. Post hoc analyses of the held-out cohort: definitions, parameters and results.**

| Analysis | Definition | Result |
|---|---|---|
| Status | defined after the pre-specified results had been examined and fixed before any analysis below was run; 5-disc and 5b were fixed before the state transfer returned any statistic. p values are nominal and uncorrected [source: _brain/PLAN_holdout_posthoc_2026-10-19.md; scripts: stepD_functions.R, stepD1_pseudobulk.R, stepD2_cellstates.R, posthoc_1_discovery_test3.R, posthoc_2to4_test3_controls.R, posthoc_5and6_cellstates.R, posthoc_7_celltype_regions.R] |   |
| Pseudobulk | per-region counts at the 627,812 peaks per held-out donor and author label, per held-out donor in the sensitivity set, and per discovery sample and `celltype_v3` state (1,497 groups); tumour nuclei and reads per held-out donor match the pre-specified run for all 15 donors [job 5358979] |   |
| Discovery donors for analysis (iii) | tumour samples (`TissueType_curated`) with clinical subtype Luminal or Basal; at least 20 nuclei per donor | 31 Luminal (HTAN WUSTL 12, Kumegawa 9, Regner 9, Fang 1) and 11 Basal (HTAN WUSTL 6, Kumegawa 3, Regner 2) |
| Discovery donors, merging | HTAN WUSTL donors merged on the HT identifier, Regner Patient14a and 14b merged, Fang PT_rep1 to PT_rep3 one donor |  |
| Discovery donors, tumour epithelium | the seven `SubtypeDerived` states |  |
| 1a, discovery, all cohorts | statistic of analysis (iii) | W/(n1 n2) = 0.655, p = 2.4e-05 |
| 1a-alt | as 1a, adding the three normal epithelial states in tumour samples | 0.646, p = 6.5e-05 |
| 1b, HTAN WUSTL only | 12 Luminal against 6 Basal donors | 0.667, p = 5.6e-06 |
| 1c, cohort-adjusted | per region, log2(CPM + 1) regressed on subtype and cohort over the three cohorts holding both subtypes; the subtype coefficient replaces the difference | 30 Luminal, 11 Basal; 0.653, p = 3.0e-05 |
| 1d, five against five | 2,000 random draws of five Luminal and five Basal donors at seed 1, within HTAN WUSTL and across all cohorts | p < 0.05 in 100.0% and 99.2% of draws; 5th percentile of W/(n1 n2) 0.623 and 0.585 |
| 2, local copy-number background | each region's donor log2(CPM + 1) minus that donor's median over all regions within 5 Mb either side | held-out main 0.570, p = 0.034; sensitivity 0.528, p = 0.23; discovery 1a donors 0.608, p = 0.0023 |
| 2, copy-clean restriction | per donor and 10 Mb bin, log2(tumour / pooled non-tumour coverage) centred per donor; regions dropped where any Luminal or Basal donor reaches an absolute value of 0.2 | every one of 310 bins flagged in every set (37% to 78% of bins per held-out donor), leaving no region; not computable |
| 3, breadth-matched background | the median of each risk class against the medians of 2,000 draws of peaks carrying no credible causal variant, matched within the six breadth strata, seed 1, two-sided add-one p | held-out main: ER-positive only 0.051 against -0.003 (p = 0.025), ER-negative only 0.030 against -0.003 (p = 0.34) |
| 3, sensitivity set |  | 0.055 against -0.002 (p = 0.065) and 0.061 against -0.001 (p = 0.14) |
| 3, discovery |  | 0.050 against -0.045 (p = 0.0005) and -0.121 against -0.041 (p = 0.0075) |
| 4, LD-block level | peaks collapsed to the 1,361 deCODE European LD blocks, one median per block and class, one-sided Mann-Whitney over blocks | 41 ER-positive and 21 ER-negative blocks; held-out main 0.602, p = 0.099; sensitivity 0.621, p = 0.061; discovery 0.727, p = 0.0016 |
| State transfer | `addGeneIntegrationMatrix()` on each set's iterative LSI, identical to the pre-specified run; reference: the discovery `GeneScoreMatrix`, at most 3,000 nuclei per `celltype_v3` state at `set.seed(1)`, 66,204 nuclei (Cycling_T 911, Mast 2,293); Seurat v5.5.0 [job 5358942] | per-nucleus state and score for 50,514 and 67,927 nuclei |
| Immune and stromal subclustering, subsets | as in discovery: the immune subset is the three clusters called T cell, B cell or myeloid in the pre-specified run (4,772 nuclei), the stromal subset the cluster called fibroblast (1,673 nuclei) |  |
| Immune and stromal subclustering, method | each re-embedded alone (`addIterativeLSI()`, 25,000 tiles, 30 dimensions, two iterations) and clustered (`addClusters()`, resolution 2.0) | 17 immune and 12 stromal subclusters |
| Immune subclustering, transfer | also transferred against HTAN `cell_type_specific2` (at most 1,500 cells per category, 9,581 cells over 29 categories) and collapsed to eleven classes |  |
| 5, lineage states | analysis (iii) on pseudobulk of the luminal-lineage states (Luminal, Luminal_AR_high, Luminal_Proliferating, Luminal_TamR) against the basal-lineage states (Basal_Myoepithelial, Basal_like_EMT, Normal_Myoepithelial) of the lineage-matched omnibus | held-out main 0.548, p = 0.10 (11 and 10 donors) |
| 5, donors and state assignment | per donor with at least 50 nuclei in a group; per-nucleus state (primary) and majority state per refined cluster | sensitivity 0.513, p = 0.37; cluster majority 0.511, p = 0.38 |
| 5, discovery |  | 5-disc, 54 and 59 donors: 0.595, p = 0.0061 |
| 5b, subtype-concordant nuclei | analysis (iii) on Luminal donors' luminal-lineage nuclei against Basal donors' basal-lineage nuclei | held-out main 0.528, p = 0.23; sensitivity 0.530, p = 0.22; cluster majority 0.533, p = 0.19 (4 and 5 donors); discovery tumour samples 0.636, p = 0.00017 |
| 6a, recall after subclustering | the marker rule of analysis (i) applied to refined clusters (the 13 pre-specified clusters, with the immune and stromal clusters replaced by their 29 subclusters), z-scores across all refined clusters | agreement 99.3%, kappa 0.951; recall Tumour 99.9%, Fibroblast 97.3%, Endothelial 98.4%, Myeloid 87.7%, T 85.7%, Plasma 97.9%, B 95.1% |
| 6b, subtype of the authors' tumour nuclei | per donor, the share of tumour nuclei mapped to states of the donor's scmod2 subtype (Luminal: the four luminal states; HER2: HER2_Epithelial, HER2_Luminal; Basal: Basal_like_EMT) | majority lineage agrees with scmod2 in 13 of 15 donors at refined-cluster level |
| 6c, compartment agreement of the transferred states | the authors' labels against the transferred state mapped to compartment (NK with T; DC and Mast with myeloid) | per nucleus 76.9%, kappa 0.316; refined-cluster majority 93.4%, kappa 0.650; B and Plasma recall 0% |
| 6d, composition of the authors' tumour nuclei | per donor, shares mapped to own-subtype tumour states, other-subtype tumour states, normal epithelial states and non-epithelial states | Basal donors, per nucleus: median luminal-lineage share 0.063; all five basal-lineage at refined-cluster level, two in Basal_like_EMT and three in myoepithelial states |
| 7, cell-state regions in non-tumour compartments | Layer 1b one-versus-rest region sets (FDR <= 0.05, absolute log2 fold change >= 1) of Stromal_CAF, Endothelial, Macrophage, Monocyte, CD4_T, CD8_T, Treg, Cycling_T, B_cell and Plasma | opened 88.1% to 99.4% and closed 82.1% to 91.5% concordant across 20 sets |
| 7, test | read in pooled pseudobulk of the matching authors' category against the mean of the other categories; concordant fraction, one-sided exact binomial |  |

---

## Normal epithelial differentiation hierarchy

**Table SM18. The differentiation hierarchy: samples, nuclei, display settings and software.**

| Cohort | Samples | Nuclei scored | Epithelial `celltype_v3` labels present |
|---|---|---|---|
| Bhat-Nakshatri 2024 | 16 (`Pool*` libraries) | 56,385 | 6 |
| Regner 2025 | 4 | 19,837 | 6 |
| ENCODE/Zhang 2021 | 2 | 14,819 | 6 |
| Fang 2024 | 2 | 9,265 | 1 (Normal_Myoepithelial) |
| **Total** | **24** | **100,306** | **6** [source: s3_hierarchy/s3_per_nucleus_scores.csv] |
| Normal-tissue samples | `NT_rep1`, `NT_rep2`, `Regner_Patient1` to `Regner_Patient4`, `ENCODE_Breast_51F`, `ENCODE_Breast_53F`, and every library whose identifier begins with `Pool` [source: layer4b_percelltype_v627812.R lines 45 to 48] |   |   |
| Display binning, Fig. 4a | 15 equal-width bins from the 0.5th to the 99.5th percentile of the pooled axis, mean progenitor score with a 1.96 standard-error band, the two axis components on a separate right-hand scale |    |    |
| Display binning, Fig. 4c | 11 bins on one grid shared by all four cohorts, 2nd to 98th percentile, fitted quadratic as the line |    |    |
| Display binning, Fig. 4b | n on every row, individual nuclei as a rug for rows below 500 nuclei |    |    |
| Label share by cohort | Bhat-Nakshatri supplies 80.6% of the `Normal_Epithelium_Mixed` nuclei and Regner 94.5% of the `Luminal` nuclei; all 9,265 Fang nuclei carry one label and occupy UMAP1 12.51 to 15.61, against -8.20 to 7.90 for every other cohort [source: f3a_umap_with_barcodes.csv; s3_per_cohort_ordering.csv] |   |   |
| Software | R 4.5.1, ArchR 1.0.3, data.table 1.18.4, Matrix 1.7.5; panels and bootstrap in Python 3.14.0 with numpy 2.3.4, pandas 2.3.3, scipy 1.16.3, matplotlib 3.10.8 [job 5214004] |   |   |
| Per-cohort tercile test, middle third minus outer thirds (Welch p) | Bhat-Nakshatri 2024 +0.0466 (4.6e-54); ENCODE 2021 +0.1517 (1.4e-80); Fang 2024 +0.0321 (4.5e-07); Regner 2025 +0.0788 (1.2e-26) [script: s3_percohort_tercile_test.py] |   |   |

**Table SM19. Marker programmes used to score the differentiation axis.**

| Programme | Genes |
|---|---|
| Basal / myoepithelial | *KRT5*, *KRT14*, *TP63*, *ACTA2*, *MYLK*, *OXTR*, *KRT17*, *DST*, *MYH11*, *CNN1* |
| Luminal progenitor | *KIT*, *ELF5*, *ALDH1A3*, *SLPI*, *LTF*, *KRT23*, *CD14*, *PROM1*, *SOX9*, *BCL11A* |
| Mature luminal | *ESR1*, *PGR*, *FOXA1*, *GATA3*, *TFF1*, *AREG*, *ANKRD30A*, *AGR2*, *XBP1*, *SPDEF* |
| Scoring | gene activity from the `GeneScoreMatrix` of the 511,503-nucleus ArchR project; all 30 genes are in the 24,961-symbol transcription start site set (minimum required 18). Each nucleus's counts divided by its total gene score, rescaled to the median library size, log1p transformed, then z-scored per gene across all scored nuclei [source: build/SCARLET_Atlas_full; gene_tss.csv] |
| Notes | The axis is the mature luminal score minus the basal/myoepithelial score. The programmes are drawn from Lim et al. (Nat Med 2009, 15:907-913, doi:10.1038/nm.2000), Nguyen et al. (Nat Commun 2018, 9:2028, doi:10.1038/s41467-018-04334-1) and Pal et al. (EMBO J 2021, 40:e107333, doi:10.15252/embj.2020107333) collectively [source: s3_normal_hierarchy.R line 51] |

**Table SM20. Nuclei per epithelial label, in the biological order the ordering test is set against, and the bootstrap support for that order.**

| `celltype_v3` label | Nuclei scored | Adjacency support |
|---|---|---|
| Basal_Myoepithelial | 24,740 | Basal_Myoepithelial < Normal_Myoepithelial 100.0% |
| Normal_Myoepithelial | 20,919 | Normal_Myoepithelial < Luminal_Proliferating 100.0% |
| Luminal_Proliferating | 167 | Luminal_Proliferating < Luminal_AR_high 57.1% (the two rare labels) |
| Luminal_AR_high | 48 | Luminal_AR_high < Normal_Epithelium_Mixed 89.0% |
| Normal_Epithelium_Mixed | 46,390 | Normal_Epithelium_Mixed < Luminal 100.0% |
| Luminal | 8,042 | full six-label order recovered in 46.1% |
| Notes | Support is the percentage of 50,000 within-label resamples (seed 0) recovering each adjacency [source: s3_label_means.csv] |   |

**Table SM21. Motif selection for Fig. 4d.**

| Quantity | Value |
|---|---|
| Marker calls across the six labels | 1,699 |
| Distinct motifs | 728 |
| Motifs called in exactly 1, 2, 3, 4, 5, 6 labels | 201, 189, 252, 66, 20, 0 |
| Eligible motifs (marker in at least two labels) | 527 |
| Distinct label-support patterns among the eligible motifs | 49 |
| Patterns drawn | 14, ranked on the four well-powered labels |
| Leading motifs at each end of the axis (Fig. 4d) | basal end: TP63, enrichment 4.92 in basal-myoepithelial and 6.10 in normal myoepithelial cells; TP73, 4.36 and 5.74; TEAD4, 2.56 and 3.77; CEBPA, 4.08 in normal myoepithelium. Luminal end: FOXA1, 6.83 in luminal cells, 5.51 in the androgen-receptor-high and 4.81 in the proliferating luminal label. Enrichment in all three luminal labels is shared by 124 motifs, 45 of which belong to the forkhead family |
| Notes | chromVAR marker calls, 7,498 rows over 23 groups, restricted to the six epithelial labels [source: chromvar_v627812/chromVAR_markerTFs_celltype_v3.csv] |

---

## Patient composition of chromatin neighbourhoods

**Table SM22. Parameters of the three neighbourhood-composition statistics.**

| Parameter | Cluster-free, k = 50 | Cluster-free, k = 30 | Cluster statistic (Fig. S11c only) |
|---|---|---|---|
| Unit scored | nucleus | nucleus | Leiden cluster, read onto its nuclei |
| Neighbours, k | 50 | 30 | not applicable |
| Reference set | all 511,502 nuclei with a sample and a copy-number score | the same 511,502 nuclei | 29 Leiden clusters over the analysis set |
| Query set | stratified subsample of 160,000 nuclei, seed 20260917 | all 511,502 nuclei | all nuclei in the compartment |
| Embedding | 30 Harmony dimensions | 30 Harmony dimensions | 30 Harmony dimensions, via the clustering |
| Copy-number flag from | released per-nucleus copy-number call, gate 4.9062 | released per-nucleus `malignant` column, gate 4.9062 | cluster-level cell-type label |
| Two-effective-sample cut | reporting only, enters no test | reporting only, enters no test | definitional: a cluster under 2 is private |
| Where used | Fig. S11a, S11c | Fig. 4e, S12b | Fig. S11c only |
| Compute | MeluXina [jobs 5220285, 5220551] | local | local |
| Embedding panel | the k = 30 value drawn on the atlas UMAP for 511,502 of 511,503 nuclei (one Luminal_TamR nucleus has no copy-number score); colour scale clipped at the 95th percentile, with the colour bar extended at the top [scripts: p34_clusterfree_privacy.py, p88_within_library_privacy.py, p38_stromal_split.py, p88b_privacy_provenance.py, build_S7_patient_privacy.py] |   |   |
| Software | k = 50: Python 3.10, scikit-learn 1.1.2, scipy 1.15.2, numpy 1.26.4, pandas 2.3.3. k = 30 and the figure: local, versions not recorded. Neighbours by `sklearn.neighbors.NearestNeighbors`, query nucleus excluded from its own neighbourhood |   |   |
| Reproduction | the k = 50 statistic recomputed locally reproduces the medians, group sizes and test statistic exactly, and the percentages under two effective samples to within 0.01 to 0.03 percentage points |   |   |
| Cluster statistic | 13 of 29 Leiden clusters private; the clustering is used both to compute privacy and to assign compartments (Fig. S11c) | compartment pools: malignant epithelial 33.02 effective samples over 85 samples, immune 26.58 over 79 | no sample-identity permutation null: its expectation equals the pool's effective-sample count by construction (all four within 0.1) |
| Unit of analysis | the sample; where a donor gave more than one library, the split can only increase the effective number of samples |   |   |
| Notes | Results use the two cluster-free statistics; the cluster statistic is shown in Fig. S11c for comparison |   |   |

**Table SM23. The within-library paired control.**

| Quantity | Value |
|---|---|
| Inclusion rule | at least 100 nuclei above the copy-number gate and at least 100 immune nuclei in the same library |
| Libraries qualifying | 32 libraries from 31 donors (27 HTAN WUSTL, two of them, T_HT088B1_1 and T_HT088B1_2, from one donor; 5 Regner et al. 2025) [artefact: `p88_within_library_privacy.csv`] |
| Smallest compartment realised | 107 nuclei |
| Copy-number-flagged nuclei, median of per-library medians | 1.000 effective samples |
| Immune, same libraries | 4.839 effective samples |
| Copy-number-flagged nuclei, median per-library percentage under two | 90.37% |
| Immune, median per-library percentage under two | 5.15% |
| Libraries with greater sample-associated neighbourhood specificity in copy-number-flagged than in immune nuclei | 32 of 32 |
| Paired Wilcoxon signed-rank on the compartment medians | W = 0, p = 7.94e-07 |
| Across-library Spearman between the two compartment medians | -0.477, p = 0.0058 |

---

## Tumour-versus-normal differential accessibility

**Table SM24. The tumour-versus-normal contrasts.**

| Contrast | Tumour arm (nuclei) | Normal arm (nuclei) | Effective matched n per arm | Gained in tumour | Lost in tumour |
|---|---:|---:|---:|---:|---:|
| Pooled epithelium, ungated | 199,452 | 119,918 | 500 | 3,332 | 1,566 |
| Pooled epithelium, copy-number gated | 199,452 | 118,272 | 500 | 3,374 | 1,599 |
| Luminal | 85,424 | 8,042 | 500 | 1,832 | 5,101 |
| Normal_Myoepithelial | 14,877 | 20,919 | 500 | 2,531 | 7,580 |
| Normal_Epithelium_Mixed | 12,062 | 46,390 | 500 | 4 | 0 |
| Basal_Myoepithelial | 930 | 24,740 | 500 | 0 | 0 |
| Basal_like_EMT (clears the floor, not run) | 40,814 | 233 | 233 if run | - | - |
| Luminal_Proliferating (clears the floor, not run) | 28,403 | 167 | 167 if run | - | - |
| States not run | the rerun on the released annotation kept the four contrasts of the original design; states that now clear the 50-nucleus floor are reported and not run |   |   |   |   |
| Tumour arm, definition | every nucleus of the state whose sample is not on the normal-tissue whitelist: the curated tumour samples and the five samples of unrecorded tissue together [script: layer4b_percelltype_v627812.R, lines 45 to 49] |   |   |   |   |
| Tumour arm by curated tissue | Luminal 76,469 curated tumour and 8,955 unrecorded (10.5%); Normal_Myoepithelial 12,941 and 1,936 (13.0%); Normal_Epithelium_Mixed 10,982 and 1,080 (9.0%); Basal_Myoepithelial 841 and 89 (9.6%); Basal_like_EMT 34,165 and 6,649; Luminal_Proliferating 28,380 and 23. The curated-tumour counts are those of Table SM11 [source: per_cell_cnv_score_v5.csv joined to TissueType_curated] |   |   |   |   |
| Unrecorded-tissue samples | I_HT384B1, T_HT384B1, T_HT514B1, T_HT517B1 and T_HT545B1, all HTAN WUSTL; I_HT384B1 is a second specimen of participant HT384. Their Luminal nuclei are 36.7% above the 4.9062 copy-number gate, against 15.2% of curated-tumour and 0.19% of normal-tissue Luminal nuclei |   |   |   |   |
| Matched nuclei | ArchR samples up to 500 nuclei from the whole tumour arm and matches normal-arm nuclei to them on TSS enrichment and log10 fragments, so about one in ten of the Luminal draw is expected to come from the unrecorded-tissue samples; the draw itself was not saved |   |   |   |   |
| Where these sets are used | the Luminal and Normal_Myoepithelial gained and lost sets are those of Fig. 5b to 5d, Tables SM13, SM14 and SM25, the copy-clean rerun and the 12 risk regions. The pooled contrast groups nuclei by annotation instead (seven malignant-candidate against three normal epithelial states), and Fig. 5a and Table SM11 use curated tissue |   |   |   |   |
| Curated-tissue check | the within-cohort reproduction (Fig. S14b, Table SM25) uses only Regner et al. samples, all with recorded tissue, and reproduces three of the four signatures; it re-tests the direction of change, not the region sets or the risk enrichment |   |   |   |   |
| Curated-tumour sensitivity | the four contrasts rerun with the five unrecorded-tissue samples removed and nothing else changed (arms as in Table SM11): Luminal 1,918 gained and 4,726 lost (637 and 2,237 shared with the primary sets); Normal_Myoepithelial 1,746 and 6,311 (548 and 3,665 shared); Normal_Epithelium_Mixed 4 and 1; Basal_Myoepithelial 0 and 0. Each run draws its own matched sample of up to 500 nuclei per arm [script: layer4b_percelltype_v627812_curated.R] [jobs 5503276] |   |   |   |   |
| Copy-number gating, per-state contrasts | not applied; the normal arm is defined by tissue. Under 87-sample scoring all 58,452 `Normal_Epithelium_Mixed` nuclei are scored, 46,390 of them in normal tissue |   |   |   |   |
| Gated against ungated pooled contrast | differ by 42 gained and 33 lost regions; the region sets are unchanged at a stricter gate of 5.020 (normal arm 118,355 nuclei) [job 5207924] |   |   |   |   |
| Copy-number gating, pooled normal arm | applied because `Normal_Epithelium_Mixed` is assigned on marker accessibility, and markers do not separate normal luminal epithelium from oestrogen-receptor-positive luminal tumour |   |   |   |   |
| Promoter fraction, definitions | two fixed in advance: ArchR `peakType == "Promoter"` (primary) and distance to the nearest transcription start site of 1,000 bp or less (sensitivity) |    |    |    |    |
| Promoter fraction, sampling | Luminal, HER2, Basal, pooled tumour and the common normal comparator each downsampled to 10,000 nuclei, three replicate draws; equal-N pseudobulk at absolute log2 fold change >= 1 |    |    |    |    |
| Promoter fraction, test | the gained-minus-lost difference in promoter fraction tested by 20,000 label permutations and recomputed with the per-nucleus Wilcoxon caller (Fig. S15b) [scripts: layer4c_subtype_epshift_equalN.R, layer4c_wilcox_array.R] |    |    |    |    |
| Composition of the two arms (Fig. 5a) | of 240,375 nuclei in the six epithelial states with a curated tissue call, the tumour arm is 54.6% Luminal; the normal arm is 46.2% mixed normal epithelium and 24.7% basal-myoepithelial; the largest single shift in composition is 46.6 percentage points |   |   |   |   |
| Notes | Normal epithelial group: Normal_Epithelium_Mixed 58,452, Normal_Myoepithelial 35,796, Basal_Myoepithelial 25,670. Effective matched n is ArchR's cap, `min(500, floor(0.8 x n_tumour), n_normal)`. Regions at FDR <= 0.05 and absolute log2 fold change >= 1 |   |   |   |   |

---

## Lineage restriction of tumour-associated chromatin change

**Table SM25. The accessibility-matched null, and the label set its bin signal is averaged over in each analysis.**

| Analysis | Panel | Labels the bin signal is averaged over | Permutations |
|---|---|---|---:|
| Lineage-restriction matrix | Fig. 5c | all six epithelial labels | 300 |
| Reference-sensitivity matrix | Fig. S15c | Luminal, Normal_Myoepithelial | 300 |
| Within-cohort reference matrix | Fig. S15a | Luminal, Normal_Myoepithelial | 300 |
| Lineage set-overlap null | Fig. S14c | Luminal, Normal_Myoepithelial | 500 |
| Within-cohort shift test | Fig. S14b | not a quantile-binned null: seven strata of measured accessibility breadth | none, analytic stratified variance |
| Self-referential cells, Fig. 5c | one cell per row partly restates its definition (a set defined in label X scores high on X), and the Luminal column pools all 93,466 Luminal nuclei, the 85,424 of the tumour arm (Table SM24) with the 8,042 of normal tissue; these cells carry a dotted border |   |   |
| Within-cohort reproduction | Luminal: 4 normal donors against 11 tumour samples; Normal_Myoepithelial: 4 against 10; two arms dropped at the 50-nucleus floor, leaving 29 of 31 | the same 31-arm matrix gives the correlogram of Pearson correlations between the four label-by-tissue groups over all 627,812 peaks | normal approximation, no permutation |
| Internal negative controls in the matrix | labels that do not match a set's lineage |  |  |
| Copy-gain rule, lineage sets | a 1 Mb bin is gained for an arm when it exceeds the arm's own genome-wide median by more than three median absolute deviations, referenced to the tumour samples in that arm (53-sample first copy-number pass). Control: the gained set against the lost set of the same contrast, since copy gain can inflate gains but not losses |   |   |
| Restriction of foreground and null universe | copy-gained regions removed from the foreground and from the null universe together |   |   |
| Within-cohort shift values (Fig. S14b) | shift against the matched background: Luminal gained +0.176 (z +29.4), Luminal lost -0.519 (z -145.9), Normal_Myoepithelial lost -0.184 (z -64.0); Normal_Myoepithelial gained z -1.8 |   |   |
| Lineage-restriction values (Fig. 5c) | Luminal tumour-gained regions: z 11.0 in Luminal_Proliferating and 32.5 in Luminal_AR_high, and -47.2 to -14.7 in Basal_Myoepithelial, Normal_Myoepithelial and Normal_Epithelium_Mixed. Regions Normal_Myoepithelial gains or loses: -13.8 to -52.1 in the three luminal labels; gained regions +75.1 and lost regions -92.4 in Basal_Myoepithelial. Luminal tumour-lost regions: +97.9 in Normal_Myoepithelial |   |   |
| Notes | Twenty quantile bins; equal-size draws without replacement matching per-bin counts; seed 0. The label set matters: the excess overlap between the two lineages' changed sets is 2.16-fold for gains and 2.33-fold for losses when binned on the two lineages, and 1.86-fold and 4.08-fold when binned on all six epithelial labels |   |   |

---

## Benchmarking at atlas scale (continued)

**Table SM26. The AlphaGenome query design.**

| Arm | Design |
|---|---|
| Accessibility | all 627,812 consensus peaks assigned to 5,436 windows of the model's 1,048,576 bp input length and scored on its two breast ATAC tracks, MCF-7 (EFO:0001203) and breast epithelium (UBERON:0008367), whose mean is the predicted value |
| Contact | 67,301 peak-to-gene links assigned to 3,718 windows of the same length, scored only where both the peak and the gene transcription start site fall inside one window, read at the model's 2,048 bp resolution and summarised as the mean of the 28 contact tracks, none of which is breast |
| Measured accessibility | the 627,812 by 23 counts-per-million PeakMatrix; heatmap rows ordered by mean rho across the six bins [source: `panelG_matrix.json`, `build_panelG_matrix.py`, `peak_activity_by_celltype_v3_CPM.tsv.gz`] |
| Comparison, accessibility | Spearman correlation with measured counts per million, per cell type and within six breadth bins (breadth recomputed from the same matrix, identical to the released vector at all 627,812 peaks) |
| Comparison, contact | predicted and measured contact both fall with distance (median link span 69 kb), so agreement is reported within distance bins, against a ceiling equal to the mean pairwise Spearman correlation among the three measured arms in the same bin |
| Matched-track design, lymphoid states | the two breast ATAC tracks are epithelial, so the five lymphoid states (B cell, CD4 T, CD8 T, NK, regulatory T cell) were each scored against their own lymphoid ATAC track over the same 5,436 windows and 627,812 peaks |
| Matched-track design, epithelial states | the 10 epithelial states keep the mean of the two breast tracks |
| Matched-track design, not scored | AlphaGenome has no fibroblast, endothelial, mast or myeloid ATAC track, so Cycling_T, Plasma, Macrophage, Monocyte, DC, Mast, Stromal_CAF and Endothelial are not scored |
| Matched-track design, figure | Fig. S17a draws this matched matrix [scripts: run_crossed_track_test.py, analyse_crossed.py, build_panelE_matched_matrix.py] |
| Matched-track result, epithelial states | Spearman correlation with measured accessibility 0.623 to 0.763 on the breast track |
| Matched-track result, lymphoid states | 0.643 to 0.801 on their own track (B_cell 0.784, CD4_T 0.769, CD8_T 0.801, NK 0.643, Treg 0.733), against 0.379 to 0.546 on the breast track |
| Matched-track result, group means | scored on each group's mean accessibility, the epithelial track against the 10 epithelial states reads 0.833 and the lymphoid tracks against the 5 lymphoid states 0.822 |
| Matched-track result, breadth 8 to 14 | lymphoid states on their own track +0.347 to +0.608, and on the breast track -0.244 to -0.492; pooled, the epithelial track reads +0.720 on epithelial states and -0.522 on lymphoid states, and the lymphoid track +0.617 on lymphoid states and -0.466 on epithelial states. Every value in the matched matrix of Fig. S17a is positive (0.223 to 0.897) |
| Contact result (Fig. S22a) | predicted element-gene contact correlated with measured contact at Spearman 0.19 to 0.22, against a reproducibility ceiling of 0.51 to 0.65 among the measured maps |

---

## Candidate transcription factor to enhancer to gene regulons and the four regulatory logics

**Table SM27. chromVAR marker motifs and the two regulon builds.**

| Quantity | Value |
|---|---|
| `SubtypeDerived` partition | 199,452 nuclei: Luminal 132,560, Basal 41,047, HER2 13,358, Luminal_TamR 12,487 |
| Marker motif calls returned | 1,230 (Basal 380, HER2 311, Luminal 300, Luminal_TamR 239) |
| Distinct matrices of the 870 CIS-BP set | 763 |
| Released regulon build | 14,996 edges over 3,228 enhancers and 2,698 genes, 36 transcription factors in 40 regulons; link correlations 0.450 to 0.936, median 0.534 [script: tfreg2_5level.R] |
| Four-quadrant rebuild | 90,032 edges over 552 subtype-by-factor-by-quadrant regulons: activation 37,147, repression 1,281, de-repression 2,747, lost activation 48,857 |
| ChIP-Atlas corroboration of the rebuild's edges | 21,362 supported, 21,645 not supported, 47,025 belonging to factors with no breast track at all |
| chromVAR marker call, arguments | `getMarkerFeatures()` on the `MotifMatrix` with `useSeqnames = "z"`, `testMethod = "wilcoxon"`, `bias = c("TSSEnrichment", "log10(nFrags)")` |
| Ties in factor selection | in Luminal all ten top-ranked motifs are forkhead matrices, and ranks six to eleven tie at a deviation difference of 1.9241, so five of these six enter and return identical regulons |

---

## Sequence models of chromatin accessibility

**Table SM28. The ChromBPNet pipeline, stage by stage.**

| Stage | Setting |
|---|---|
| fragments | 10x fragment convention, one file per cell type, exported from the 88 atlas Arrow files [script: 01_export_fragments.R] |
| peak calling | MACS2 v2.2.9.1 `callpeak -f BED -g hs -p 0.01 --nomodel --shift -75 --extsize 150 --keep-dup all --call-summits` (the atlas peak set used MACS3 v3.0.4), then removal of the ENCODE hg38 blacklist v2, `hg38-blacklist.v2.bed.gz`, from the Boyle-Lab/Blacklist repository (Amemiya, Kundaje and Boyle, Sci Rep 2019, 9:9354, doi:10.1038/s41598-019-45839-z) [script: 02_peaks_and_background.sh] |
| background | GC-matched non-peak regions from `chrombpnet prep nonpeaks` against ChromBPNet reference fold 0, same blacklist excluded |
| bias model | `chrombpnet bias pipeline` on non-peak regions; bias threshold factor swept per cell type, 66 runs over the 22 cell types at factors 0.40 to 3.40, plus one run at the pipeline default [script: 05_train_own_bias.sh] |
| bias selection | counts Pearson r in peaks closest to zero, gate abs(r) <= 0.15; 22 of 22 pass, worst Treg +0.143 [scripts: 09_pick_bias_and_train.sh, 11_check_bias_metrics.py] |
| accessibility model | `chrombpnet pipeline`, one model per cell type with its own selected bias model, fold 0; ChromBPNet v1.0.1, Python 3.8, TensorFlow 2.8.0 [script: 04_train_chrombpnet.sh] |
| enzyme-signal audit | a motif cluster counts as enzyme signal where at least half its patterns match TN5 or DNASE at `match0`, significance not required; six clusters qualify, holding 8,592 of 623,630 positive seqlets (1.38%) in 10 of 22 cell types [script: build_S6_section6_support.py] |
| interpretation | DeepSHAP profile-head contribution scores over 30,000 subsampled regions per cell type, 660,000 in all; TF-MoDISco over a 500 bp window (`modisco motifs -w 500`) centred on the model's 1,000 bp output window |
| model performance | counts Pearson correlation in held-out peaks, median 0.753 (range 0.677 to 0.873); Spearman 0.629 to 0.789. Zheng et al. (2026, Additional file 16, Table S15) report a median Pearson of 0.66 over 550 models from the same pipeline |

---

## Motif discovery, cross-cell-type matching and naming

**Table SM29. Lexicon construction, with every free choice swept.**

| Parameter | Value used | Swept over | Working lexicon | Motifs in all 22 cell types |
|---|---|---|---|---|
| cross-cell-type matching | best mean-column Pearson over every offset giving at least six overlapping columns, in both orientations; average linkage on one minus that score | not applicable | not applicable | not applicable |
| matching similarity | 0.75 | 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95 | 16, 22, 28, 33, 39, 47, 56, 60, 65 motifs, from raw cluster counts of 18, 31, 40, 51, 73, 106, 152, 215, 319 | 5, 7, 9, 10, 10, 9, 8, 8, 6 |
| singleton clusters | excluded | not swept | not applicable | not applicable |
| TOMTOM naming threshold | `qval0 <= 0.05`, reached by 840 of the 1,177 patterns (648 of the 806 positive; Fig. S19b); 332 of the 1,172 patterns carrying a q sit above 0.05 (47 at q = 1); five patterns carry no match; a motif whose patterns all fail is left unnamed | not swept | not applicable | not applicable |
| support floor | 100 median seqlets per cell type | 0, 25, 50, 75, 100, 150, 200, 300, 400, 600, 800 | 57, 57, 48, 44, 39, 34, 31, 26, 18, 11, 8 motifs | 10, 10, 10, 10, 10, 9, 9, 8, 7, 5, 5 |
| Unmatched recurrent motifs (Fig. S19c) | ten motifs without a catalogue match at TOMTOM q 0.05, from 46 patterns and 6,958 seqlets; three meet the support criteria and enter the lexicon, and one matches the Alu consensus |   |   |   |

---

## Benchmarking at atlas scale (continued)

**Table SM30. The two subtype region-set families used for benchmarking, and the motif-database degeneracy audit.**

| Item | Detail |
|---|---|
| Released family (Fig. 2a, Fig. S20a) | per-cell `SubtypeDerived` contrast over the 199,452 tumour-epithelial nuclei in four groups, exported as the full log2 fold change and FDR matrix [script: export_volcano_subtypederived.R] |
| Its intersections | all 15 non-empty intersections hold at least 50 regions; the panel draws the 14 largest, the omitted one holding 76 [script: build_S3_benchmark_controls.py, panel c] |
| Sample-level family (Fig. S9b) | sample-level five-level `Subtype` marker run: per subtype the 150 regions with FDR <= 0.05, log2 fold change >= 1 and that subtype as the argmax across the four groups present, ranked by log2 fold change, giving 600 [script: fig2_inputs_v627812.R] |
| Disagreement between the two groupings | HER2 4,287 against the released 4,280; Luminal 1,358 against 1,423, because nuclei move between groups |
| Motif-database degeneracy, profile head of the Luminal model | of its 72 patterns with two scored TOMTOM matches, 35 are ambiguous (runner-up q within ten-fold of the best and naming a different gene), 31 have a near-tied runner-up naming the same gene (database redundancy) and 6 have a clear best match |
| Motif-database degeneracy, counts head | 17 of 44 on the same rule |
| Notes | Counts include every pattern in the TF-MoDISco report [report: `Luminal_own12_modisco_profile_motifs.html`] |

---

## Spacing and orientation grammar, and its controls

**Table SM31. The spacing and orientation tests.**

| Element | Definition | Result |
|---|---|---|
| unit of test | one motif pair in one cell type, tested only where at least 150 regions carry both motifs exactly once, giving 484 tests over 22 cell types; separations binned at 10 bp to a 460 bp ceiling inside the 500 bp window; a bin is eligible only at an expected count of five or more, in the observed data and in every permutation alike | 484 tests |
| free null | the second motif's positions permuted across the same co-occurring regions, preserving each motif's positional distribution, the region set and the summit concentration | 387 of 484 constrain spacing |
| stratified null | the same permutation within quintiles of the other motif's distance from the window centre | **223 of 484**: 218 called by both nulls, 169 removed by the stratification, 5 gained (Fig. S17e) |
| surviving excesses | all positive, minimum stratified z 2.98 | median separation 30 bp, 90th percentile 50 bp |
| orientation, per cell type | parallel against antiparallel by permutation (2,000 permutations; best attainable q 0.24 over 484 tests) | 0 of 484 |
| orientation, pooled | Cochran-Mantel-Haenszel stratified by cell type, analytic and with no permutation floor, over 316 motif pairs and 158,011 close pairs at 20 to 100 bp | 1 of 316, and both of its partners are ETS matrices |

**Table SM32. The two pre-specified negative controls on the lexicon and the grammar.**

| Control | Design | Result |
|---|---|---|
| artificial control motif | 648 composition-matched fakes over 234 parents, scored in a matched window and paired within parent | real contribution z +0.338 against artificial +0.198, median paired difference +0.109, signed-rank p = 2.56e-26, 191 of 234 pairs favouring the real motif |
| artificial control motif, flank control | a shifted 150 bp flank as the control on the test | shifted flank flat (p = 0.792) |
| artificial control motif, enrichment over own flank |  | +0.266 real against +0.119 artificial, so a fake retains 44.7%: 55% of the attribution from column order and orientation, 45% from base composition |
| helical periodicity | power in the 10.0 to 11.0 bp period band against the stratified null, rebinned to 2 bp, over the 433 pairs with at least 150 observations in a 20 to 200 bp window | observed 249,511 against a null mean of 147,334 and 95th percentile of 375,311, pooled p = 0.1559; 50 of 433 pairs at raw p < 0.05 (22 expected), none surviving Benjamini-Hochberg |

---

## External validation of the predicted cistromes against ChIP-Atlas

**Table SM33. The three levels of cistrome validation and the control on each.**

| Level | Control | Result |
|---|---|---|
| motif identity: does a predicted instance fall inside a peak of the matching antigen | a position drawn uniformly from the same 500 bp interpretation window in the same region, holding region, accessibility, cell type and depth fixed | over 226 cell-type-by-antigen tests the matching motif ranks first in 50 and sits at a median rank percentile of 0.1471 against 0.5 by chance; Wilcoxon of the percentile against 0.5 p = 1.55e-33; by compartment the medians lie between 0.143 and 0.167 (Fig. S17d). SOX4 and SOX9 have no matching lexicon motif, because the motif once named forkhead or SOX is named forkhead family after the full TOMTOM parse (Table SM29) |
| motif identity, all pairings | the full motif-by-antigen matrix | matching cistromes enrich a median 1.583-fold and non-matching 1.382-fold |
| motif identity, matching motif ranked first |   | 50 of 226 cell-type-by-factor tests |
| region-level cell type: can tissue-restricted factors separate the cell types at all, using no motif and no lexicon | the opposite compartment, with factors fixed in advance as breast-only (FOXA1, TFAP2C) or blood-only (SPI1, IRF1, ETS1, RUNX1, CEBPB) | six of seven separate epithelial from immune interpreted-region summits in the expected direction at p <= 0.00033 (FOXA1 0.463 against 0.288; SPI1 0.160 against 0.368); TFAP2C is directionally correct only |
| within-region placement: is the placement itself cell-type specific | T-cell regions (63% of the 170 breast experiments come from three cell lines) | three of nine antigen-motif comparisons in the predicted direction, sign test p = 0.508 (Fig. 7d); the CTCF control is one of the three (difference +0.017) |

---

## Peak-to-gene linkage

**Table SM34. The released peak-to-gene map, and the circularity bound on it.**

| Property | Value |
|---|---|
| Links, peaks, genes | 67,301; 45,556; 9,828 |
| Correlation | all positive; median 0.530; range 0.450 to 0.961 |
| Link span | median 68.7 kb; interquartile range 19.3 to 144.9 kb; maximum 249,997 bp |
| Span above 10 kb; span within 100 kb of the gene | 81.6%; 61.6% |
| Link does not name the peak's nearest gene | 43,763 (65.0%) |
| Median span, nearest-concordant against reassigned | 13 kb against 109 kb |
| Peaks carrying more than one link | 12,956 of 45,556 (28.44%), holding 34,701 links (51.56%) |
| At the mirrored threshold | 69,540 links: 67,301 positive at median r +0.530, 2,239 negative at median r -0.484 |
| Links inside the gene-score window | 61.6% |
| Within-cell-type re-run, median r | 0.530 pooled falls to 0.1495 within Luminal (93,466 nuclei; 8,938 pairs still clearing 0.45) and 0.1988 within Stromal_CAF (53,121 nuclei; 10,757 pairs) [script: a8_circularity_bound.R, job 5205554] |
| Pairs with no within-cell-type correlation | 25 in Stromal_CAF, excluded from the median (counted as zero it would be 0.1986); none in Luminal |
| Median span to the transcription start site against to the peak's nearest gene | 68.7 kb against 3.4 kb |
| Share of the 627,812-peak consensus set carrying a link | 45,556 peaks, 7.3% |
| Share of peaks carrying a link, by measured accessibility breadth | 0.02% of the 4,732 peaks open in no state; 1.21% at breadth 1, rising to 12.77% at breadth 23; by bin, 2.02% at 1 to 3 (97,516 peaks), 4.48% at 4 to 7 (138,790), 8.07% at 8 to 14 (168,157), 9.46% at 15 to 21 (122,108) and 12.69% at 22 to 23 (96,509) [script: build_S10_section10_support.py, panel d] |
| Nominal FDR | anticonservative: the 500 aggregates overlap by up to 80%; at an effective n near 83, r = 0.450 corresponds to p = 1.9 x 10^-5 |
| Notes | The released map is the 67,301 positive links; the both-signs set is released separately |

---

## Confidence tiering and external benchmarking of the link set

**Table SM35. Confidence tiers.**

| Tier | Rule | Supports | Links |
|---|---|---|---|
| T1 | CRISPRi support and two or more axes | 2 to 3 | 101 (0.15%) |
| T2 | CRISPRi support, or two or more axes | 1 to 2 | 8,206 |
| T3 | exactly one axis, not CRISPRi | 1 | 33,628 |
| T4 | no support on any axis | 0 | 25,366 |
| Axes | the linked gene is a GTEx v8 breast eGene at q <= 0.05 (gene-level: not that the peak's own variant is the eQTL); the pair is in a CRISPRi set (ENCODE, Gschwind et al., or Wang et al. in breast MDA-MB-231), elements binned to 1 kb; the linked gene is the peak's nearest gene. Only the CRISPRi axis is evidence about the specific pair |   |   |   |
| Notes | Support counts: 48 links on three axes, 8,236 on two, 33,651 on one, 25,366 on none |   |   |

**Table SM36. External benchmarks.**

| Instrument | Instrument universe | Testable against the map | Link | Nearest gene | Paired test |
|---|---:|---:|---:|---:|---|
| GTEx v8 breast cis-eQTL, all links | 67,301 links | 13,158 (19.6%) | 20.8% | 31.2% | not tested as a pair on this set |
| GTEx v8 breast cis-eQTL, reassigned links | 43,763 reassigned links | 9,746 (22.3%) | 14.2% | 28.4% | 3,500 discordant pairs, 1,061 to the link against 2,439 to proximity; continuity-corrected McNemar chi-squared 541.8, 1 df, p 7.8 x 10^-120; exact McNemar p 4.5 x 10^-123 (Fig. S21f) |
| CRISPRi, all pairs | 14,734 pairs | 1,908 (12.9%) | 54.55%, OR 30.64 | 56.18%, OR 36.95 | McNemar exact p 0.26 |
| CRISPRi, distal pairs above 10 kb | 14,734 pairs | 1,854 (12.6%) | 45.61%, OR 28.71 | 44.23%, OR 25.67 | McNemar exact p 0.68 |
| ENdb, all tissues | 3,494 human records, 3,245 usable | 719 (22.2% of usable) | 45.76% | 50.63% | McNemar exact p 0.0263 |
| ENdb, breast-related | 199 usable | 73 (36.7%) | 38.36% | 56.16% | McNemar exact p 0.0294 |
| Scoring rule | CRISPRi and ENdb: each predictor contributes one gene per peak, the link with the strongest absolute correlation and the nearest gene. GTEx: every link whose peak contains a breast eQTL variant is testable, scored as its linked gene against the peak's nearest gene; reassigned links are those whose linked gene is not the nearest gene |   |   |   |   |
| CRISPRi pairs | the combined ENCODE and Gschwind GRCh38 sets in K562, WTC11, HCT116, Jurkat and GM12878, none of them breast |    |    |    |    |
| Odds-ratio backgrounds | each odds ratio is against its own predictor's background: 3.77% and 2.84% for the link (all, distal pairs), 3.35% and 3.00% for the nearest gene |    |    |    |    |
| Nearest-concordant eQTL links | on the 3,412 nearest-concordant eQTL links both predictors name the same gene and score 39.4% |    |    |    |    |
| ENdb records | 3,245 usable of 3,494 human records (excluded: 109 with no target gene, 95 not Active, 41 on hg18, 1 on hg17, 1 non-enhancer class, 2 failed lifts); 2,683 hg19 entries lifted with pyliftover (version not recorded) and the UCSC hg19-to-hg38 chain |    |    |    |    |

**Table SM37. Average precision in each activity-by-contact evaluation.**

| Predictor | CRISPRi, all pairs | CRISPRi, distal | eQTL, distal |
|---|---:|---:|---:|
| Distance, power law | 0.365 | 0.191 | 0.11542 |
| Activity x contact, benchmark H3K27ac | 0.424 | 0.317 | 0.05079 |
| Activity x contact, atlas accessibility | 0.176 | 0.080 | 0.06903 |
| Activity x measured dense contact, KR-balanced, H3K27ac | | | 0.05097 |
| Peak-to-gene link | 0.088 | 0.064 | 0.03506 |
| Accessibility alone | 0.037 | 0.026 | |
| Construction of the activity-by-contact arms | pilot: activity is the unweighted mean of the 23 `celltype_v3` group means of the peak matrix; contact is the no-Hi-C power-law fallback `(distance + 5000)^-0.87`, without the per-gene denominator. Dense evaluation: contact from the measured Yost HiChIP matrix at 10 kb, KR-balanced, with the per-gene denominator |   |   |
| Base rates | 0.0402 (465 of 11,556 pairs), 0.0309 (351 of 11,344) and 0.03421 (97,294 of 2,843,943 distal pairs); the panel plots each value as a fold over its base rate |    |    |
| Ground truth | ENCODE CRISPRi `Regulated` on benchmark elements overlapping an atlas peak (pilot columns); GTEx v8 `Breast_Mammary_Tissue` eQTL over every distal peak-gene pair within 500 kb in the luminal arm (dense column) |    |    |
| Reading the rows | rows 2 and 3 differ only in activity; rows 2 and 4 only in contact. Row 4 and the 0.05107 of Table SM40 differ only in normalisation (see there) |    |    |

**Table SM38. Median observed-over-expected contact by local gene density.**

| Stratum | Median transcription start sites within 500 kb | Reassigned links | Nearest-concordant links |
|---|---:|---:|---:|
| Pooled | | 0.925 | 0.875 |
| Quartile 1 | 6 | 0.726 | 0.739 |
| Quartile 2 | 12 | 0.799 | 0.871 |
| Quartile 3 | 21 | 0.933 | 1.061 |
| Quartile 4 | 38 | 1.118 | 1.313 |
| Notes | Over 43,763 reassigned and 23,538 nearest-concordant links. On the mean the reversal holds in three of four quartiles; quartile 1 reads 0.836 against 0.794 |   |   |

---

## Chromosome-conformation maps of primary breast tumours

**Table SM39. Chromosome-conformation maps used in this section.**

| Map or arm | Assay | Source | Samples | Contacts | Resolution used here | Normalisation | Role |
|---|---|---|---|---|---|---|---|
| Yost luminal arm | H3K27ac HiChIP | GDC publication release TCGA-HiChIP-2024 | 8 tumours (5 LumA, 3 LumB) | not recorded per arm | 10 kb dense cis band to 500 kb; 100 kb full cis for compartments | KR per tumour, then mean over the tumours measuring each pair | luminal arm of every within-pair contrast |
| Yost basal arm | H3K27ac HiChIP | as above | 4 tumours | not recorded per arm | as above | as above | basal arm |
| Yost HER2 arm | H3K27ac HiChIP | as above | 1 tumour (TCGA-BH-A0EE) | not recorded per arm | as above | as above | excluded from luminal–basal tests; included in the three-arm AlphaGenome comparison (Fig. S22a) |
| Yost deposited interaction table | H3K27ac HiChIP, FitHiChIP calls, copy-number corrected at source | `TCGA_HiChIP_FitHiChIP_interactions_CNV_corrected_norm_counts.txt.gz` | 62 sample columns, 14 cancer types; 665,682 interactions | n/a | 10 kb anchors | normalised counts as deposited | the risk-element test only |
| MCF-7 | intact Hi-C, no antibody step | ENCODE ENCSR660LPJ, file ENCFF420JTA; converted with hictk 2.2.0 | 1 cell line | 845,003,122 | 10 kb | cooler ICE (`weight`) | luminal arm of the antibody-free control |
| MDA-MB-231 | Hi-C, no antibody step; Dovetail Genomics (now Cantata Bio) protocol, nuclease not stated | ArrayExpress E-MTAB-12825, wild-type runs P23706_601 and P23706_602 merged with `cooler merge`; CRISPR-disrupted arms excluded | 1 cell line | 684,824,145 | 10 kb | cooler ICE (`weight`) | basal arm of the antibody-free control |
| Subtype correspondence of the cell lines | H3K27ac ChIP of each line scored against the atlas subtype sets | Layer 1 subtype opened-region sets on the 627,812 peaks | 3 cell lines, 2 ChIP replicates each | not applicable | not applicable | fold over a size-matched random draw from the 627,812 peaks, then divided by the line's own mean across subtypes | tests H3K27ac, not contact |
| Cell lines, design | two statistics (mean signal over opened regions; overlap with the line's called peaks), two replicates, 200 bootstraps each |    |    |    |    |    |    |
| Cell lines, result | MDA-MB-231 is the best basal proxy in 4 of 4 settings, SK-BR-3 the best HER2 proxy in 4 of 4, MCF-7 the best luminal proxy in 3 of 4 (the exception: one replicate of the overlap test on the 1,423-region luminal set). On the basal set no line exceeds its own cross-subtype mean |    |    |    |    |    |    |

---

## Lineage-matched contact at fixed peak-gene pairs

**Table SM40. The lineage-contact contrast and its three controls.**

| Quantity | Value |
|---|---|
| Within-pair log2(luminal / basal), four peak sets | Luminal -0.608, Luminal_TamR -0.698, HER2 -0.810, Basal -0.918 [source: abc_yost/p27_lineage_contact.csv, p36_strata.csv] |
| Luminal-minus-basal difference | +0.3103, Mann-Whitney z +16.5 |
| Genome-wide zero point | median -0.681 over 13.4 million cis bin pairs; -0.672 to -0.691 across the window [source: yost_contact_10kb_bylineage.npz] |
| Compartment switching, luminal-opened peaks | A-in-luminal / B-in-basal 6.45% against 0.22% the other way [source: p36_compartment_asymmetry.csv] |
| Compartment switching, basal-opened peaks | 2.80% against 14.12% |
| Contrast after compartment matching; after both-anchors-in-A | +0.2543, z +13.8; +0.2587, z +13.9; group sizes 915/3,887, 837/3,074 and 809/2,527 |
| Genome-wide switching background; peaks A-in-both | 7.57% against 6.13%, ratio 1.24; peaks 90.9% A-in-both against the genome's 40.8%; PC1 agreement Pearson r 0.87 over 28,741 bins (Fig. S22c) [source: yost_compartments_100kb.npz] |
| Distance-preserving shuffle | real contact 0.05107 against a distance-matched shuffled mean of 0.05062, 0 of 200 permutations reaching the real value; distance alone 0.11542 (Fig. S22e). The real-contact value is 0.05107 here and 0.05097 in Table SM37 because the two scripts normalise activity-by-contact differently: Table SM37 divides by all of a gene's elements within 500 kb, including those within 10 kb, while the shuffle drops pairs within 10 kb first, since only distal pairs are permuted. Both score the same 2,843,943 distal pairs and 97,294 eQTL positives, and distance leads in both [scripts: abc_yost_stage3_dense.py, p37_distance_preserving_shuffle.py] [source: p37_distance_preserving_shuffle.csv] |
| Antibody-free control, standardised effect | luminal minus basal +0.3100 in Yost TCGA-HiChIP against +0.0068 in the antibody-free cell-line maps, a 45.6-fold attenuation; Mann-Whitney z 16.500 against 2.883, a 5.7-fold attenuation [script: analysis/layer3_peak2gene/scripts/p42_standardised_effect.py] |
| Antibody-free positive control | per-pair Spearman against accessibility effect size correctly signed in both arms in both maps [source: p42_positive_control.csv] |
| CCND1 element, chr11:69,515,134-69,515,634 (Fig. 9d) | CCND1 ranks first of the ten genes within 500 kb by contact in the luminal arm, at 125 kb and 2.79-fold above the distance-decay expectation, leaning luminal (+0.39); the nearest gene, LOC102724265 at 89 kb, ranks third |

---

## Candidate target gene nomination at risk loci

**Table SM41. The risk-locus to target-gene funnel, and the external concordance check.**

| Quantity | Value |
|---|---|
| Locus unit | the approximately independent LD block containing the variant (1,361 autosomal European blocks of the LDetect partition, Berisa and Pickrell 2016, in the GRCh38 rebuild of MacDonald et al., doi:10.5281/zenodo.7859072), as in Fig. S24a and the leave-one-locus-out test; a variant outside every block forms a 1 Mb unit of its own |
| Loci carrying a strong credible causal variant | 127 |
| Loci with a variant inside an accessible peak | 113 |
| Loci nominating at least one gene | 41; of the 113, 72 nominate none, 27 one, 8 two, 3 three and 3 four or more |
| Strong-set variant-carrying peaks; of those, peaks carrying a link | 770; 68 |
| Gene nominations; distinct genes | 106; 77 |
| Genes within 500 kb of a locus's variant span | 1,570 distinct over the 113 loci, median 10 per locus (12 at the 41 nominating loci) |
| Candidate target genes per nominating locus | median 1 |
| Tiers across the 106 nominations | T1 2, T2 9, T3 44, T4 51 |
| Genes drawn, carrying at least one support on the Table SM35 axes | 41 (33 with a cell-type assignment; matrix 41 x 20, 76 filled, 9.3%) |
| Concordance with Fachal's 191 INQUISIT Level 1 genes, supported set | 19 of 41 (46.3%) against a locus-matched null mean of 7.48; 2.54-fold; 0 of 10,000 draws reached 19 |
| Concordance, all nominations | 29 of 77 (37.7%) against 13.82; 2.10-fold; p = 0.0001 |
| Locus-level concordance over the 41 nominating loci | 7 full, 7 partial, 10 discordant, 17 not assessable |
| Overlap between the two routes | INQUISIT scores coding annotation, promoter overlap, published eQTL and chromatin interaction, none of them drawn from the atlas. The supported set is filtered on the Table SM35 axes, one of which is a breast eQTL gene, so the two routes share that evidence type; the comparison over all 77 nominated genes uses no support axis |
| Cell-type column (Fig. S24b) | where the element is accessible; the row is a gene the map reaches from it. No step uses a gene's known lineage, and the correspondence is not a statistical test. Eight of the 41 genes are in no one-versus-rest opened set and are blank |
| Worked locus, 16q23.2 | 14 credible causal variants span 8,257 bp; 5 lie in 5 accessible peaks, 3 of which carry links, five in all: each of the three links to CDYL2 (r = 0.676, 0.509 and 0.479), and the peak at chr16:80,613,895-80,614,395 also links to DYNLRB2 (r = 0.600) and LINC01227 (r = 0.481); ArchR's nearest gene at all five peaks is the lincRNA LINC01227 |
| Link coverage at risk elements (Fig. S16c) | 68 of the 770 `fachal_strong` variant-carrying peaks carry a link, 8.83% against 7.82% for peaks matched on measured breadth, 1.13-fold, p = 0.162; ER-positive 22 of 186 (1.52-fold, p = 0.032), ER-negative 10 of 84 (1.73-fold, p = 0.062), ER-neutral 36 of 501 (0.90-fold, p = 0.77) [script: build_S10_section10_support.py, panel d, 20,000 draws, seed 1] |

---

## Dimensionality reduction and batch correction

**Table SM42. Parameters of the integration pipeline and of the integration metrics.**

| Step | Software | Call and parameters |
|---|---|---|
| Arrow file creation | ArchR v1.0.3, R v4.5.1 | `createArrowFiles()` at the per-cohort floors in Table SM1. ArchR TSS enrichment is a 101 bp window at the start site against two 100 bp flanks at 2,000 bp, with a floor of 0.2 on the denominator |
| Doublet calling | ArchR v1.0.3 | `addDoubletScores(k = 10, knnMethod = "UMAP", LSIMethod = 1)` over 30 dimensions and 5 trials; `filterDoublets(filterRatio = 1)` |
| Dimensionality reduction | ArchR v1.0.3, irlba v2.3.7 | `addIterativeLSI()` on the 500 bp tile matrix; 2 iterations, 25,000 variable tiles, 30 dimensions, intermediate resolution 0.2 over 10,000 sampled cells, 10 random starts |
| Dimensionality reduction, feature selection |  | tiles ranked 2,501 to 27,500 by total accessibility |
| Dimensionality reduction, defaults retained |  | `LSIMethod = 2`, depth-correlation cut-off 0.75, variance quantile 0.995, depth-outlier quantiles 0.02 and 0.98, seed 1 |
| Dimensionality reduction, final matrix |  | 25,000 by 565,253, 7.26% dense, mean 1,815 accessible tiles per nucleus; `irlba` ran on 542,480 nuclei with 22,773 depth outliers projected afterwards |
| Batch correction | harmony v1.2.4 | `addHarmony(groupBy = c("Dataset", "Platform"))`; `do_pca = FALSE`; default `theta` of 2 per covariate; converged after 3 iterations. Requires harmony below 2.0, which removed the `HarmonyMatrix` entry point |
| Embedding | ArchR v1.0.3 | `addUMAP(nNeighbors = 30, minDist = 0.5)`, cosine distance |
| Clustering | SnapATAC2 v2.9.0 | `snap.pp.knn(n_neighbors = 20)` with cosine distance, then `snap.tl.leiden(resolution = 0.4)`; SnapATAC2 defaults retained for the modularity objective, minimum cluster size 5 and seed 0 |
| iLISI | scikit-learn nearest neighbours, own implementation | k = 90 Euclidean neighbours; 78,930-nucleus dataset-stratified query subsample of the 511,503-nucleus Harmony embedding; cell states with at least 50 query nuclei; composition ceiling 1/sum(f^2) per state over the cohorts containing it [job 5189510] |
| Principal component regression | scikit-learn v1.7.0 | 30 components, batch `Dataset`; 14 components for the PeakVI arm |
| Graph connectivity | scikit-learn v1.7.0 | k = 15 Euclidean neighbours symmetrised by union; mean over 23 cell states |
| Batch average silhouette width | scikit-learn v1.7.0 | Scored as 1 - abs(s) within label; labels above 5,000 nuclei subsampled to 5,000 at seed 0; single-cohort labels skipped |
| Isolated-label F1 | leidenalg v0.12.0, python-igraph v1.0.0 | Leiden sweep 0.1 to 2.0 in steps of 0.1 at seed 0; one isolated label, `HER2_Epithelial`, carried by 3 of the 6 cohorts |
| PeakVI comparator | scvi-tools v1.1.2 | Batch `Dataset`, covariate `Platform`, on a dataset-balanced 109,371-nucleus by 50,000-peak subsample |
| Compartment mixing | scikit-learn v1.8.0 | on the 511,503-nucleus analysis-set Harmony embedding and the compartments of Fig. S4a; fraction of each nucleus's k = 60 nearest neighbours from its own cohort; seed 0 [script: s1d_mixing_final_labels.py] |
| Compartment mixing, draws |  | balanced 50/50 draw of one cohort pair per compartment, 4,000 nuclei per side |
| Compartment mixing, cohort pairs |  | immune and malignant: HTAN WUSTL against Regner; stromal: Regner against HTAN WUSTL; normal epithelium: Bhat-Nakshatri against Regner |
| Clustering reproducibility | SnapATAC2 v2.9.0 | re-running on the stored Harmony matrix reproduced the shipped labelling exactly, adjusted Rand index 1.000 over all 565,253 nuclei [script: verify_leiden_resolution.py] |
| Notes | Arguments not listed were left at package defaults. scIB metrics ran under numpy v2.3.1, scipy v1.16.0, pandas v2.3.0 and scikit-learn v1.7.0 [jobs 5202656, 5189510] |   |

---

## Software

**Table SM43. Parameters left at their package defaults.**

| Function | Defaults in force |
|---|---|
| `addDoubletScores()` | 30 latent semantic indexing dimensions and five simulation trials |
| `addIterativeLSI()` | tile binarisation, log(TF-IDF) normalisation (`LSIMethod = 2`), z-scaling of dimensions, a depth-correlation cut-off of 0.75, a variance filter quantile of 0.995, depth-outlier quantiles of 0.02 and 0.98, random seed 1 |
| `addGroupCoverages()` | 40 to 500 cells per pseudoreplicate, two to five pseudoreplicates per group, a sampling ratio of 0.8, a cap of 25 million fragments per coverage |
| `addReproduciblePeakSet()` | a reproducibility requirement of 2, 500 peaks per cell, a cap of 150,000 peaks per group, a minimum of 25 cells per group, a MACS q-value cut-off of 0.1 |
| `getMarkerFeatures()` | `maxCells = 500`, `k = 100`, `bufferRatio = 0.8`, `scaleTo = 10^4`, `binarize = FALSE`, `normBy = NULL` |
| `addBgdPeaks()` | `nIterations = 50`, `w = 0.1`, `binSize = 50`, `seed = 1`, `method = "chromVAR"` |
| `addGeneIntegrationMatrix()` | 10,000 sampled nuclei per modality, 2,000 variable genes, canonical correlation analysis anchoring, imputation enabled, the first 30 Harmony dimensions, depth-correlated dimensions above 0.75 dropped, counts scaled to 10,000 per nucleus |
| `addPeak2GeneLinks()` | `k = 100`, `knnIteration = 500`, `overlapCutoff = 0.8`, `maxDist = 250000`, `scaleTo = 10^4`, `log2Norm = TRUE`, `predictionCutoff = 0.4`, `corCutOff = 0.75` (a depth filter on the reduced dimensions, not on the peak-gene correlation), `addEmpiricalPval = FALSE`, `addPermutedPval = FALSE`, `dimsToUse = 1:30`, `seed = 1` |
| `getFootprints()` and `plotFootprints()` | a 250 bp flank either side of the motif centre and a minimum of 25 cells per group; `smoothWindow = 5`, `flankNorm = 50` |
| `addGeneScoreMatrix()` | weighted tile counts over the gene body and up to 100 kb either side, `extendUpstream = c(1000, 1e5)`, `extendDownstream = c(1000, 1e5)`, `useGeneBoundaries = TRUE` (the extension stops at neighbouring genes), distance weight `exp(-abs(x)/5000) + exp(-1)`, `tileSize = 500`, `ceiling = 4` |

---

## Peak-to-gene linkage (continued)

**Table SM44. Parameters of the peak-to-gene call.**

| Function | Argument | Value |
|---|---|---|
| `addGeneIntegrationMatrix()` | sampled nuclei per modality | 10,000 |
| | variable genes | 2,000 |
| | reduction, dimensions | CCA, Harmony 1:30 |
| | depth-correlated dimensions | dropped above 0.75 |
| | count scaling | 10,000 |
| `addPeak2GeneLinks()` | `k`, `knnIteration`, `overlapCutoff` | 100, 500, 0.8 |
| | `maxDist` | 250,000 bp |
| | `scaleTo`, `log2Norm` | 10^4, `TRUE` |
| | `predictionCutoff` | 0.4 |
| | `corCutOff` (depth filter on reduced dimensions) | 0.75 |
| | `addEmpiricalPval`, `addPermutedPval` | `FALSE`, `FALSE` |
| | `dimsToUse`, `seed` | 1:30, 1 |
| `getPeak2GeneLinks()` | `corCutOff`, `FDRCutOff` | 0.45, 1 x 10^-4 |
| | `resolution`, `returnLoops` | 1, `FALSE` |
| `addGeneIntegrationMatrix()` | arguments as called | `useMatrix = "GeneScoreMatrix"`, `reducedDims = "Harmony"`, `groupRNA = "cell_type"`, `addToArrow = TRUE`, `force = TRUE` |
| Notes | Values not set in the call are ArchR 1.0.3 defaults, read from `formals()` |   |

---

## Chromosome-conformation maps of primary breast tumours (continued)

**Table SM45. Coverage of the per-arm HiChIP bands (Fig. S22f).**

| Arm | Tumours | Whole 500 kb band | At 10 kb separation | At 500 kb separation |
|---|---:|---:|---:|---:|
| luminal | 8 | 83.5% | 92.8% | 73.1% |
| basal | 4 | 80.4% | 92.7% | 68.3% |
| HER2 | 1 | 61.8% | 84.9% | 46.2% |
| Whole-band denominator |   | includes the diagonal and the overhang past the chromosome end; two alternative denominators give 83.7 / 80.6 / 62.0% and 83.3 / 80.2 / 61.4% (luminal / basal / HER2) |   |   |
| Compartment track | per-arm cis matrices converted to observed over expected by distance; first eigenvector of the correlation matrix, sign fixed against gene density, not accessibility |   |   |   |

---

## Multiple-testing correction, thresholds and reproducibility

**Table SM46. Statistical conventions spanning the Methods.**

| Convention | Statement |
|---|---|
| The correcting family | a single group's contrast, never groups, directions or layers. The 448,679-row consolidated table unions such families and is not one; cell-type opened and closed sets come from marker objects on different label revisions and are not two tails of one corrected contrast |
| Where correction was applied | germline enrichment within trait across 27 sets in the released screen and across all 528 tests in the measured-breadth rerun; peak-to-gene by ArchR per run; the breadth-null transcription factor controls across their own 24 tests |
| Significance and effect size together | `cutOff = "FDR <= 0.05 & Log2FC >= 1"`. Recomputation removed 0 of 448,679 rows (largest FDR 0.0499985, smallest absolute log2 fold change 1.0000151) |
| The two departures from that pairing | marker motifs at `FDR <= 0.1 & MeanDiff >= 0`, with no effect-size floor; peak-to-gene links defined by `corCutOff = 0.45` alone |
| Permutation p values | add-one, one-sided: (1 + #{permuted >= observed}) / (draws + 1); minimum 9.999 x 10^-5 for 10,000 draws and 1/20,001 for 20,000 |
| Diagnostics | multiplet and annotation diagnostics were pre-specified, bounded two-population comparisons with unadjusted p values; iLISI and scIB values are descriptive, not tests |
| Held-out cohort | three pre-specified analyses (Table SM16) and post hoc analyses with nominal, uncorrected p values (Table SM17) |

---

## Software (continued)

**Table SM47. Software and versions.**

| Software | Version | Used for |
|---|---|---|
| R | 4.5.1; 4.5.2 with Bioconductor 3.22 | ArchR work; genomic context annotation and the held-out cohort Arrow build |
| ArchR | 1.0.3 | Arrow files, iterative LSI, peak calling, chromVAR, peak-to-gene links |
| harmony | 1.2.4 | batch correction (`addHarmony()`) |
| irlba | 2.3.7 | truncated SVD within iterative LSI |
| SnapATAC2 | 2.9.0 | k-nearest-neighbour graph and Leiden clustering |
| Seurat / SeuratObject | 5.5.0 / 5.4.0 | label transfer |
| Seurat / SeuratObject | 4.4.0 / 4.1.4 | isolated library for `addGeneIntegrationMatrix()` in the peak-to-gene step |
| presto | 1.0.0 | Wilcoxon marker tests |
| MACS3 | 3.0.4 | atlas peak calling |
| MACS2 | 2.2.9.1 | per-cell-type peaks for the sequence models |
| chromVAR / chromVARmotifs / motifmatchr / TFBSTools | 1.32.0 / 0.2.0 / 1.32.0 / 1.48.0 | motif matching and deviations |
| epiAneufinder | 1.1.5 | per-nucleus copy-number inference |
| ChIPseeker | 1.46.1 | genomic context annotation |
| TxDb.Hsapiens.UCSC.hg38.knownGene / org.Hs.eg.db | 3.22.0 / 3.22.0 | transcript models and gene symbols |
| BSgenome.Hsapiens.UCSC.hg38 | 1.4.5 | genome sequence |
| GenomicRanges / IRanges / data.table | 1.62.1 / 2.44.0 / 1.18.4 | interval overlaps and tables |
| Rsamtools | 2.26.0 | tabix access |
| ChromBPNet | 1.0.1, with Python 3.8 and TensorFlow 2.8.0 | sequence models of accessibility; DeepSHAP contribution scores and TF-MoDISco motif discovery as run by the ChromBPNet pipeline |
| AlphaGenome Python client | 0.9.0 | predicted accessibility and contact |
| ldsc | 1.0.1 (BioContainers image `ldsc:1.0.1--py_0`, run under Apptainer 1.4.2) | stratified LD score regression |
| AMULET | 2021 release, patched for NumPy 1.24 or later | orthogonal multiplet detection |
| scvi-tools | 1.1.2 | PeakVI comparator embedding |
| leidenalg / python-igraph | 0.12.0 / 1.0.0 | Leiden resolution sweep |
| hictk / cooler | 2.2.0 / 0.10.4 | `.hic` conversion and matrix balancing |
| UCSC liftOver | no version string issued (kent source build 494) | GRCh37 to GRCh38 conversion of one cohort's fragments, `-minMatch=0.95` |
| UCSC bedToBigBed / hubCheck | 502 | track hub files (bigBed, bigInteract) and their validation |
| Python | 3.13.1 / 3.14.0 | scripting |
| numpy / pandas / scipy / scikit-learn | 2.3.1 / 2.3.4; 2.3.0 / 2.3.3; 1.16.0 / 1.16.3; 1.7.0 / 1.8.0 | numerical stack |
| statsmodels | 0.14.6 | regression diagnostics |
| h5py / anndata | 3.14.0 / 0.12.10 | HDF5 and AnnData objects |
| Notes | Analyses ran on the MeluXina supercomputer under Slurm and were verified locally on macOS. Where two versions are given for the numerical stack, the first is MeluXina and the second the local build |  |
