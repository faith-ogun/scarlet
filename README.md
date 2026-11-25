# SCARLET

Analysis code for:

> Ogundimu F, Syx L, Servant N, Toomey S, Furney SJ. **A single-nucleus chromatin atlas of the human breast finds inherited cancer risk enriched in regions that luminal cells open in tumours.** Manuscript submitted.

SCARLET reprocesses seven published single-nucleus ATAC-seq cohorts of human breast tissue under one pipeline. Six form a discovery atlas of 511,503 nuclei from 87 tumour and normal samples, in 23 cell states with 627,812 accessible elements; the seventh, 16 tumour libraries from The Cancer Genome Atlas, is held out for validation. This repository holds the code behind every analysis, table and figure in the paper.

## Contents

Folders follow the order of the Methods. Table numbers (SM1 to SM47) refer to Additional file 1 of the paper.

| Folder | Methods section | What it produces |
|---|---|---|
| `01_cohorts_and_qc` | Study cohorts and data acquisition; fragment-level reprocessing; doublet handling | Arrow files for each cohort (one notebook per cohort), sample-level schema, quality-control medians, the AMULET cross-check (Tables SM1 and SM2) |
| `02_integration_and_clustering` | Dimensionality reduction and batch correction; assessment of integration; clustering | iterative LSI and Harmony, Leiden clustering, iLISI and scIB metrics, the PeakVI comparison (Tables SM4 to SM6) |
| `03_annotation` | Cell type annotation; label transfer | the 23 chromatin-defined states, RNA label transfer and immune refinement (Tables SM7 to SM10) |
| `04_copy_number` | Copy-number inference and malignancy assignment | per-nucleus copy number with epiAneufinder and the malignancy gate (Tables SM11 and SM12) |
| `05_peaks_and_differential_accessibility` | Reproducible peak calling; genomic context and cCRE annotation; differential accessibility; accessibility breadth | the 627,812-peak set, differential regions, cCRE overlap, measured breadth (Table SM3) |
| `06_benchmarks` | Benchmarking at atlas scale | depth and copy-number confounds, breadth-matched nulls, AlphaGenome comparison (Fig. 2; Tables SM13 to SM17) |
| `07_normal_hierarchy` | Normal epithelial hierarchy | the differentiation axis and per-cohort tests (Fig. 3; Tables SM18 to SM21) |
| `08_tumour_vs_normal` | Tumour-versus-normal differential accessibility; lineage restriction | per-cell-type tumour-normal change and its controls (Fig. 4; Tables SM22 and SM23) |
| `09_motifs_and_regulons` | Transcription factor motif enrichment; regulons | chromVAR deviations and regulon quadrants (Table SM25) |
| `10_sequence_models` | Sequence models of chromatin accessibility; motif discovery; spacing and orientation grammar; ChIP-Atlas validation | 22 ChromBPNet models, the motif lexicon and its controls (Fig. 5; Tables SM26 to SM30) |
| `11_patient_composition` | Patient composition | within-library privacy analyses (Tables SM31 and SM32) |
| `12_peak_to_gene_and_contact` | Peak-to-gene linkage; confidence tiers and benchmarks; chromosome-conformation maps; lineage-matched contact | the 67,301 peak-to-gene links, their benchmarks, and HiChIP and Hi-C contact analyses (Fig. 6; Tables SM33 to SM39, SM44 and SM45) |
| `13_germline_risk` | Germline GWAS risk-variant enrichment; stratified LD score regression | risk-variant enrichment, the lineage-matched omnibus and S-LDSC (Fig. 7a,b; Table SM24) |
| `14_target_genes` | Candidate target gene nomination at risk loci | comparison with fine-mapping target genes (Fig. 7; Table SM40) |
| `15_held_out_cohort` | Held-out cohort; post hoc analyses of the held-out cohort | the three pre-specified tests and the post hoc analyses (Tables SM41 and SM42) |
| `figures` | | one builder per figure, in folders named by the figure numbers used in the paper |
| `scarlet_atlas` | | the `scarlet-atlas` Python package and local MCP server for querying the atlas (install and use in its own README) |
| `hub` | | the description pages of the SCARLET track hub for the UCSC Genome Browser |

`SOFTWARE.md` lists every package and version.

## Data

No new sequencing data were generated. Every input is public, and the accessions are given in the paper's "Availability of data and materials" section and in Additional file 1, Table SM1:

- Gene Expression Omnibus: GSE198639, GSE240112, GSE243526, GSE244585 (within GSE244594) and GSE176078
- ENCODE: ENCSR845QFX, ENCSR438ETW and ENCSR660LPJ
- Human Tumor Atlas Network (HTAN), Washington University in St. Louis atlas, Level 3 and Level 4 data under the HTAN data use terms
- Genomic Data Commons publication pages TCGA-ATAC-Seq-2024 and TCGA-HiChIP-2024
- ArrayExpress: E-MTAB-12825

The atlas peak set and the differential accessibility table are deposited at Zenodo: https://doi.org/10.5281/zenodo.24333975.

## Running the code

The analyses ran on an HPC cluster under Slurm. To run them elsewhere:

1. Install the versions in `SOFTWARE.md`. ChromBPNet runs in its own environment (Python 3.8, TensorFlow 2.8.0), and ldsc runs from the BioContainers image named there.
2. Replace the placeholder paths. Scripts use `/path/to/scarlet` for this repository's root and `/path/to/project` (or `/path/to/tier2`) for the directory holding data and outputs on the cluster. `04_copy_number/scarlet_paths.R` reads the root from the `SCARLET_ROOT` environment variable.
3. In the Slurm wrappers (`.sh` and `.sbatch` files), replace `YOUR_ACCOUNT` with your allocation.

The per-cohort notebooks in `01_cohorts_and_qc` are run first, then `02` to `05` in order. The analyses in `06` to `15` each start from the atlas built by `02` to `05`, and can be run in any order.

## Citation

Please cite the article above. `CITATION.cff` holds the citation metadata, and the archived release of this repository has a Zenodo DOI: [DOI to be added].

## Licence

MIT, copyright RCSI University of Medicine and Health Sciences. See `LICENSE`.

## Contact

Simon J. Furney, Genomic Oncology Research Group, RCSI University of Medicine and Health Sciences, Dublin: simonfurney@rcsi.ie
