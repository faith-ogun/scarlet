# SCARLET

Analysis code for:

> Ogundimu F, Syx L, Servant N, Toomey S, Furney SJ. **A single-nucleus chromatin atlas of the human breast reveals enrichment of inherited breast cancer risk in tumour-associated luminal regulatory elements.** Manuscript submitted.

SCARLET reprocesses seven published single-nucleus ATAC-seq cohorts of human breast tissue under one pipeline. Six form a discovery atlas of 511,503 nuclei from 87 breast tissue samples, in 23 cell states with 627,812 accessible elements; the seventh, 16 tumour libraries from The Cancer Genome Atlas, is held out for validation. This repository holds the code behind every analysis, table and figure in the paper.

<p align="center">
  <img src="assets/readme/scarlet_release.gif" width="85%" alt="Animated teaser. A rotating cube names what SCARLET does, one face at a time: brings seven cohorts together, maps the breast into 23 cell states, reproduces in held-out tumours, locates inherited risk, links elements to genes, opens in the UCSC Genome Browser and answers questions through an MCP server. Each face sits beside its result, from the atlas map and the held-out concordance bars to the CCND1 locus.">
</p>

## Contents

Folders follow the order of the Methods. Table numbers (SM1 to SM47) refer to Additional file 1 of the paper.

| Folder | Methods section | What it produces |
|---|---|---|
| `01_cohorts_and_qc` | Study cohorts and data acquisition; fragment-level reprocessing; doublet handling | Arrow files for each cohort (one notebook per cohort), sample-level schema, quality-control medians, the AMULET cross-check (Tables SM1 and SM2) |
| `02_integration_and_clustering` | Dimensionality reduction and batch correction; assessment of integration; clustering | iterative LSI and Harmony, Leiden clustering, iLISI and scIB metrics, the PeakVI comparison (Tables SM4, SM5 and SM42) |
| `03_annotation` | Cell type annotation; label transfer | the 23 chromatin-defined states, RNA label transfer and immune refinement (Tables SM6 to SM9) |
| `04_copy_number` | Copy-number inference and malignancy assignment | per-nucleus copy number with epiAneufinder and the malignancy gate (Tables SM10 and SM11) |
| `05_peaks_and_differential_accessibility` | Reproducible peak calling; genomic context and cCRE annotation; differential accessibility; accessibility breadth | the 627,812-peak set, differential regions, cCRE overlap, measured breadth (Table SM3) |
| `06_benchmarks` | Benchmarking at atlas scale | depth and copy-number confounds, breadth-matched nulls, AlphaGenome comparison (Fig. 2; Tables SM12, SM14, SM15, SM26 and SM30) |
| `07_normal_hierarchy` | Normal epithelial hierarchy | the differentiation axis and per-cohort tests (Fig. 4; Tables SM18 to SM21) |
| `08_tumour_vs_normal` | Tumour-versus-normal differential accessibility; lineage restriction | per-cell-type tumour-normal change and its controls (Fig. 5; Tables SM24 and SM25) |
| `09_motifs_and_regulons` | Transcription factor motif enrichment; regulons | chromVAR deviations and regulon quadrants (Table SM27) |
| `10_sequence_models` | Sequence models of chromatin accessibility; motif discovery; spacing and orientation grammar; ChIP-Atlas validation | 22 ChromBPNet models, the motif lexicon and its controls (Figs. 6 and 7; Tables SM28, SM29, SM31, SM32 and SM33) |
| `11_patient_composition` | Patient composition | within-library privacy analyses (Tables SM22 and SM23) |
| `12_peak_to_gene_and_contact` | Peak-to-gene linkage; confidence tiers and benchmarks; chromosome-conformation maps; lineage-matched contact | the 67,301 peak-to-gene links, their benchmarks, and HiChIP and Hi-C contact analyses (Figs. 8 and 9; Tables SM34 to SM40, SM44 and SM45) |
| `13_germline_risk` | Germline GWAS risk-variant enrichment; stratified LD score regression | risk-variant enrichment, the lineage-matched omnibus and S-LDSC (Fig. 10a,b; Table SM13) |
| `14_target_genes` | Candidate target gene nomination at risk loci | comparison with fine-mapping target genes (Fig. 10d,e; Table SM41) |
| `15_held_out_cohort` | Held-out cohort; post hoc analyses of the held-out cohort | the three pre-specified tests and the post hoc analyses (Fig. 3 and Fig. 10c; Tables SM16 and SM17) |
| `figures` | | the panel builders, the reconstruction that composes the ten main and 25 supplementary figures, and the builds of Additional files 1 and 2 (see "Rebuilding the figures") |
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
2. Replace the placeholder paths. Scripts use `/path/to/scarlet` for this repository's root and `/path/to/project` (or `/path/to/tier2`) for the directory holding data and outputs on the cluster. `04_copy_number/scarlet_paths.R`, `06_benchmarks/firstpass_sample_subtype.py` and `06_benchmarks/l5_padj_flat528.py` read the root from the `SCARLET_ROOT` environment variable.
3. In the Slurm wrappers (`.sh` and `.sbatch` files), replace `YOUR_ACCOUNT` with your allocation.

The per-cohort notebooks in `01_cohorts_and_qc` are run first, then `02` to `05` in order. The analyses in `06` to `15` each start from the atlas built by `02` to `05`, and can be run in any order.

The atlas export in `12_peak_to_gene_and_contact` (`probe_export.R`, `main_export.R`, then `align_sort.R`) writes the per-state peak activity tables; several later steps read `peak_activity_by_celltype_v3_CPM.tsv.gz` from `analysis/alphagenome/outputs/`, so copy it there. The AlphaGenome comparisons in `06_benchmarks` start from `make_atlas_peaks.py`, which takes the peak list from the CRE map deposited at Zenodo, and the two `run_*_comparison.py` scripts need an AlphaGenome API key in `ALPHAGENOME_API_KEY`.

`12_peak_to_gene_and_contact/yost_column_map.csv` is a small metadata table: it maps the 13 breast tumour HiChIP libraries of Yost et al. 2025 to their PAM50 subtype (the TCGA PanCanAtlas 2018 calls, from cBioPortal) and to the luminal, basal or HER2 arm. The contact scripts read it from `hpc/FERR/data_meta/` under the project root, and the cluster wrappers from the `config/` folder beside them, so copy it to both. The region centres the motif-grammar steps read are written by `10_sequence_models/export_region_centres.py` from each ChromBPNet model's `chrombpnet_nobias.interpreted_regions.bed`. Two inputs of the figure code are copies rather than files a script writes: `analysis/layer3_peak2gene/outputs/Layer3_crispr_benchmark.txt` is the printed output of `12_peak_to_gene_and_contact/crispr_benchmark.py`, and `analysis/layer2b/outputs/Luminal_own12_modisco_profile_motifs.html` is the Luminal model's `evaluation/modisco_profile/motifs.html` from its ChromBPNet run.

## Rebuilding the figures

`figures/build_all.sh` rebuilds every panel, the ten main figures, the 25 supplementary figures and Additional file 2. No analysis runs at this stage: every value drawn is read from an analysis output, and the numbers the paper quotes are asserted, so a build stops rather than draw a number that has moved.

Before running it:

1. Set `ROOT` in the figure code (`/path/to/scarlet` as shipped) to the directory holding the analysis outputs, in the layout the analyses write them (`analysis/<layer>/outputs/`, `build/`, `hpc/`). Paths between the figure folders, and everything the figure code writes, are relative to this repository.
2. Make the coverage bigWigs for the two locus panels (Fig. 9e and Fig. S25) with `figures/gtracks/export_gtracks.R` (Slurm wrapper beside it), and copy `GroupBigWigs/Subtype/*.bw` to `<ROOT>/writing/figures/gtracks_data/`. The gene models for the same two panels come from `figures/Figure6/g_gene_models.R` and `figures/Figure7/d_gene_models.R`, which `build_all.sh` runs if their tables are missing.
3. Install the tools in `SOFTWARE.md` under "Figures". The figures use Arial and Additional file 2 uses Times New Roman; away from macOS, set `ARIAL_BOLD` to the Arial Bold font file and `FONTDIR` to the folder holding the Times New Roman and Arial files.

How the figure code is laid out:

- `figures/Figure1` to `figures/Figure7` and `figures/FigureS1` to `figures/FigureS11` hold the panel builders. Their folder names follow an earlier seven-figure arrangement of the paper, so a folder's number is not the figure its panels now appear in. `figures/reconstruction/panel_manifest_FINAL.tsv` lists every panel of every figure with its source file and its earlier reference (`old_reference`), and `figures/reconstruction/produce_final.py` holds the same layout as code.
- `figures/reconstruction` makes the final figures from the builder panels. `split_panels.py` cuts three wide panels into the parts that go to different figures; `build_v2_panels.py` and `replot_builders_v2.py` replot panels at the 162 mm and 79 mm column widths; `build_final_panels.py` adds the panels new to the final layout and replots the rest at their final sizes; `produce_final.py` composes the figures, as a vector PDF and a 600 dpi PNG each, in `figures/reconstruction/out/figures/`; and `build_additional_file_2.py` sets the supplementary figures with their legends (`supplementary_legends_FINAL.md`) as `figures/reconstruction/out/Additional_file_2.pdf`. `build_new_panels.py` holds the helpers the others import. Set `RECON_DIR` to write somewhere other than `out/`.
- `figures/additional_file_1` holds the Markdown source of Additional file 1 (Supplementary Methods) and prints it with pandoc and WeasyPrint: `python3 figures/additional_file_1/build_additional_file_1.py OUT.pdf`. Script and job names in square brackets in the source are provenance notes; the build removes them from the printed file.

Every figure and both Additional files 1 and 2 can be rebuilt from this repository and the public data.

## Citation

Please cite the article above. `CITATION.cff` holds the citation metadata, and the archived release of this repository has a Zenodo DOI: https://doi.org/10.5281/zenodo.24838095.

## Licence

The code is MIT, copyright RCSI University of Medicine and Health Sciences. See `LICENSE`.

The data files bundled with the `scarlet-atlas` package are under the Creative Commons Attribution 4.0 International licence (CC BY 4.0), because they are derived in part from HTAN data shared under CC BY 4.0. See `scarlet_atlas/LICENSE-DATA.md` for the sources and attribution. The data deposit at Zenodo is under CC BY-SA 4.0 (see the Zenodo record).

## Contact

Simon J. Furney, Genomic Oncology Research Group, RCSI University of Medicine and Health Sciences, Dublin: simonfurney@rcsi.ie
