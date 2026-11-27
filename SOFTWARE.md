# Software and versions

Analyses ran on the MeluXina supercomputer (LuxProvide) under Slurm and were verified locally on macOS. Where two versions are given for the numerical stack, the first is MeluXina and the second the local build used for verification.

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
| Python | 3.13.1 / 3.14.0 | scripting |
| numpy / pandas / scipy / scikit-learn | 2.3.1 / 2.3.4; 2.3.0 / 2.3.3; 1.16.0 / 1.16.3; 1.7.0 / 1.8.0 | numerical stack |
| statsmodels | 0.14.6 | regression diagnostics |
| h5py / anndata | 3.14.0 / 0.12.10 | HDF5 and AnnData objects |

## Figures

The figures were built locally on macOS with these.

| Software | Version | Used for |
|---|---|---|
| matplotlib | 3.10.8 | every panel |
| PyMuPDF / pypdf / Pillow | 1.26.7 / 6.13.2 / 12.0.0 | trimming, composing and checking the figure PDFs |
| pyBigWig | 0.3.25 | coverage tracks in the locus panels |
| reportlab | 4.4.10 | legend text in Additional file 2 |
| Poppler (`pdftocairo`, `pdffonts`) | 26.03.0 | rendering, and the check that every font is embedded |
| pandoc / WeasyPrint | 3.8.2 / 69.0 | Additional file 1 |
