# Data licence

The data files bundled with this package, in `src/scarlet_atlas/data/` (`links.tsv.gz`, `open_states.tsv.gz`, `risk_regions_12.tsv` and `MANIFEST.json`), are licensed under the Creative Commons Attribution 4.0 International licence (CC BY 4.0): https://creativecommons.org/licenses/by/4.0/

The code in this package is licensed separately, under the MIT licence (see `LICENSE`).

## Attribution

If you use these files, please cite:

- Ogundimu F, Syx L, Servant N, Toomey S, Furney SJ. A single-nucleus chromatin atlas of the human breast reveals enrichment of inherited breast cancer risk in tumour-associated luminal regulatory elements. Manuscript submitted.
- The SCARLET data deposit at Zenodo: doi:10.5281/zenodo.24333975

## Sources

These files are derived from six published single-nucleus ATAC-seq cohorts, reprocessed under one pipeline and aggregated by cell state. They contain no per-nucleus data, barcodes or fragment files.

Data from the Human Tumor Atlas Network (HTAN) Washington University in St. Louis atlas, HTA12 (Terekhanova et al., Nature 2023, https://doi.org/10.1038/s41586-023-06682-5; Iglesia et al., Nature Cancer 2024, https://doi.org/10.1038/s43018-024-00773-6), are used under CC BY 4.0. They have been reprocessed and aggregated here. The peak-to-gene links also use imputed gene expression from the HTAN WUSTL Level 4 single-cell RNA reference. We acknowledge HTAN (Rozenblatt-Rosen et al., Cell 2020, https://doi.org/10.1016/j.cell.2020.03.053; de Bruijn et al., Nature Methods 2025, https://doi.org/10.1038/s41592-025-02643-0).

`risk_regions_12.tsv` lists credible causal variant identifiers from Fachal et al., Nature Genetics 2020 (https://doi.org/10.1038/s41588-019-0537-1).
