#!/bin/bash
# Rebuilds every panel, the ten main figures, the 25 supplementary figures and Additional file 2.
# Part of the SCARLET analysis code (figures). Set ROOT in the builders and copy the coverage bigWigs
# first; see the repository README. Outputs go to reconstruction/out/ (RECON_DIR changes it).
set -euo pipefail
cd "$(dirname "$0")"

# 0. Gene models for the two locus panels, if they are not already beside their builders (needs ArchR).
[ -f Figure6/gtrack_genes_ccnd1.csv ] || Rscript Figure6/g_gene_models.R
[ -f Figure7/gtrack_genes_cdyl2.csv ] || Rscript Figure7/d_gene_models.R

# 1. The panel builders, default builds. Four folders' builders write into panels/<letter>/ without
#    creating it.
mkdir -p Figure2/panels/{a,b,c,d,e} FigureS1/panels/{a,b,c,d,e,f} FigureS2/panels/{c,d,e,f} \
         FigureS3/panels/{a,b,c,d,e,f,g}
for b in Figure1/build_A_cohort_oncoprint.py Figure1/build_B_celltype_umap.py \
         Figure1/build_C_marker_heatmap.py Figure1/build_D_integration_umaps.py \
         Figure1/build_E_compartment_umaps.py Figure2/build_figure2_benchmark.py \
         Figure3/build_F3_hierarchy.py Figure4/build_F4_lineage_restricted.py Figure5/build_F5_grammar.py \
         Figure6/build_F6_links_and_contact.py Figure6/build_F6e_link_range.py \
         Figure6/build_F6i_ccnd1_tracks.py Figure7/build_F7c_cdyl2_tracks.py \
         FigureS1/build_S1_atlas_qc.py FigureS1/build_S1e_integration.py FigureS2/build_S2_taxonomy.py \
         FigureS2/build_S2a_transfer_agreement.py FigureS2/build_S2b_reference_destination.py \
         FigureS3/build_S2_1_cnv.py FigureS4/build_S3_benchmark_controls.py \
         FigureS5/build_S4_hierarchy_support.py FigureS6/build_S5_section5_support.py \
         FigureS7/build_S10_section10_support.py FigureS8/build_S6_section6_support.py \
         FigureS9/build_S7_patient_privacy.py FigureS10/build_S8_section8_support.py \
         FigureS11/build_S9_section9_support.py; do
    echo "== $b"; python3 "$b"
done
# panel c of this builder is drawn by build_F7c_cdyl2_tracks.py, and its own entry point stops there
echo "== Figure7/build_F7_risk_to_genes.py"; python3 Figure7/build_F7_risk_to_genes.py a b d e f

# 2. The reconstruction: split, replot and add panels, then compose the figures and Additional file 2.
for s in split_panels.py build_v2_panels.py replot_builders_v2.py build_final_panels.py produce_final.py \
         build_additional_file_2.py; do
    echo "== reconstruction/$s"; python3 "reconstruction/$s"
done
