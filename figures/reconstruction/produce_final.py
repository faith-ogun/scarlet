#!/usr/bin/env python3
"""Composes the ten main and 25 supplementary figures as vector PDFs with their panel letters, plus 600 dpi PNGs and the panel manifest. Each panel PDF is trimmed to its ink plus 0.6 mm as a vector crop, placed at scale 1.000 (asserted) row by row on a 170 mm page with 4 mm margins and gutters, and lettered in 10 pt bold Arial; the script stops if a font is not embedded or is Type 3, or if any of the 95 earlier panels is missing or placed twice.

    python3 figures/reconstruction/build_final_panels.py   # new plots and builder replots
    python3 figures/reconstruction/produce_final.py        # this: trim, compose, export

 Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys

import fitz
import numpy as np
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
HERE = os.path.dirname(os.path.abspath(__file__))
FIGD = os.path.dirname(HERE)
R = os.environ.get("RECON_DIR", f"{HERE}/out")
V1, V2, SRC = f"{R}/panels", f"{R}/v2/panels", f"{R}/final/panels_src"
OUT = os.environ.get("FIGURES_OUT", f"{R}/figures")
TMP = os.environ.get("TMPDIR", "/tmp") + "/recon_final"
PT = 72 / 25.4
MARGIN, GUTTER, CANVAS, STRIP, PAD = 4.0, 4.0, 170.0, 3.0, 0.6
ARIAL_BOLD = os.environ.get("ARIAL_BOLD", "/System/Library/Fonts/Supplemental/Arial Bold.ttf")
LETTER_PT = 10.0


def X(old, src, what, action="reuse", letter=None):
    return dict(old=old, src=src, what=what, action=action, letter_fixed=letter)


def STACK(*members):
    """Panels stacked in one column inside a row (Figure 10, 27 Nov 2026 production tweak)."""
    return dict(stack=list(members))


F = lambda p: f"{FIGD}/{p}"
N1 = lambda p: f"{V1}/{p}"
N2 = lambda p: f"{V2}/{p}"
S = lambda p: f"{SRC}/{p}"
CENTRE = "centre"

# ---- the ten main figures ------------------------------------------------------------------------
MAIN = [
    ("Figure 1", "Atlas construction and annotation", [
        [X("NEW", N2("NF1/NF1a_cohort_design"), "seven cohorts: six discovery, one held out", "new schematic")],
        [X("NEW", N2("NF1/NF1e_study_workflow"), "study workflow, three lanes, with the figure for each step", "new schematic")],
        [X("OLD_F1c", F("Figure1/B_celltype_umap_half"), "23-state UMAP with key"),
         X("OLD_F1d", N2("NF1/NF1d_marker_heatmap_halfwidth"), "37 display markers by state", "replotted, transposed")]]),
    ("Figure 2", "Atlas-scale analytical safeguards", [
        [X("OLD_F2a", N2("NF2/NF2a_size_and_depth"), "region count against nuclei and fragments", "replotted at 162 mm")],
        [X("OLD_F2b", N2("NF2/NF2b_copynumber_artefact"), "copy number read as accessibility", "replotted at 79 mm; correction 1"),
         X("OLD_F2c", F("Figure2/panels/c/F2c_breadth_null"), "22, 3, 3, 14 across 528 tests", "one correction rule")]]),
    ("Figure 3", "Independent evaluation in a held-out cohort", [
        [X("NEW", N2("NF3/NF3a_heldout_design_strip"), "16 libraries, 15 donors; 50,514 nuclei", "new strip")],
        [X("NEW", N2("NF3/NF3b_annotation_agreement"), "agreement, kappa and recall", "new plot")],
        [X("NEW", N2("NF3/NF3c_subtype_set_concordance"), "six set concordances, donor-permutation p", "new plot")]]),
    ("Figure 4", "Epithelial organisation and sample-associated heterogeneity", [
        [X("OLD_F3a", F("Figure3/panels/a/F3a_progenitor_arch"), "progenitor score along the axis"),
         X("OLD_F3c", F("Figure3/panels/b/F3b_label_ordering_ridgeline"), "label distributions along the axis")],
        [X("OLD_F3b", N2("NF4/NF4b_arch_per_cohort"), "the curve in four cohorts", "replotted at 162 x 47 mm")],
        [X("OLD_F3d", N2("NF4/NF4d_motif_cascade_103mm"), "chromVAR motif accessibility across labels", "replotted at 103 x 68 mm"),
         X("OLD_S9c", N2("NF4/NF4e_within_library_pairing_compact"), "32 libraries, copy-number flagged against immune", "replotted; promoted from the supplement")]]),
    ("Figure 5", "Tumour-associated accessibility and inherited risk", [
        [X("OLD_F4a", N2("NF5/NF5a_epithelial_composition_six_labels"), "six epithelial labels, 240,375 nuclei", "new plot replacing the tissue UMAP"),
         X("NEW", N2("NF5/NF5c_gained_lost_counts"), "regions gained and lost, four contrasts", "new plot")],
        [X("OLD_F4e", F("Figure4/panels/f/F4f_lineage_restriction"), "lineage restriction z")],
        [X("OLD_F4f", N2("NF5/NF5f_risk_and_copy_clean"), "risk enrichment, copy-clean rerun and lost-set control", "new plot replacing old 4f and the copy-clean panel")]]),
    ("Figure 6", "Sequence models and the motif lexicon", [
        [X("NEW", S("new/NF6/NF6s_model_performance_strip"), "22 models' held-out Pearson r, median and range", "new compact strip")],
        [X("OLD_F5a", F("Figure5/panels/A/F5a_motif_lexicon"), "the 39-motif lexicon by state", "correction 2 labels; colour scale names its denominator, positive seqlets (Draft 8)")]]),
    ("Figure 7", "Motif grammar and external checks", [
        [X("OLD_F5d-examples", N2("NF6/NF6d2_spacing_examples_strip"), "three example pairs against the stratified null", "replotted from old 5d")],
        [X("OLD_F5d", N2("NF6/NF6d_spacing_excess"), "223 of 484 pairs constrain spacing", "replotted from old 5d"),
         X("OLD_F5e", N2("NF6/NF6e_cistrome_coverage"), "share of interpreted regions covered", "replotted from old 5e")],
        [X("OLD_F5f", S("F5/F5f_external_anchor"), "identity, region cell type, placement; 226 tests", "three headings added; middle axis is epithelial over immune; blood-tracks heading moved between TFAP2C and CEBPB (Draft 8)")]]),
    ("Figure 8", "Candidate enhancer-gene associations", [
        [X("OLD_F6a", F("Figure6/panels/a/F6a_map_confidence"), "links by tier and support", "tier rules and support axes on the panel"),
         X("OLD_F6b", N2("NF7/NF7b_link_distance"), "distance to linked gene", "replotted at 79 x 58 mm")],
        [X("OLD_F6c", F("Figure6/panels/c/F6c_external_instruments"), "link against nearest gene in three benchmarks", "relabelled"),
         X("OLD_F6d", F("Figure6/panels/d/F6d_gene_density_reversal"), "reassigned minus concordant contact by gene density", "axis names both link sets")]]),
    ("Figure 9", "Three-dimensional chromatin organisation", [
        [X("OLD_F6e", S("F6/F6b_lineage_contact"), "median log2 luminal/basal contact; -0.681 genome-wide median", "reference line added"),
         X("OLD_F6g", F("Figure6/panels/h/F6h_er_diagonal_contact"), "ER-positive against ER-negative risk elements", "font scale fixed 27 Nov")],
        [X("OLD_F6f", S("F6_79/compartment_control_79mm"), "compartment control", "rebuilt at 79 mm; header and z labels fixed"),
         X("OLD_F6h", S("F6_79/ccnd1_ranking_79mm"), "ten genes by luminal-arm contact", "rebuilt at 79 mm; note moved off the CCND1 label")],
        [X("OLD_F6i", N2("NF8/NF8f_ccnd1_locus_fullwidth"), "CCND1 locus", "replotted at 162 x 82 mm")]]),
    # 27 Nov 2026, page fit: the four lower panels stand in two columns (b over d, c over
    # e) rather than two rows, with 2 mm outer and 3.5 mm vertical spacing, so the artwork drops from
    # 203.9 mm to about 187 mm and figure plus 10 pt legend stays within 225 mm. Reading order, panel
    # sizes, type and content are unchanged; letters are fixed so they still run a to e.
    ("Figure 10", "Inherited susceptibility and candidate target genes", [
        [X("NEW", S("new/NF10/NF10a_sldsc_breast_coefficients"), "S-LDSC coefficient / SE, Bonferroni over 276", "new plot; significance key written out", letter="a")],
        [STACK(X("OLD_F7a", N2("NF9/NF9b_lineage_matched_pairs"), "12 foregrounds matched and crossed; 2.25x against 1.08x", "replotted as paired dots", letter="b"),
               X("NEW", N2("NF9/NF9d_locus_gene_counts"), "127, 113, 41 loci; 77 and 41 genes", "new plot", letter="d")),
         STACK(X("NEW", N2("NF9/NF9c_heldout_er_test_strips"), "pre-specified held-out ER test, p = 0.21", "new plot", letter="c"),
               X("OLD_F7e", F("Figure7/panels/e/F7e_fachal_concordance"), "INQUISIT concordance", letter="e"))]],
     dict(vmargin=2.0, vgap=3.5)),
]

# ---- 25 supplementary figures, each one page, in order of first mention -------------------------
SUPP = [
    ("Figure S1", "Cohort inventory and per-nucleus quality", [
        [X("OLD_F1a", N2("NF1/NF1b_cohort_oncoprint"), "87 samples, nuclei and metadata", "moved from main Figure 1")],
        [X("OLD_S1a", F("FigureS1/panels/a/S1a_percell_qc"), "per-nucleus QC by cohort")]]),
    ("Figure S2", "Per-sample quality and the consensus peak set", [
        [X("OLD_S1b", S("S1/b/S1b_persample_qc"), "per-sample QC", "replotted at 79 mm"),
         X("OLD_S1c", S("S1/c/S1c_peakset"), "peaks by distance to the nearest TSS", "replotted at 79 mm")]]),
    ("Figure S3", "Integration across cohorts and platforms", [
        [X("OLD_F1b", F("Figure1/D_integration_pair"), "cohort and platform UMAPs", "moved from main Figure 1")],
        [X("OLD_S1d", S("S1e/f/S1f_scib_metrics"), "composition-robust integration metrics", "replotted at 79 mm"),
         X("OLD_S1e", S("S1e/e/S1e_ilisi_vs_ceiling"), "iLISI against each state's ceiling", "replotted at 79 mm")],
        [X("OLD_S1f", S("S1/d/S1d_compartment_mixing"), "same-cohort neighbours by compartment", "replotted at 162 mm")]]),
    ("Figure S4", "Compartments and agreement with two RNA references", [
        [X("OLD_F1e", F("Figure1/E_compartments_row"), "the four compartments on the embedding", "moved from main Figure 1")],
        [X("OLD_S2a", F("FigureS2/S2a_transfer_agreement"), "label-transfer agreement by state")]]),
    ("Figure S5", "Where each state's nuclei were assigned in each reference", [
        [X("OLD_S2b", F("FigureS2/S2b_reference_destination"), "reference destination matrices")]]),
    ("Figure S6", "Transfer confidence, cohort make-up and copy-number score of each state", [
        [X("OLD_S2c", S("S2/c/S2c_transfer_confidence"), "transfer prediction score", "replotted at 79 mm"),
         X("OLD_S2d", S("S2/d/S2d_cohort_representation"), "cohort composition", "replotted at 79 mm")],
        [X("OLD_S2e", S("S2/e/S2e_cnv_score_distribution"), "copy-number score by state", "replotted at 79 mm"),
         X("OLD_S2f", S("S2/f/S2f_fraction_aneuploid"), "fraction above the gate by state", "replotted at 79 mm; heading corrected")]]),
    ("Figure S7", "Copy number inferred from chromatin accessibility", [
        [X("OLD_S3a", S("S21/a/S2.1a_cnv_genome_profile"), "genome profile", "chromosome numbers placed where they clear their neighbours")],
        [X("OLD_S3b", S("S21/b/S2.1b_singlecell_cnv_heatmap"), "per-nucleus heatmap", "chromosome axis labelled more fully"),
         X("OLD_S3c", S("S21/c/S2.1c_cnv_persample_heatmap"), "per-sample heatmap", "chromosome axis labelled more fully; sample axis reads 76 samples with malignant epithelial nuclei (Draft 8)")],
        [X("OLD_S3d", S("S21/d/S2.1d_cnv_oncogene_matrix"), "amplification targets", "rebuilt with the same chromosome axis; sample axis reads 76 samples, ordered by amplification burden (Draft 8)")]]),
    ("Figure S8", "Setting and checking the copy-number gate", [
        [X("OLD_S3e", S("S21/e/S2.1e_cnv_score_distribution"), "score density by compartment", "replotted at 79 mm"),
         X("OLD_S3f", S("S21/f/S2.1f_persample_vs_global"), "per-sample against global reference", "replotted at 79 mm")],
        [X("OLD_S3g", S("S21/g/S2.1g_persample_threshold"), "per-sample thresholds", "replotted at 162 mm")]]),
    ("Figure S9", "Controls for the breadth-matched null and the subtype region sets", [
        [X("OLD_S4a", F("FigureS4/panels/b/S3b_null_funnel"), "nulls across 528 tests", "corrected 27 Nov"),
         X("OLD_S4d", F("FigureS4/panels/a/S3a_blockdiag_heatmap"), "subtype-specific regions")],
        [X("OLD_S4b", F("FigureS4/panels/d/S3d_null_controls"), "ChIP-Atlas controls")]]),
    ("Figure S10", "Robustness of the epithelial ordering, and motif selection", [
        [X("OLD_S5a", F("FigureS5/panels/a/S4a_ordering_bootstrap"), "bootstrap adjacency support")],
        [X("OLD_S5b", F("FigureS5/panels/b/S4b_motif_selection_audit"), "motif selection")]]),
    ("Figure S11", "Sample-associated chromatin neighbourhoods", [
        [X("OLD_S9a", S("S7/S7a_privacy_continuum"), "per-state sample-associated neighbourhood specificity", "replotted at 162 mm; copy-number rows renamed")],
        [X("OLD_S9b", F("FigureS9/panels/c/S7c_privacy_on_embedding"), "effective samples on the embedding"),
         X("OLD_S9d", S("S7/S7d_tricolour_corrected"), "per-state against compartment", "key names the two methods")]]),
    ("Figure S12", "Epithelial composition of normal and tumour tissue", [
        [X("NEW-all10", N2("NS8/NS8h_epithelial_composition_all_ten_states"), "all ten epithelial states, 300,594 nuclei", "new plot"),
         X("OLD_F4a-umap", S("F4/F4a_arms_on_embedding"), "tissue on the embedding", "moved from main Figure 4; grey nuclei relabelled")],
        [X("OLD_S6a", S("S5/S5a_per_sample_composition"), "per-sample composition", "replotted at 162 mm")]]),
    ("Figure S13", "Named regions gained and lost in tumour", [
        [X("OLD_F4c", S("F4/F4c_named_regions"), "named regions, nearest genes", "moved from main Figure 4; lineages side by side; totals over their halves")]]),
    ("Figure S14", "The tumour-normal shift follows lineage and holds against matched backgrounds", [
        [X("OLD_F4b", F("Figure4/panels/b/F4b_lineage_beats_tissue"), "correlogram, Regner discovery", "moved from main Figure 4"),
         X("OLD_F4d", S("F4/F4d_within_cohort_control"), "each set against its matched background", "moved from main Figure 4; replotted at 79 mm")],
        [X("OLD_S6e", F("FigureS6/panels/e/S5e_matched_null"), "overlap against matched nulls")]]),
    ("Figure S15", "Robustness to reference choice and promoter definition", [
        [X("OLD_S6d", F("FigureS6/panels/d/S5d_within_cohort_reference"), "within-cohort reference"),
         X("OLD_S6b", F("FigureS6/panels/f/S5f_promoter_shift_withdrawn"), "promoter definition")],
        [X("OLD_S6c", S("S5/S5c_reference_sensitivity"), "reference sensitivity", "column reference now Figure 5c")]]),
    ("Figure S16", "Controls on the risk-variant enrichment", [
        [X("OLD_S7a", F("FigureS7/panels/c/S10c_copynumber_control"), "copy-gain shares and copy-clean detail"),
         X("OLD_S7c", F("FigureS7/panels/b/S10b_receptor_class_control"), "receptor-class control")],
        [X("OLD_S7b", F("FigureS7/panels/d/S10d_link_coverage_at_risk_elements"), "link coverage at risk elements")],
        [X("OLD_S7d", F("FigureS7/panels/a/S10a_variant_set_anatomy"), "the eight variant sets")]]),
    ("Figure S17", "Extended views of the motif grammar, and AlphaGenome against measured accessibility", [
        [X("OLD_F2e-top", N1("NF6/NF6a1_alphagenome_accessibility"), "AlphaGenome against measured accessibility", "vector crop of old 2e, moved from main")],
        [CENTRE,
         X("OLD_F5d-orientation", N1("NS10/NS10o_orientation_pooled"), "orientation, pooled z", "vector crop of old 5d"),
         X("OLD_F5e-cumulative", N1("NS10/NS10c_cistrome_cumulative"), "cumulative cistrome curves", "vector crop of old 5e")],
        [X("OLD_S8c", F("FigureS8/panels/e/S6e_anchor_by_compartment"), "identity rank by compartment, 226 tests", "corrected 27 Nov"),
         X("OLD_S8e", F("FigureS8/panels/d/S6d_spacing_nulls"), "spacing nulls")]]),
    ("Figure S18", "Sequence-model provenance, held-out performance and motif recurrence", [
        [X("OLD_S8a", F("FigureS8/panels/a/S6a_model_provenance"), "model provenance")],
        [X("NEW-perf-by-state", N2("NF6/NF6a2_chrombpnet_heldout_pearson"), "held-out Pearson r by state", "new plot, moved from main Figure 6"),
         X("OLD_F5b", F("Figure5/panels/B/F5b_breadth_against_support"), "motif recurrence across states", "moved from main Figure 5")]]),
    ("Figure S19", "Lexicon parameters, motif naming and the unmatched motifs", [
        [X("OLD_S8b", F("FigureS8/panels/c/S6c_parameter_sweeps"), "lexicon parameter sweeps"),
         X("OLD_S8d", F("FigureS8/panels/b/S6b_tomtom_q"), "TOMTOM q, 648 of 806", "corrected 27 Nov")],
        [X("OLD_F5c", F("Figure5/panels/e/F5e_unnamed_patterns"), "the ten unmatched recurrent motifs", "moved from main Figure 5")]]),
    ("Figure S20", "Subtype-set intersections and motif-name degeneracy", [
        [X("OLD_S4c", F("FigureS4/panels/c/S3c_dar_overlap_upset"), "subtype set intersections")],
        [X("OLD_F2d", F("Figure2/panels/d/F2d_motif_population"), "best against runner-up q", "moved from main Figure 2")]]),
    ("Figure S21", "Construction and benchmarking of the peak-to-gene map", [
        [X("OLD_S10a", F("FigureS10/panels/d/S8d_circularity_bound"), "circularity bound"),
         X("OLD_S10f", F("FigureS10/panels/e/S8e_abc_across_evaluations"), "average precision across evaluations")],
        [X("OLD_S10b", F("FigureS10/panels/f/S8f_link_sign_breadth"), "link sign by breadth")],
        [X("OLD_S10c", F("FigureS10/panels/a/S8a_instrument_coverage"), "benchmark coverage", "grey key reads comparison universe, not as deposited (Draft 9)")],
        [X("OLD_S10d", F("FigureS10/panels/b/S8b_predictor_budget"), "predictor budget"),
         X("OLD_S10e", F("FigureS10/panels/c/S8c_discordant_pairs"), "discordant pairs")]]),
    ("Figure S22", "Controls for lineage-matched contact in primary tumour HiChIP", [
        [X("OLD_F2e-bottom", S("F2/alphagenome_contact"), "AlphaGenome contact against measured maps", "vector crop of rebuilt old 2e; statistic labelled, key corrected")],
        [X("OLD_S11a", F("FigureS11/panels/b/S9b_arm_offset_by_distance"), "arm offset by distance; -0.681 reference"),
         X("OLD_S11c", F("FigureS11/panels/c/S9c_compartment_background"), "compartment background")],
        [X("OLD_S11b", S("S9/S9e_antibody_free_control"), "antibody-free control", "tumours in the comparison named")],
        [X("OLD_S11d", F("FigureS11/panels/d/S9d_distance_preserving_shuffle"), "distance-preserving shuffle"),
         X("OLD_S11e", F("FigureS11/panels/a/S9a_hichip_coverage"), "coverage by separation")]]),
    ("Figure S23", "Partitioned heritability across traits, and the original enrichment views", [
        [X("NEW-ldsc-grid", S("new/NS27/NS27_sldsc_full_grid"), "S-LDSC, 12 traits x 23 states", "new plot")],
        [X("OLD_F7a-scatter", F("Figure7/panels/a/F7a_er_diagonal_accessibility"), "observed against expected", "moved from main Figure 7"),
         X("OLD_F7b", F("Figure7/panels/d/F7d_leave_one_locus_out"), "leave-one-locus-out", "moved from main Figure 7")]]),
    ("Figure S24", "Locus narrowing and the 41 supported candidate genes", [
        [X("OLD_F7c", S("F7/F7b_locus_narrowing"), "candidate genes per locus", "moved from main Figure 7; replotted at 162 mm")],
        [X("OLD_F7d", S("F7/F7f_candidate_gene_shortlist"), "the 41 genes supported on at least one axis", "moved from main Figure 7; tier and support key added")]]),
    ("Figure S25", "The 16q23.2 CDYL2 locus", [
        [X("OLD_F7f", S("F7c/F7c_cdyl2_locus"), "CDYL2 locus", "moved from main Figure 7; replotted at 162 x 112 mm; link counts stated")]]),
]

REPLACED = {"OLD_F4f-bars": "old 4f's three bars: carried by Figure 5d with the copy-clean rerun and lost-set control",
            "OLD_S7a-compact": "the first-round compact copy-clean plot: carried by Figure 5d"}
OLD_ALL = ([f"OLD_F1{c}" for c in "abcde"] + [f"OLD_F2{c}" for c in "abcde"] + [f"OLD_F3{c}" for c in "abcd"]
           + [f"OLD_F4{c}" for c in "abcdef"] + [f"OLD_F5{c}" for c in "abcdef"] + [f"OLD_F6{c}" for c in "abcdefghi"]
           + [f"OLD_F7{c}" for c in "abcdef"]
           + [f"OLD_S{n}{c}" for n, cs in ((1, "abcdef"), (2, "abcdef"), (3, "abcdefg"), (4, "abcd"), (5, "ab"),
                                           (6, "abcde"), (7, "abcd"), (8, "abcde"), (9, "abcd"), (10, "abcdef"),
                                           (11, "abcde")) for c in cs])


def old_ref(o):
    """OLD_F4a-umap -> 'Fig. 4a (UMAP)'; OLD_S2c -> 'Fig. S2c'; NEW -> 'new'."""
    if not o.startswith("OLD_"):
        return "new"
    m = re.match(r"OLD_(F|S)(\d+)([a-z])(?:-(.+))?$", o)
    kind, n, c, part = m.groups()
    ref = f"Fig. {'' if kind == 'F' else 'S'}{n}{c}"
    return ref + (f" ({part.replace('-', ' ')})" if part else "")


# ---- trimming ----------------------------------------------------------------------------------
def render(pdf, dpi=300):
    os.makedirs(TMP, exist_ok=True)
    h = hashlib.md5((pdf + str(os.path.getmtime(pdf)) + str(dpi)).encode()).hexdigest()[:12]
    stem = f"{TMP}/{h}"
    if not os.path.exists(stem + ".png"):
        subprocess.run(["pdftocairo", "-png", "-r", str(dpi), "-singlefile", pdf, stem], check=True)
    return stem + ".png"


def trim(src, dst):
    """Vector-crop src.pdf to its ink plus PAD mm, as dst.pdf. Returns (w, h) in mm."""
    from pypdf import PdfReader, PdfWriter
    from pypdf.generic import RectangleObject
    pdf = src + ".pdf"
    if not os.path.exists(pdf):
        sys.exit(f"missing {pdf}")
    page = PdfReader(pdf).pages[0]
    W, H = float(page.mediabox.width) / PT, float(page.mediabox.height) / PT
    a = np.asarray(Image.open(render(pdf)).convert("L")) < 245
    ys, xs = np.where(a)
    px = a.shape[1] / W
    x0, x1 = max(0.0, xs.min() / px - PAD), min(W, (xs.max() + 1) / px + PAD)
    y0, y1 = max(0.0, ys.min() / px - PAD), min(H, (ys.max() + 1) / px + PAD)
    ox, oy = float(page.mediabox.left), float(page.mediabox.bottom)
    box = RectangleObject([ox + x0 * PT, oy + (H - y1) * PT, ox + x1 * PT, oy + (H - y0) * PT])
    page.mediabox = box; page.cropbox = box
    w = PdfWriter(); w.add_page(page)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with open(dst + ".pdf", "wb") as fh:
        w.write(fh)
    return (x1 - x0), (y1 - y0)


# ---- placement ---------------------------------------------------------------------------------
def place(rows, vmargin=MARGIN, vgap=GUTTER):
    """Rows of panels on the canvas. A STACK is one column of panels inside a row, separated by
    vgap. vmargin and vgap set the vertical white space only; horizontal margins and gutters are
    always the 4 mm grid, so the side letters keep their room."""
    out, y, notes = [], vmargin, []
    for r in rows:
        centre = bool(r) and r[0] == CENTRE
        r = [p for p in r if p != CENTRE]
        for p in r:
            if "stack" in p:
                p["w"] = max(m["w"] for m in p["stack"])
                p["h"] = sum(m["h"] for m in p["stack"]) + vgap * (len(p["stack"]) - 1)
        content = sum(p["w"] for p in r) + GUTTER * (len(r) - 1)
        if content > CANVAS + 0.05:
            sys.exit(f"row starting {r[0]['old']} is {content:.1f} mm wide; replot needed")
        if content <= CANVAS - 2 * MARGIN:
            margin = (CANVAS - content) / 2 if centre else MARGIN
        else:
            margin = max(0.0, (CANVAS - content) / 2)
            notes.append(f"{content:.1f} mm row, outer margins {margin:.1f} mm")
        side = [margin] + [GUTTER] * (len(r) - 1)
        strip = STRIP if min(side) < 3.0 else 0.0
        y += strip
        x = margin
        for p in r:
            if "stack" in p:
                yy = y
                for m in p["stack"]:
                    out.append(dict(m, x=x, y=yy, mode="top" if strip else "side"))
                    yy += m["h"] + vgap
            else:
                out.append(dict(p, x=x, y=y, mode="top" if strip else "side"))
            x += p["w"] + GUTTER
        y += max(p["h"] for p in r) + vgap
    return out, y - vgap + vmargin, notes


# ---- composition -------------------------------------------------------------------------------
def compose(placed, H, dst, letters=True):
    doc = fitz.open()
    page = doc.new_page(width=CANVAS * PT, height=H * PT)
    for p in placed:
        src = fitz.open(p["file"] + ".pdf")
        r = src[0].rect
        assert abs(r.width / PT - p["w"]) < 0.01 and abs(r.height / PT - p["h"]) < 0.01, p["file"]
        rect = fitz.Rect(p["x"] * PT, p["y"] * PT, p["x"] * PT + r.width, p["y"] * PT + r.height)
        page.show_pdf_page(rect, src, 0)               # same size as the source: scale 1.000
        src.close()
        if letters:
            if p["mode"] == "side":
                pt = fitz.Point((p["x"] - 3.3) * PT, (p["y"] + 3.4) * PT)
            else:
                pt = fitz.Point((p["x"] + 0.2) * PT, (p["y"] - 0.7) * PT)
            page.insert_text(pt, p["letter"], fontsize=LETTER_PT, fontname="ArialBold",
                             fontfile=ARIAL_BOLD, color=(0, 0, 0))
    doc.set_metadata({"title": os.path.basename(dst), "author": "Faith Ogundimu",
                      "creator": "SCARLET produce_final.py", "producer": "PyMuPDF"})
    doc.subset_fonts()                                  # the letter font, as a subset
    tmp = f"{TMP}/{os.path.basename(dst)}.pdf"
    doc.save(tmp, garbage=4, deflate=True)
    doc.close()
    subprocess.run(["pdftocairo", "-png", "-r", "600", "-singlefile", tmp, f"{TMP}/{os.path.basename(dst)}"],
                   check=True)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copyfile(tmp, dst + ".pdf")
    shutil.copyfile(f"{TMP}/{os.path.basename(dst)}.png", dst + ".png")
    fonts = subprocess.run(["pdffonts", dst + ".pdf"], capture_output=True, text=True).stdout
    bad = [l for l in fonts.splitlines()[2:] if l.split() and (l.split()[-5] != "yes" or "Type 3" in l)]
    if bad:
        sys.exit(f"font problem in {dst}.pdf:\n" + "\n".join(bad))
    return fonts


def main(only=()):
    """`only`: the figure names to export. The rest are trimmed and enter the manifest but their
    files are left exactly as they are (27 Nov 2026, last corrections: replace affected exports only)."""
    os.makedirs(TMP, exist_ok=True)
    manifest, seen, canvas_rows = [], {}, []
    for group, specs, folder in (("main", MAIN, "Main figures"), ("supp", SUPP, "Supplementary figures")):
        for spec in specs:
            name, title, rows = spec[:3]
            opts = spec[3] if len(spec) > 3 else {}
            tag = name.replace("Figure ", "Fig")
            for r in rows:
                for p in [m for q in r if q != CENTRE for m in (q["stack"] if "stack" in q else [q])]:
                    stem = re.sub(r"^N[FS]\d+[a-z]?\d?_", "", os.path.basename(p["src"]))
                    p["file"] = f"{R}/final/_trimmed/{tag}/{stem}"
                    p["w"], p["h"] = trim(p["src"], p["file"])
                    key = p["old"] if p["old"].startswith("OLD_") else f"{name}:{p['src']}"
                    if key in seen:
                        sys.exit(f"{key} placed twice ({seen[key]} and {name})")
                    seen[key] = name
            placed, H, notes = place(rows, opts.get("vmargin", MARGIN), opts.get("vgap", GUTTER))
            single = len(placed) == 1
            for i, p in enumerate(placed):
                p["letter"] = "" if single else (p.get("letter_fixed") or "abcdefghij"[i])
            placed.sort(key=lambda p: p["letter"])
            if group == "main":
                assert H <= 225, f"{name} is {H:.1f} mm"
            assert H <= 225, f"{name} is {H:.1f} mm"
            dst = f"{OUT}/{folder}/{name}"
            if not only or name in only:
                compose(placed, H, dst, letters=not single)
            canvas_rows.append((name, title, H, len(placed), notes))
            print(f"  {name:11s} 170 x {H:6.1f} mm  {len(placed)} panels" + (f"  [{'; '.join(notes)}]" if notes else ""))
            for p in placed:
                manifest.append(dict(
                    figure=name, panel=p["letter"] or "(single panel)", title=title,
                    old_reference=old_ref(p["old"]), old_id=p["old"], shows=p["what"], change=p["action"],
                    w_mm=f"{p['w']:.1f}", h_mm=f"{p['h']:.1f}", x_mm=f"{p['x']:.1f}", y_mm=f"{p['y']:.1f}",
                    canvas_mm=f"170 x {H:.1f}", figure_file=f"{folder}/{name}.pdf"))
    covered = {o.split("-")[0] for o in seen if o.startswith("OLD_")}
    missing = [o for o in OLD_ALL if o not in covered]
    if missing:
        sys.exit(f"old panels with no destination: {missing}")
    cols = list(manifest[0].keys())
    for dst in (f"{OUT}/panel_manifest_FINAL.tsv", f"{HERE}/panel_manifest_FINAL.tsv"):
        with open(dst, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(manifest)
    with open(f"{HERE}/canvas_FINAL.tsv", "w") as fh:
        fh.write("figure\ttitle\twidth_mm\theight_mm\tpanels\tnotes\n")
        for n, t, H, k, notes in canvas_rows:
            fh.write(f"{n}\t{t}\t170\t{H:.1f}\t{k}\t{'; '.join(notes)}\n")
    print(f"  {len(manifest)} panels placed; all {len(OLD_ALL)} old panels accounted for")


if __name__ == "__main__":
    main(tuple(sys.argv[1:]))
