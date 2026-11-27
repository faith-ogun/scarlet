#!/usr/bin/env python3
"""The panels added in final production, and the builder replots at their final sizes (each builder's default build is unchanged; the sizes are environment settings).

    python3 figures/reconstruction/build_final_panels.py           # everything
    python3 figures/reconstruction/build_final_panels.py new       # only the new plots
    python3 figures/reconstruction/build_final_panels.py replots   # only the builder replots

 Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.environ.get("RECON_DIR", f"{HERE}/out")
SRC = f"{R}/final/panels_src"
os.environ["RECON_OUT"] = f"{SRC}/new"
sys.path.insert(0, HERE)
import build_new_panels as B                                       # noqa: E402
from build_new_panels import (P, AX, canvas, axmm, frame, save, need, nice,   # noqa: E402
                              Rectangle, ROOT, COMP_OF, STATE_ORDER, TRAIT_LABEL)
from matplotlib.colors import TwoSlopeNorm                         # noqa: E402

FIGS = os.path.dirname(HERE)
COMPS = ["Malignant epithelial", "Normal epithelial", "Immune", "Stromal"]


# =================================================================================================
# NF6s  Figure 6a: all 22 models, the median and the range, on one line. 162 x 24 mm.
# =================================================================================================
def nf6_strip():
    h = pd.read_csv(need(f"{ROOT}/hpc/layer2b/outputs/accessibility_metrics_harvest.csv"))
    assert len(h) == 22
    r = h.counts_pearsonr_peaks
    med, lo, hi = float(r.median()), float(r.min()), float(r.max())
    assert (round(med, 3), round(lo, 3), round(hi, 3)) == (0.753, 0.677, 0.873), (med, lo, hi)
    h = h.sort_values("counts_pearsonr_peaks").reset_index(drop=True)

    W, H = 162.0, 26.0
    X0, AW, Y0, AH = 37.0, 121.0, 9.0, 12.0
    XL = (0.60, 1.00)
    fig = canvas(W, H)
    ax = axmm(fig, X0, Y0, AW, AH)
    # a deterministic beeswarm: a dot moves up or down a level only when it would touch a neighbour
    upm = (XL[1] - XL[0]) / AW                   # data units per millimetre
    gap, levels, placed = 1.75 * upm, [0, 1, -1, 2, -2, 3, -3], []
    ys = []
    for v in h.counts_pearsonr_peaks:
        for lv in levels:
            if all(abs(v - pv) >= gap for pv, pl in placed if pl == lv):
                placed.append((v, lv)); ys.append(lv); break
    ys = np.array(ys, float) * 1.7               # 1.7 mm between levels
    ax.plot([lo, hi], [0, 0], color=P.BORDER, lw=2.6, solid_capstyle="round", zorder=1)
    ax.scatter(h.counts_pearsonr_peaks, ys, s=11, lw=0.3, edgecolors="white",
               c=[P.COMPARTMENT[COMP_OF[c]] for c in h.cell_type], zorder=3)
    ax.axvline(med, color=P.INK, lw=0.7, ls=(0, (2.4, 1.6)), zorder=2)
    ax.text(med, AH / 2 + 0.6, f"median {med:.3f}", fontsize=AX, color=P.INK, ha="center",
            va="bottom")
    lo_s, hi_s = h.cell_type.iloc[0], h.cell_type.iloc[-1]
    ax.text(lo - 0.006, ys[0], f"{nice(lo_s)} {lo:.3f}", fontsize=AX, color=P.GRAY, ha="right",
            va="center")
    ax.text(hi + 0.006, ys[-1], f"{hi:.3f} {nice(hi_s)}", fontsize=AX, color=P.GRAY, ha="left",
            va="center")
    ax.set_xlim(*XL); ax.set_ylim(-AH / 2, AH / 2)
    ax.set_xticks([0.6, 0.7, 0.8, 0.9, 1.0]); ax.set_yticks([])
    frame(ax, "counts Pearson r, held-out peaks")
    ax.spines["left"].set_visible(False)
    fig.text(1.2 / W, (H - 4.6) / H, "22 sequence models", fontsize=AX, fontweight="bold",
             color="#1A2744", va="baseline")
    for k, c in enumerate(COMPS):
        y = H - 8.6 - k * 3.1
        fig.patches.append(Rectangle((1.4 / W, (y + 0.15) / H), 1.7 / W, 1.7 / H,
                                     transform=fig.transFigure, figure=fig, lw=0,
                                     facecolor=P.COMPARTMENT[c]))
        fig.text(4.0 / W, y / H, c.lower(), fontsize=AX, color="#1F1F1F", va="baseline")
    print(f"  NF6s: median {med:.3f}, range {lo:.3f} ({lo_s}) to {hi:.3f} ({hi_s})")
    return save(fig, "NF6s", "model_performance_strip", "NF6s model strip")


# =================================================================================================
# S-LDSC heatmaps with the significance key written out. 162 mm wide.
# =================================================================================================
def ldsc_keyed(traits, H, fid, stem, label):
    d = B._ldsc()
    Z = d.pivot(index="trait", columns="Name", values="z").loc[traits, STATE_ORDER].to_numpy()
    Bm = d.pivot(index="trait", columns="Name", values="bonf").loc[traits, STATE_ORDER].to_numpy()
    vmax = float(np.ceil(np.nanmax(np.abs(Z))))
    W = 162.0
    fig = canvas(W, H)
    mw = 23 * 4.2
    left = W - mw - 12.0
    mh = len(traits) * 3.6
    y0 = 12.5
    norm = TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax)
    ax = axmm(fig, left, y0, mw, mh)
    ax.imshow(Z, cmap="RdBu_r", norm=norm, aspect="auto", interpolation="nearest")
    for i in range(len(traits)):
        for j in range(23):
            if Bm[i, j]:
                ax.text(j, i, "•", fontsize=AX + 1, ha="center", va="center",
                        color="white" if abs(Z[i, j]) > vmax * 0.55 else P.INK)
    ax.set_xticks(np.arange(23) - 0.5, minor=True)
    ax.set_yticks(np.arange(len(traits)) - 0.5, minor=True)
    ax.grid(which="minor", color="white", lw=0.4); ax.tick_params(which="minor", length=0)
    ax.set_xticks(range(23)); ax.set_xticklabels([nice(s) for s in STATE_ORDER], rotation=90,
                                                  fontsize=AX)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(traits)))
    ax.set_yticklabels([TRAIT_LABEL[t] for t in traits], fontsize=AX)
    ax.tick_params(length=0, pad=1.2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = axmm(fig, left, y0 - 2.2, mw, 1.2)
    cb.set_xlim(0, 23); cb.set_ylim(0, 1); cb.axis("off")
    for j, st in enumerate(STATE_ORDER):
        cb.add_patch(Rectangle((j, 0), 1, 1, fc=P.COMPARTMENT[COMP_OF[st]], lw=0))
    k = axmm(fig, W - 9.0, y0, 1.6, mh)
    k.imshow(np.linspace(vmax, -vmax, 256)[:, None], cmap="RdBu_r", aspect="auto", norm=norm,
             extent=(0, 1, -vmax, vmax))
    k.set_xticks([]); k.yaxis.tick_right(); k.set_yticks([-vmax, 0, vmax])
    k.tick_params(labelsize=AX, length=1.5, width=0.4, pad=1)
    for sp in k.spines.values():
        sp.set_linewidth(0.4)
    k.set_ylabel("coefficient / SE", fontsize=AX, labelpad=1)
    k.yaxis.set_label_position("right")
    # the keys: significance first, then the compartment strip, both left-aligned on the matrix
    import matplotlib as mpl
    sq = axmm(fig, left, 5.3, 3.0, 2.6)
    sq.set_xlim(0, 1); sq.set_ylim(0, 1); sq.axis("off")
    sq.add_patch(Rectangle((0, 0), 1, 1, fc=mpl.colormaps["RdBu_r"](norm(vmax * 0.8)), lw=0))
    sq.text(0.5, 0.5, "•", fontsize=AX + 1, ha="center", va="center", color="white")
    fig.text((left + 4.2) / W, 5.9 / H,
             "P < 0.05 / 276: Bonferroni across all 276 tests (12 traits × 23 states)",
             fontsize=AX, color="#1F1F1F", va="baseline")
    for i, c in enumerate(COMPS):
        x = left + (0.0, 32.0, 61.0, 78.0)[i]
        fig.patches.append(Rectangle((x / W, 1.45 / H), 3.0 / W, 1.2 / H, lw=0,
                                     facecolor=P.COMPARTMENT[c], transform=fig.transFigure,
                                     figure=fig))
        fig.text((x + 4.2) / W, 1.35 / H, c.lower(), fontsize=AX, color="#1F1F1F", va="baseline")
    return save(fig, fid, stem, label)


def nf10a():
    traits = ["A_breast_overall_BCAC_combined_ieu-a-1126", "A_breast_ERpos_BCAC_combined_ieu-a-1127",
              "A_breast_ERneg_BCAC_combined_ieu-a-1128", "A_breast_overall_GCST004988"]
    d = B._ldsc()
    sig = d[d.bonf & d.trait.isin(traits)]
    assert len(sig) == 9 and set(sig.Name) == {"Luminal", "HER2_Luminal", "Luminal_AR_high"}
    assert not d[(d.trait == traits[2]) & d.bonf].shape[0]
    return ldsc_keyed(traits, 57.0, "NF10a", "sldsc_breast_coefficients", "NF10a S-LDSC breast")


def ns_ldsc():
    d = B._ldsc()
    assert int(d.bonf.sum()) == 25
    return ldsc_keyed(list(TRAIT_LABEL), 86.0, "NS27", "sldsc_full_grid", "S-LDSC full grid")


# =================================================================================================
# builder replots: (builder, panel arguments, settings). Output goes to SRC/<tag>/...
# =================================================================================================
REPLOTS = [
    ("S1", "FigureS1/build_S1_atlas_qc.py", ["b", "c", "d"],
     {"S1_OUT": f"{SRC}/S1", "S1B_W_MM": "79", "S1C_W_MM": "79", "S1C_AH_MM": "46",
      "S1D_W_MM": "162", "S1D_AH_MM": "20"}),
    ("S1e", "FigureS1/build_S1e_integration.py", [], {"S1E_OUT": f"{SRC}/S1e", "S1EF_WIDTH_MM": "79"}),
    ("S2", "FigureS2/build_S2_taxonomy.py", ["c", "d", "e", "f"],
     {"S2_OUT": f"{SRC}/S2", "S2C_W_MM": "79", "S2D_W_MM": "79", "S2EF_W_MM": "79"}),
    ("S21", "FigureS3/build_S2_1_cnv.py", ["a", "b", "c", "d", "e", "f", "g"],
     {"S21_OUT": f"{SRC}/S21", "S21_GATE_W_MM": "79", "S21G_W_MM": "162", "S21G_AH_MM": "30"}),
    ("S5", "FigureS6/build_S5_section5_support.py", ["a", "c"], {"S5_OUT": f"{SRC}/S5", "S5A_W_MM": "162"}),
    ("F4", "Figure4/build_F4_lineage_restricted.py", ["a", "c", "d"],
     {"F4_OUT": f"{SRC}/F4", "F4C_SIDE_W_MM": "162", "F4C_SIDE_H_MM": "58", "F4D_W_MM": "79",
      "F4D_H_MM": "66"}),
    ("S7", "FigureS9/build_S7_patient_privacy.py", ["a", "d"], {"S7_OUT": f"{SRC}/S7", "S7A_W": "162",
                                                          "S7A_H": "92"}),
    ("F6", "Figure6/build_F6_links_and_contact.py", ["e"], {"F6_OUT": f"{SRC}/F6", "F6B_GENOME_REF": "1"}),
    ("F5", "Figure5/build_F5_grammar.py", ["f"], {"F5_OUT": f"{SRC}/F5", "F5F_HEADINGS": "1"}),
    # 27 Nov 2026, last corrections: Figure 8a and 8d labels (default outputs, the corrected labels
    # are the panels' own), S22c tumour counts, S22f statistic, S25 link counts
    ("F6ad", "Figure6/build_F6_links_and_contact.py", ["a", "d"], {}),
    ("S9", "FigureS11/build_S9_section9_support.py", ["e"], {"S9_OUT": f"{SRC}/S9"}),
    ("F2", "Figure2/build_figure2_benchmark.py", ["e"], {"F2_OUT": f"{SRC}/F2"}),
    ("F7c", "Figure7/build_F7c_cdyl2_tracks.py", [], {"F7C_OUT": f"{SRC}/F7c", "F7C_DRAWN_MM": "162",
                                                     "F7C_PLACED_MM": "162", "F7C_H_MM": "112"}),
    ("F7", "Figure7/build_F7_risk_to_genes.py", ["b", "e"], {"F7_OUT": f"{SRC}/F7", "F7B_W_MM": "162",
                                                       "F7B_H_MM": "40"}),
]


def contact_79():
    """Figure 9c and 9d: the compartment control and the CCND1 ranking, drawn at 170 mm with type
    scaled for 79 mm placement (the builder's PLACED_MM setting), then scaled uniformly to 79 mm.
    Scripted after two label collisions were fixed."""
    from pypdf import PdfReader, PdfWriter
    out = f"{SRC}/F6_79"
    os.makedirs(out, exist_ok=True)
    env = dict(os.environ, F6_OUT=out, F6_PLACED_F="79", F6_PLACED_G="79")
    r = subprocess.run([sys.executable, f"{FIGS}/Figure6/build_F6_links_and_contact.py", "f", "h"],
                       env=env, cwd=FIGS, capture_output=True, text=True)
    print("\n".join(r.stdout.strip().splitlines()[-8:]))
    if r.returncode:
        print(r.stderr[-2000:]); sys.exit("F6 79 mm failed")
    for stem, new in (("F6f_compartment_control", "compartment_control_79mm"),
                      ("F6g_ccnd1_exemplar", "ccnd1_ranking_79mm")):
        pg = PdfReader(f"{out}/{stem}.pdf").pages[0]
        w0 = float(pg.mediabox.width) / (72 / 25.4)
        assert abs(w0 - 170.0) < 0.05, w0
        pg.scale_by(79.0 / 170.0)
        w = PdfWriter(); w.add_page(pg)
        with open(f"{out}/{new}.pdf", "wb") as fh:
            w.write(fh)
        print(f"  {new}: 170 mm drawn, scaled by {79/170:.4f} to 79 mm")


def crop_contact():
    """S22f: the lower, contact part of the rebuilt Figure 2e, cut at the same blank gutter as
    split_panels.py (74 mm from the top of the 170 x 103 mm panel), vector only."""
    from pypdf import PdfReader, PdfWriter
    from pypdf.generic import RectangleObject
    PTm = 72 / 25.4
    p = PdfReader(f"{SRC}/F2/e/F2e_foundation_model.pdf").pages[0]
    assert abs(float(p.mediabox.width) - 170 * PTm) < 1 and abs(float(p.mediabox.height) - 103 * PTm) < 1
    box = RectangleObject([0, 0, 170 * PTm, (103 - 74.0) * PTm])
    p.mediabox = box; p.cropbox = box
    w = PdfWriter(); w.add_page(p)
    with open(f"{SRC}/F2/alphagenome_contact.pdf", "wb") as fh:
        w.write(fh)
    print("  S22f: contact part cropped from the rebuilt Figure 2e")


def replots(only=None):
    for tag, script, args, env in REPLOTS:
        if only and tag not in only:
            continue
        print(f"\n=== {tag}: {script} {' '.join(args)}")
        e = dict(os.environ, **env)
        for k, v in env.items():                 # builders expect their letter folders to exist
            if k.endswith("_OUT"):
                for L in "abcdefgh":
                    os.makedirs(f"{v}/{L}", exist_ok=True)
        r = subprocess.run([sys.executable, f"{FIGS}/{script}", *args], env=e, cwd=FIGS,
                           capture_output=True, text=True)
        print("\n".join(r.stdout.strip().splitlines()[-14:]))
        if r.returncode:
            print(r.stderr[-3000:])
            sys.exit(f"{tag} failed")


if __name__ == "__main__":
    what = sys.argv[1:] or ["new", "replots"]
    if "new" in what:
        nf6_strip(); nf10a(); ns_ldsc()
    if "replots" in what:
        replots()
        contact_79()
        crop_contact()
    if "contact" in what:
        contact_79()
    tags = [a for a in what if a not in ("new", "replots", "contact")]
    if tags:
        replots(tags)
