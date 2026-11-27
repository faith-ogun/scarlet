#!/usr/bin/env python3
"""Panels replotted at the 162 mm and 79 mm column widths of the ten-figure layout, from existing outputs only.

    python3 figures/reconstruction/build_v2_panels.py [panel ...]

 Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import json
import os
import sys

import numpy as np
import pandas as pd

V2 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "v2", "panels")
os.environ.setdefault("RECON_OUT", V2)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_new_panels as B                                   # noqa: E402
from build_new_panels import (P, AX, LAB, canvas, axmm, frame, save, need, nice, Rectangle,   # noqa: E402
                              FancyBboxPatch, ROOT, FIG, L5O, HOLD, EPI_MAL, EPI_NORM)
SIX = ["Basal_Myoepithelial", "Normal_Myoepithelial", "Normal_Epithelium_Mixed", "Luminal",
       "Luminal_Proliferating", "Luminal_AR_high"]


def _composition(states):
    cc = pd.read_csv(need(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv"),
                     usecols=["Sample", "celltype_v3"])
    cc["tissue"] = cc.Sample.map(B._tissue_by_sample())
    e = cc[cc.celltype_v3.isin(states) & cc.tissue.isin(["Normal", "Tumour"])]
    tab = e.groupby(["tissue", "celltype_v3"]).size().unstack(fill_value=0).reindex(columns=states,
                                                                                    fill_value=0)
    return tab, tab.sum(axis=1)


def _comp_bars(states, W, H, fid, stem, label, keycols=2):
    tab, tot = _composition(states)
    fig = canvas(W, H)
    nkey = int(np.ceil(len(states) / keycols))
    key_h = nkey * 2.9 + 1.0
    ax = axmm(fig, 17, key_h + 9.0, W - 17 - 12.5, H - key_h - 12.0)
    for yi, t in ((1, "Normal"), (0, "Tumour")):
        left = 0.0
        for st in states:
            f = 100 * tab.loc[t, st] / tot[t]
            ax.barh(yi, f, left=left, height=0.62, color=P.CELLTYPE[st], lw=0.3, ec="white")
            if f >= 9:
                ax.text(left + f / 2, yi, f"{f:.0f}%", fontsize=AX, ha="center", va="center",
                        color="white" if st in ("Normal_Epithelium_Mixed", "Normal_Myoepithelial")
                        else P.INK)
            left += f
        ax.text(101.5, yi, f"{int(tot[t]):,}", fontsize=AX, va="center", color=P.INK)
    ax.set_yticks([1, 0]); ax.set_yticklabels(["normal\ntissue", "tumour\ntissue"], fontsize=AX,
                                              linespacing=1.0)
    ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100]); ax.set_ylim(-0.5, 1.5)
    frame(ax, "epithelial nuclei (%)")
    colw = (W - 4) / keycols
    for i, st in enumerate(states):
        cx, cy = 2 + (i % keycols) * colw, key_h - 1.2 - (i // keycols) * 2.9
        fig.patches.append(Rectangle((cx / W, (cy - 0.6) / H), 1.2 / W, 1.2 / H,
                                     transform=fig.transFigure, fc=P.CELLTYPE[st], lw=0))
        fig.text((cx + 1.8) / W, cy / H, nice(st), fontsize=AX, va="center", color=P.INK)
    return tab, tot, save(fig, fid, stem, label)


# NF5a, MAIN: the six epithelial labels found in normal tissue, the population of old Figure 4a and
# of the Results text (240,375 nuclei; Luminal 54.6% of the tumour arm; largest shift 46.6 points).
def nf5a():
    tab, tot, ok = _comp_bars(SIX, 79, 50, "NF5a", "epithelial_composition_six_labels",
                              "NF5a six-label composition")
    pc = 100 * tab.div(tot, axis=0)
    shift = (pc.loc["Tumour"] - pc.loc["Normal"])
    assert (int(tot["Normal"]), int(tot["Tumour"])) == (100306, 140069)
    assert round(pc.loc["Tumour", "Luminal"], 1) == 54.6 and round(shift.abs().max(), 1) == 46.6
    return ok


# NS8 composition overview: all ten epithelial states, labelled as such (300,594 nuclei).
def ns8_all10():
    tab, tot, ok = _comp_bars(EPI_MAL + EPI_NORM, 79, 56, "NS8h", "epithelial_composition_all_ten_states",
                              "NS8 all-ten composition")
    assert (int(tot["Normal"]), int(tot["Tumour"])) == (100656, 199938)
    return ok


def nf5c():
    """gained and lost counts, 79 x 50 to sit beside NF5a"""
    import csv, collections
    CONS = f"{ROOT}/analysis/_shared/outputs/SupplementaryTable_S_DAR_cCRE_annotation.csv"
    cnt = collections.Counter()
    for r in csv.DictReader(open(need(CONS))):
        if r.get("layer") == "Layer4b":
            cnt[(r["group"], r["direction"])] += 1
    rows = [("Luminal", 1832, 5101), ("Normal_Myoepithelial", 2531, 7580),
            ("Normal_Epithelium_Mixed", 4, 0), ("Basal_Myoepithelial", 0, 0)]
    for st, g, l in rows:
        assert (cnt[(st, "gained in tumour")], cnt[(st, "lost in tumour")]) == (g, l), st
    fig = canvas(79, 50)
    ax = axmm(fig, 32, 10, 43, 36)
    y = np.arange(4)[::-1]
    gc, lc = "#8A1B2E", "#2C5F8A"
    for yi, (st, g, l) in zip(y, rows):
        ax.barh(yi, g, height=0.6, color=gc, lw=0)
        ax.barh(yi, -l, height=0.6, color=lc, lw=0)
        ax.text(g + 250, yi, f"{g:,}", fontsize=AX, va="center", ha="left", color=gc)
        ax.text(-l - 250, yi, f"{l:,}", fontsize=AX, va="center", ha="right", color=lc)
    ax.axvline(0, color=P.INK, lw=0.5)
    ax.set_yticks(y); ax.set_yticklabels([nice(r[0]) for r in rows], fontsize=AX)
    ax.set_xlim(-11000, 5200); ax.set_xticks([-10000, -5000, 0, 5000])
    ax.set_xticklabels(["10,000", "5,000", "0", "5,000"])
    ax.set_ylim(-0.6, 3.6)
    frame(ax, "regions lost  |  gained in tumour")
    return save(fig, "NF5c", "gained_lost_counts", "NF5c gained and lost")


# =================================================================================================
# NF5f (replaces old 4f + the separate copy-clean panel): the headline and its two controls on ONE
# fold axis. Rows: the three variant sets in the 1,832 regions Luminal cells gain in tumour, and the
# same three in the 5,101 regions they lose. Filled circle, the primary screen (Benjamini-Hochberg q
# across all 528 tests); open diamond, the copy-clean rerun (nominal permutation p). 162 x 62 mm.
# =================================================================================================
def nf5f():
    scr = pd.read_csv(need(f"{L5O}/l5_measured_breadth_screen.csv"))
    cc = json.load(open(need(f"{FIG}/FigureS7/_cache/copyclean.json")))["rows"]
    sets = [("Layer4b | Luminal | gained in tumour", "Luminal | gained in tumour", "gained in tumour",
             "1,832 regions; copy-clean 1,550", P.SUBTYPE["Luminal"]),
            ("Layer4b | Luminal | lost in tumour", "Luminal | lost in tumour", "lost in tumour (control)",
             "5,101 regions; copy-clean 4,925", P.GRAY)]
    traits = [("fachal_ERpos", "ER-positive"), ("fachal_strong", "strong-signal"),
              ("fachal_overall", "all credible")]
    rows = []
    for s_scr, s_cc, grp, sub, col in sets:
        for tr, lab in traits:
            r = scr[(scr.set == s_scr) & (scr.trait == tr)].iloc[0]
            c = cc[f"{s_cc}||{tr}||copy-clean"]
            rows.append(dict(grp=grp, sub=sub, col=col, lab=lab, fo=float(r.fold_measured),
                             o=int(r.observed), e=float(r.exp_measured), q=float(r.padj_measured),
                             cfo=float(c["fold"]), co=int(c["obs"]), ce=float(c["exp"]), cp=float(c["p"])))
    want = {("gained in tumour", "ER-positive"): (6, 0.563, 10.65, 0.0117, 3, 6.68, 0.0106),
            ("gained in tumour", "strong-signal"): (12, 2.471, 4.856, 0.0066, 9, 4.45, 0.0003),
            ("gained in tumour", "all credible"): (14, 5.809, 2.41, 0.0779, 11, 2.27, 0.01)}
    for r in rows:
        k = (r["grp"], r["lab"])
        if k in want:
            assert (r["o"], round(r["e"], 3), round(r["fo"], 3), round(r["q"], 4), r["co"],
                    round(r["cfo"], 2), round(r["cp"], 4)) == want[k], (k, r)
    fig = canvas(162, 62)
    ax = axmm(fig, 40, 12, 52, 44)
    ys = [7.0, 6.0, 5.0, 3.0, 2.0, 1.0]
    for yi, r in zip(ys, rows):
        ax.plot([r["fo"], r["cfo"]], [yi, yi], color=P.BORDER, lw=1.0, zorder=1)
        ax.scatter([r["fo"]], [yi], s=20, color=r["col"], lw=0, zorder=4)
        ax.scatter([r["cfo"]], [yi], s=20, marker="D", facecolor="white", ec=r["col"], lw=0.8, zorder=3)
        for x, txt in ((96.0, f"{r['o']} / {r['e']:.2f}"), (112.0, f"{r['q']:.2g}"),
                       (127.0, f"{r['co']} / {r['ce']:.2f}"), (143.0, f"{r['cp']:.2g}")):
            fig.text(x / 162, (12 + 44 * (yi - 0.4) / 7.6) / 62, txt, fontsize=AX, va="center",
                     ha="left", color=P.INK)
    ax.axvline(1, color=P.GRAYLT, lw=0.6, ls=(0, (2.4, 1.8)), zorder=0)
    ax.set_xlim(0, 12); ax.set_xticks([0, 1, 5, 10]); ax.set_ylim(0.4, 8.0)
    ax.set_yticks(ys); ax.set_yticklabels([r["lab"] for r in rows], fontsize=AX)
    ax.tick_params(axis="y", length=0)
    frame(ax, "fold enrichment, observed / breadth-matched expected")
    for ygrp, r in ((7.55, rows[0]), (3.55, rows[3])):
        ax.text(-0.02, (ygrp - 0.4) / 7.6, f"{r['grp']}", transform=ax.transAxes, fontsize=AX,
                fontweight="bold", color=r["col"], ha="right", va="bottom")
    # column heads
    y_head = (12 + 44 + 1.8) / 62
    fig.text(96.0 / 162, y_head, "primary screen", fontsize=AX, fontweight="bold", color=P.NAVY)
    fig.text(96.0 / 162, y_head - 3.0 / 62, "obs / exp", fontsize=AX, color=P.GRAY)
    fig.text(112.0 / 162, y_head - 3.0 / 62, "BH q", fontsize=AX, color=P.GRAY)
    fig.text(127.0 / 162, y_head, "copy-clean rerun", fontsize=AX, fontweight="bold", color=P.NAVY)
    fig.text(127.0 / 162, y_head - 3.0 / 62, "obs / exp", fontsize=AX, color=P.GRAY)
    fig.text(143.0 / 162, y_head - 3.0 / 62, "nominal p", fontsize=AX, color=P.GRAY)
    # marker key
    k = axmm(fig, 2, 1.0, 96, 4.0); k.axis("off"); k.set_xlim(0, 96); k.set_ylim(0, 4)
    k.scatter([2], [2], s=20, color=P.NAVY, lw=0)
    k.text(4, 2, "primary screen, Benjamini-Hochberg q across 528 tests", fontsize=AX, va="center")
    k.scatter([2], [-2.5], s=0)
    fig.text(100 / 162, 3.0 / 62, "", fontsize=AX)
    k2 = axmm(fig, 96, 1.0, 60, 4.0); k2.axis("off"); k2.set_xlim(0, 60); k2.set_ylim(0, 4)
    k2.scatter([2], [2], s=20, marker="D", facecolor="white", ec=P.NAVY, lw=0.8)
    k2.text(4, 2, "copy-clean rerun, nominal p", fontsize=AX, va="center")
    for r in rows:
        print(f"      {r['grp']:24s} {r['lab']:13s} {r['fo']:.2f}x ({r['o']}/{r['e']:.2f}, q {r['q']:.2g})"
              f"  copy-clean {r['cfo']:.2f}x ({r['co']}/{r['ce']:.2f}, p {r['cp']:.2g})")
    return save(fig, "NF5f", "risk_and_copy_clean", "NF5f risk and copy-clean")


PANELS = {f.__name__: f for f in (nf5a, ns8_all10, nf5c, nf5f)}


# =================================================================================================
# GRID MODE for the first-round plots: a 170 mm canvas becomes 162, an 85 mm canvas 79, and every
# x position and width scales with it. Type does not scale: fonts stay at 7 and 8 pt.
# =================================================================================================
_orig_canvas = B.canvas


def _gcanvas(w, h):
    nw = 162.0 if abs(w - 170) < 0.01 else (79.0 if abs(w - 85) < 0.01 else w)
    fig = _orig_canvas(nw, h)
    fig._k = nw / w
    return fig


def _gaxmm(fig, x, y, w, h):
    k = getattr(fig, "_k", 1.0)
    W, H = fig._mm
    return fig.add_axes([x * k / W, y / H, w * k / W, h / H])


def grid(f):
    def run():
        B.canvas, B.axmm = _gcanvas, _gaxmm
        try:
            return f()
        finally:
            B.canvas, B.axmm = _orig_canvas, B.__dict__["axmm"] if False else _orig_axmm
    run.__name__ = f.__name__ + "_grid"
    return run


_orig_axmm = B.axmm


# NF1a at 162 x 24: the same boxes, one row each for discovery and held-out.
def nf1a():
    W, H = 162, 24
    fig = canvas(W, H)
    ax = axmm(fig, 0, 0, W, H); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

    def box(x, y, w, h, fc, ec):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.0",
                                    fc=fc, ec=ec, lw=0.6))
    box(1.0, 7.0, 23.5, 10, "white", P.NAVY)
    ax.text(12.75, 12.0, "seven published\nsingle-nucleus\nATAC cohorts", fontsize=AX, ha="center",
            va="center", color=P.INK, linespacing=1.1)
    box(30, 11.4, 68, 11.0, P.BG, P.BORDER)
    ax.text(31.6, 20.8, "discovery, six cohorts", fontsize=AX, fontweight="bold", color=P.NAVY, va="center")
    names = [("Kumegawa 2022", "Kumegawa_2022"), ("Fang 2024", "Fang_2024"), ("Regner 2025", "Regner_2025"),
             ("Bhat-Nakshatri 2024", "BhatNakshatri_2024"), ("HTAN WUSTL", "HTAN_WUSTL"),
             ("ENCODE Zhang 2021", "ENCODE_Zhang")]
    for i, (n, kk) in enumerate(names):
        cx, cy = 32.0 + (i % 2) * 33.0, 18.2 - (i // 2) * 2.5
        ax.add_patch(Rectangle((cx - 0.55, cy - 0.55), 1.1, 1.1, fc=P.DATASET[kk], lw=0))
        ax.text(cx + 1.2, cy, n, fontsize=AX, va="center", color=P.INK)
    box(103, 11.4, 57.5, 11.0, "white", P.NAVY)
    ax.text(131.75, 16.9, "87 samples   511,503 nuclei\n23 chromatin-defined states\n627,812 consensus regions",
            fontsize=AX, ha="center", va="center", color=P.INK, linespacing=1.2)
    box(30, 1.0, 68, 9.0, P.BG, P.BORDER)
    ax.text(31.6, 7.6, "held out, one cohort", fontsize=AX, fontweight="bold", color=P.GRAY, va="center")
    ax.add_patch(Rectangle((31.45, 3.45), 1.1, 1.1, fc=P.DATASET["Sundaram_TCGA"], lw=0))
    ax.text(33.2, 4.0, "Sundaram et al. 2024 (TCGA)", fontsize=AX, va="center", color=P.INK)
    box(103, 1.0, 57.5, 9.0, "white", P.GRAY)
    ax.text(131.75, 5.5, "16 libraries   15 donors   tumour only\nscored on the fixed discovery regions",
            fontsize=AX, ha="center", va="center", color=P.INK, linespacing=1.2)
    for (x0, y0), (x1, y1) in (((24.5, 14.0), (30, 16.9)), ((24.5, 10.0), (30, 5.5)),
                               ((98, 16.9), (103, 16.9)), ((98, 5.5), (103, 5.5)),
                               ((131.75, 11.3), (131.75, 10.1))):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", lw=0.6, color=P.NAVY if x1 != x0 else P.GRAY,
                                    mutation_scale=6))
    return save(fig, "NF1a", "cohort_design", "NF1a v2 cohort design")


# NF2d as a compact full-width strip: one bar of the 72 patterns, split three ways. 162 x 20.
def nf2d():
    rows = [("runner-up within ten-fold, different gene", 35, P.RED, "white"),
            ("runner-up within ten-fold, same gene", 31, P.GRAYLT, P.INK),
            ("clear best match", 6, P.NAVY, "white")]
    assert sum(r[1] for r in rows) == 72
    B.nf2d.__wrapped__ if False else None
    fig = canvas(162, 20)
    ax = axmm(fig, 2, 9.0, 158, 5.0)
    left = 0
    for lab, n, col, tc in rows:
        ax.barh(0, n, left=left, height=1.0, color=col, lw=0.4, ec="white")
        ax.text(left + n / 2, 0, f"{n}", fontsize=AX, ha="center", va="center", color=tc, fontweight="bold")
        left += n
    ax.set_xlim(0, 72); ax.set_ylim(-0.5, 0.5); ax.axis("off")
    x = 2.0
    for lab, n, col, tc in rows:
        fig.patches.append(Rectangle((x / 162, 3.4 / 20), 1.4 / 162, 1.4 / 20, transform=fig.transFigure,
                                     fc=col, lw=0))
        fig.text((x + 2.0) / 162, 4.1 / 20, lab, fontsize=AX, va="center", color=P.INK)
        x += 2.0 + len(lab) * 1.42 + 6.0
    fig.text(2 / 162, 16.6 / 20, "the 72 profile-head patterns of the Luminal model with two scored "
             "TOMTOM matches", fontsize=AX, color=P.GRAY, va="center")
    return save(fig, "NF2d", "motif_name_degeneracy_strip", "NF2d v2 strip")


# NF3a as a compact full-width strip. 162 x 17.
def nf3a():
    fig = canvas(162, 17)
    ax = axmm(fig, 0, 0, 162, 17); ax.set_xlim(0, 162); ax.set_ylim(0, 17); ax.axis("off")
    for k, (g, nlib, ndon) in enumerate((("Luminal", 5, 5), ("HER2", 6, 5), ("Basal", 5, 5))):
        x = 1.0 + k * 35.0
        ax.text(x, 13.0, g, fontsize=AX, va="center", color=P.SUBTYPE[g], fontweight="bold")
        for i in range(nlib):
            ax.add_patch(Rectangle((x + 11.5 + i * 3.3, 11.7), 2.6, 2.6, fc=P.SUBTYPE[g], lw=0))
        if g == "HER2":
            xa, xb = x + 11.5 + 4 * 3.3 + 1.3, x + 11.5 + 5 * 3.3 + 1.3
            ax.plot([xa, xa, xb, xb], [11.3, 10.7, 10.7, 11.3], color=P.INK, lw=0.5)
        ax.text(x, 7.4, f"{nlib} libraries, {ndon} donors", fontsize=AX, va="center", color=P.INK)
    for yy, line in ((13.6, "50,514 nuclei, the source study's cells"), (10.8, "after doublet removal"),
                     (6.8, "627,812 discovery regions, fixed"), (4.0, "before any held-out statistic")):
        ax.text(110, yy, line, fontsize=AX, va="center", color=P.INK)
    return save(fig, "NF3a", "heldout_design_strip", "NF3a v2 strip")


# ---- new Figure 7 (sequence grammar and checks): replots of old 5d/5e views at their final sizes --
def _f5():
    sys.path.insert(0, f"{FIG}/Figure5")
    import build_F5_grammar as F5
    return F5


def nf7spacing():
    F5 = _f5()
    t = pd.read_csv(need(f"{F5.G}/g6_syntax_pairs.csv"))
    sg = t[t.q_strat < 0.05]
    assert (len(sg), len(t)) == (223, 484) and sg.strat_bin.median() == 30
    fig = canvas(79, 62)
    ax = axmm(fig, 13, 10, 62, 49)
    cnt = sg.strat_bin.value_counts().reindex(range(20, 200, 10)).fillna(0)
    ax.bar(cnt.index, cnt.values, width=8, color=P.RED, zorder=3)
    frame(ax, "separation of the excess (bp)", "motif pairs")
    ax.set_xticks([20, 50, 100, 150])
    ax.text(0.96, 0.95, f"{len(sg)} of {len(t)} pairs\nconstrain spacing", transform=ax.transAxes,
            fontsize=AX, ha="right", va="top", color=P.INK)
    return save(fig, "NF6d", "spacing_excess", "NF6d spacing excess")


def nf7examples():
    F5 = _f5()
    h = pd.read_csv(need(f"{F5.G}/g6_syntax_hists.csv"))
    cur = pd.read_csv(need(f"{F5.G}/g4_motifs_named.csv")).set_index("motif").motif_name
    dup = set(cur[cur.duplicated(keep=False)])
    disp = lambda mo: f"{cur[int(mo)]} m{int(mo)}" if cur[int(mo)] in dup else cur[int(mo)]
    pick = [("DC", "ETS family", "RUNX family"), ("Treg", "RUNX family", "AP-1 family"),
            ("Basal_Myoepithelial", "TEAD family", "forkhead or SOX")]   # stored labels select rows
    edges = np.arange(0, 470, 10); mid = edges[:-1] + 5; show = mid <= 200
    fig = canvas(162, 38)
    for i, (ct, na, nb) in enumerate(pick):
        r = h[(h.cell_type == ct) & (((h.name_a == na) & (h.name_b == nb)) | ((h.name_a == nb) & (h.name_b == na)))]
        assert len(r) == 1, (ct, na, nb)
        r = r.iloc[0]
        ob, mu, sd = F5._hist(r, "obs"), F5._hist(r, "strat"), F5._hist(r, "strat_sd")
        a3 = axmm(fig, 10 + i * 51.5, 9.5, 42, 22)
        a3.fill_between(mid[show], (mu - sd)[show], (mu + sd)[show], color=P.BORDER, lw=0, zorder=2)
        a3.plot(mid[show], mu[show], color=P.GRAY, lw=0.6, zorder=3)
        a3.plot(mid[show], ob[show], color=P.RED, lw=0.8, zorder=4)
        a3.set_xlim(0, 200)
        frame(a3, "separation (bp)", "regions" if i == 0 else None)
        ida, idb = (r.motif_a, r.motif_b) if r.name_a == na else (r.motif_b, r.motif_a)
        a3.text(0.0, 1.05, f"{disp(ida)} + {disp(idb)}", transform=a3.transAxes, fontsize=AX,
                ha="left", va="bottom", color=P.INK)
        a3.text(0.98, 0.95, nice(ct), transform=a3.transAxes, fontsize=AX, ha="right", va="top",
                color=F5.CCOL[F5.COMPART[ct]])
    return save(fig, "NF6d2", "spacing_examples_strip", "NF6d2 examples strip")


def nf7coverage():
    F5 = _f5()
    m, s = F5.lexicon()
    k = set(s[s.keep].motif)
    d = pd.read_csv(need(f"{F5.G}/g5_seqlets.csv.gz"))
    d = d[d.sign == "pos_patterns"].merge(m[["key", "motif"]], on="key")
    d = d[d.motif.isin(k)]
    cts = sorted(d.cell_type.unique(), key=lambda c: (list(F5.CCOL).index(F5.COMPART[c]), c))
    cov = (d.groupby("cell_type").example_idx.nunique() / 30000).reindex(cts)
    assert len(cts) == 22 and round(float(cov.median()), 2) == 0.47
    fig = canvas(79, 62)
    ax = axmm(fig, 30.5, 9, 40.5, 51)
    y = np.arange(len(cts))
    ax.barh(y, cov.to_numpy(), color=[F5.CCOL[F5.COMPART[c]] for c in cts], height=0.72, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([nice(c) for c in cts], fontsize=AX)
    ax.invert_yaxis(); ax.set_xlim(0, 0.62); ax.set_xticks([0, 0.2, 0.4, 0.6])
    frame(ax, "share of 30,000 interpreted regions")
    ax.tick_params(axis="y", length=0)
    ax.axvline(float(cov.median()), color=P.INK, lw=0.4, ls=(0, (3, 2)), zorder=4)
    ax.text(float(cov.median()) + 0.012, float(np.argmin(cov.to_numpy())), f"median {cov.median():.2f}",
            fontsize=AX, color=P.INK, va="center")
    return save(fig, "NF6e", "cistrome_coverage", "NF6e cistrome coverage")


GRID = [B.nf1d, B.nf3b, B.nf3c, B.nf6a, B.nf9a, B.ns_ldsc_full, B.nf9b, B.nf9c, B.nf9d]
PANELS.update({f.__name__: f for f in (nf1a, nf2d, nf3a, nf7spacing, nf7examples, nf7coverage)})
PANELS.update({g.__name__ + "_grid": grid(g) for g in GRID})


def nf9b():
    sys.path.insert(0, f"{FIG}/Figure7")
    import csv as _csv
    import build_F7_risk_to_genes as F7
    rows = {(r["set"], r["trait"]): r for r in _csv.DictReader(open(need(f"{L5O}/l5_measured_breadth_screen.csv")))}
    data, agg = [], {"m": [0, 0.0], "c": [0, 0.0]}
    for k in F7.LUM_FG + F7.BAS_FG:
        lin = F7.LINEAGE[k]
        mt, ct = (("fachal_ERpos", "fachal_ERneg") if lin == "luminal" else ("fachal_ERneg", "fachal_ERpos"))
        m, c = rows[(k, mt)], rows[(k, ct)]
        mo, me, co, ce = int(m["observed"]), float(m["exp_measured"]), int(c["observed"]), float(c["exp_measured"])
        agg["m"][0] += mo; agg["m"][1] += me; agg["c"][0] += co; agg["c"][1] += ce
        data.append((k, lin, mo, me, co, ce))
    fm, fc = agg["m"][0] / agg["m"][1], agg["c"][0] / agg["c"][1]
    assert len(data) == 12 and abs(fm / fc - 2.0798) < 0.002 and (agg["m"][0], agg["c"][0]) == (64, 24)

    def lab(k):
        layer, grp, _ = [x.strip() for x in k.split("|")]
        return {"Layer1a": f"{nice(grp)}, subtype opened", "Layer1b": f"{nice(grp)}, state opened",
                "Layer4b": f"{nice(grp)}, gained in tumour"}[layer]
    fig = canvas(79, 68)
    ax = axmm(fig, 46, 9, 30, 50)
    n = len(data); y = np.arange(n + 1)[::-1]
    for yi, (k, lin, mo, me, co, ce) in zip(y[:n], data):
        col = P.SUBTYPE["Luminal"] if lin == "luminal" else P.SUBTYPE["Basal"]
        ax.plot([co / ce, mo / me], [yi, yi], color=P.BORDER, lw=0.9, zorder=1)
        ax.scatter([co / ce], [yi], s=11, facecolor="white", ec=col, lw=0.6, zorder=3)
        ax.scatter([mo / me], [yi], s=13, color=col, lw=0, zorder=4)
    ax.plot([fc, fm], [y[n], y[n]], color=P.BORDER, lw=0.9, zorder=1)
    ax.scatter([fc], [y[n]], s=13, facecolor="white", ec=P.NAVY, lw=0.7, zorder=3)
    ax.scatter([fm], [y[n]], s=15, color=P.NAVY, lw=0, zorder=4)
    ax.axhline(y[n] + 0.5, color=P.BORDER, lw=0.6)
    ax.axvline(1, color=P.GRAYLT, lw=0.6, ls=(0, (2.4, 1.8)), zorder=0)
    ax.set_yticks(y); ax.set_yticklabels([lab(d[0]) for d in data] + ["all 12, aggregate"], fontsize=AX)
    ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.set_xlim(0, 11.5); ax.set_xticks([0, 1, 5, 10]); ax.set_ylim(-0.6, n + 0.6)
    ax.tick_params(axis="y", length=0)
    frame(ax, "observed / expected")
    k = axmm(fig, 2, 62.5, 75, 4.5); k.axis("off"); k.set_xlim(0, 75); k.set_ylim(0, 4.5)
    k.scatter([1.5], [3.4], s=13, color=P.NAVY, lw=0); k.text(3.0, 3.4, "matched to lineage", fontsize=AX, va="center")
    k.scatter([30.5], [3.4], s=11, facecolor="white", ec=P.NAVY, lw=0.6); k.text(32.0, 3.4, "crossed", fontsize=AX, va="center")
    k.text(0.5, 0.6, f"aggregate {fm:.2f}x against {fc:.2f}x, ratio {fm / fc:.2f}, exact p = 0.0012",
           fontsize=AX, va="center", color=P.NAVY)
    return save(fig, "NF9b", "lineage_matched_pairs", "NF9b v2 matched and crossed")


def nf9d():
    loci = [("strong-signal credible variant", 127), ("variant in an accessible region", 113),
            ("at least one nominated gene", 41)]
    genes = [("distinct nominated genes", 77), ("with support on a Table SM34 axis", 41)]
    fig = canvas(79, 46)
    for kk, (rows_, unit, y0, h) in enumerate(((loci, "risk loci (LD blocks)", 25, 13.5),
                                               (genes, "genes", 6.5, 9.0))):
        ax = axmm(fig, 44, y0, 29, h)
        y = np.arange(len(rows_))[::-1]
        for yi, (lab, nn) in zip(y, rows_):
            ax.barh(yi, nn, height=0.62, color=P.NAVY if kk == 0 else P.GRAY, lw=0)
            ax.text(nn + 3, yi, f"{nn}", fontsize=AX, va="center", color=P.INK)
        ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows_], fontsize=AX)
        ax.set_xlim(0, 150); ax.set_xticks([0, 50, 100]); ax.set_ylim(-0.6, len(rows_) - 0.4)
        ax.tick_params(axis="y", length=0)
        frame(ax)
        fig.text(2 / 79, (y0 + h + 1.4) / 46, unit, fontsize=AX, va="bottom", color=P.GRAY)
    return save(fig, "NF9d", "locus_gene_counts", "NF9d v2 counts")

PANELS.update({"nf9b_v2": nf9b, "nf9d_v2": nf9d})


def nf9c():
    """held-out ER test as horizontal strips: classes on rows, main set above sensitivity set. 79 x 64"""
    t3 = pd.read_csv(need(f"{HOLD}/stepC2/stepC2_test3.csv")).set_index("set")
    assert round(t3.loc["authors_gate", "p_mann_whitney"], 2) == 0.21
    assert round(t3.loc["first_pass_gate", "p_mann_whitney"], 2) == 0.38
    sets = (("authors_gate", "stepC2_test3_elements_authors_gate.csv", "main set"),
            ("first_pass_gate", "stepC2_test3_elements_first_pass_gate.csv", "sensitivity set"))
    XL = float(np.ceil(max(pd.read_csv(f"{HOLD}/stepC2/{f}").log2_luminal_over_basal.abs().max() for _, f, _ in sets)))
    fig = canvas(79, 64)
    rng = np.random.default_rng(1)
    for k, (st, f, title) in enumerate(sets):
        e = pd.read_csv(need(f"{HOLD}/stepC2/{f}"))
        ax = axmm(fig, 27, 37 - k * 25.5, 48, 18)
        for yi, (cls, col, lab) in enumerate((("ERneg_only", P.SUBTYPE["Basal"], "ER-negative only"),
                                              ("ERpos_only", P.SUBTYPE["Luminal"], "ER-positive only"))):
            v = e[e["class"] == cls].log2_luminal_over_basal.to_numpy()
            assert len(v) == int(t3.loc[st, cls])
            ax.scatter(v, yi + rng.uniform(-0.25, 0.25, len(v)), s=2.0, color=col, alpha=0.55, lw=0)
            med = float(np.median(v))
            assert abs(med - t3.loc[st, f"median_{cls.split('_')[0]}"]) < 1e-6
            ax.plot([med, med], [yi - 0.34, yi + 0.34], color=P.INK, lw=1.0, zorder=4)
        ax.axvline(0, color=P.GRAYLT, lw=0.5, zorder=0)
        ax.set_yticks([0, 1])
        ax.set_yticklabels([f"ER-negative only ({int(t3.loc[st, 'ERneg_only'])})",
                            f"ER-positive only ({int(t3.loc[st, 'ERpos_only'])})"], fontsize=AX)
        ax.set_ylim(-0.6, 1.6); ax.set_xlim(-XL, XL)
        ax.tick_params(axis="y", length=0)
        frame(ax, "log2 luminal / basal donors" if k else None)
        ax.text(0.0, 1.04, f"{title}, one-sided p = {t3.loc[st, 'p_mann_whitney']:.2f}",
                transform=ax.transAxes, fontsize=AX, ha="left", va="bottom", color=P.NAVY)
    return save(fig, "NF9c", "heldout_er_test_strips", "NF9c v2 strips")

PANELS.update({"nf9c_v2": nf9c})

if __name__ == "__main__":
    want = sys.argv[1:] or list(PANELS)
    for w in want:
        print(f"\n== {w}")
        PANELS[w]()
