#!/usr/bin/env python3
"""Builds panels of Figure S1 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, re, sys, collections
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import scarlet_palette as P
import printsize as PS

mpl.rcParams.update(PS.RC)
# Arial and Helvetica have no U+2074 or U+2075, so literal "10⁴" renders as a tofu box while
# "10³" survives (it is in Latin-1). Use mathtext, and keep it in the same sans face.
mpl.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "sans",
                     "mathtext.it": "sans:italic", "mathtext.default": "regular"})
# 27 Nov 2026, final production: S1_OUT and the *_W_MM / *_AH_MM settings replot panels for the
# supplementary composites; with none set, the build is the one it always was.
OUT = os.environ.get("S1_OUT", os.path.dirname(os.path.abspath(__file__)) + "/panels")
FS = {"axis text": 7.0, "axis label": 8.0, "facet name": 7.5, "key": 7.0, "value": 7.0}

COHORTS = ["HTAN_WUSTL", "Regner_2025", "BhatNakshatri_2024", "Fang_2024", "ENCODE_Zhang",
           "Kumegawa_2022"]
NICE = {"HTAN_WUSTL": "HTAN WUSTL", "Regner_2025": "Regner 2025",
        "BhatNakshatri_2024": "Bhat-Nakshatri 2024", "Fang_2024": "Fang 2024",
        "ENCODE_Zhang": "ENCODE Zhang", "Kumegawa_2022": "Kumegawa 2022"}


def cohort_of(cell):
    p = cell.split("#")[0]
    if p.startswith("Regner_"): return "Regner_2025"
    if p.startswith(("I_HT", "T_HT")): return "HTAN_WUSTL"
    if p.startswith("ENCODE_"): return "ENCODE_Zhang"
    if re.match(r"^(NT|PT|RT)_rep", p): return "Fang_2024"
    if p.startswith("Pool"): return "BhatNakshatri_2024"
    if re.match(r"^P\d", p): return "Kumegawa_2022"
    return "Unknown"


def frame(ax, xlab=None, ylab=None):
    ax.tick_params(labelsize=FS["axis text"], length=2, width=0.5)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_linewidth(0.5); ax.spines[s].set_color("#555555")
    if xlab: ax.set_xlabel(xlab, fontsize=FS["axis label"], labelpad=2)
    if ylab: ax.set_ylabel(ylab, fontsize=FS["axis label"], labelpad=2)


# ============================ a : per-nucleus QC, 170 mm ========================================
def panel_a():
    qc = {r["cell"]: (float(r["nFrags"]), float(r["TSS"]))
          for r in csv.DictReader(open(f"{ROOT}/analysis/_shared/outputs/atlas_percell_nfrags_tss.csv"))}
    lab = {a["cell"]: a["celltype_v3"]
           for a in csv.DictReader(open(f"{ROOT}/build/annotation_rna/outputs/cell_annotations.csv"))}
    d = collections.defaultdict(lambda: {"k": [], "n_drop": 0})
    for c, (nf, ts) in qc.items():
        L = lab.get(c)
        if L is None: continue
        if L == "Low_Quality_Doublet": d[cohort_of(c)]["n_drop"] += 1
        else: d[cohort_of(c)]["k"].append((np.log10(nf), ts))
    tot_k = sum(len(v["k"]) for v in d.values()); tot_d = sum(v["n_drop"] for v in d.values())
    print(f"  a: {tot_k:,} kept, {tot_d:,} Low_Quality_Doublet removed, sum {tot_k+tot_d:,}")

    # STAYS AT 170 mm. Rebuilding it natively at 85 was tried on 26 September and does not work:
    # 3 x 2 gives 18 mm facets, too narrow for the 10^3 / 10^4 / 10^5 tick labels, and 2 x 3 fits
    # but turns the panel into a 85 x 127 mm portrait strip whose count sublines overrun the facet
    # width. Placed at half width in the composite its 7 pt type renders near 3.9 pt, which is the
    # open issue; printsize.py audits the panel as built and cannot see the rescale.
    W = PS.FULL
    probe = plt.figure(figsize=(W, 3.0), dpi=300); h_t = PS.text_in(probe, "Ag", FS["facet name"])[1]
    w_y = PS.widest(probe, ["30"], FS["axis text"]); plt.close(probe)
    PAD, NC, NR = PS.mm(0.6), 3, 2
    GX, GY = PS.mm(9.0), PS.mm(11.0)
    left = PAD + PS.mm(13.0)
    fw = (W - left - PAD - (NC - 1) * GX) / NC
    fh = fw * 0.78
    HEAD = 2 * h_t + PS.mm(1.4)
    H = PAD + PS.mm(13.0) + NR * fh + (NR - 1) * GY + NR * HEAD - HEAD + PAD + HEAD
    fig = plt.figure(figsize=(W, H), dpi=300)
    for i, co in enumerate(COHORTS):
        r, c = divmod(i, NC)
        x0 = left + c * (fw + GX)
        y0 = H - PAD - HEAD - fh - r * (fh + GY + HEAD)
        ax = fig.add_axes([x0 / W, y0 / H, fw / W, fh / H])
        A = np.array(d[co]["k"])
        ax.hexbin(A[:, 0], A[:, 1], gridsize=46, bins="log", cmap="Greys", linewidths=0,
                  mincnt=1, extent=(2.7, 5.3, 0, 32), rasterized=True)
        # the floor this cohort actually sits on, which is its source paper's gate or ours
        fx, fy = A[:, 0].min(), A[:, 1].min()
        ax.axvline(fx, color=P.DATASET[co], lw=0.7, ls=(0, (2.5, 1.5)))
        ax.axhline(fy, color=P.DATASET[co], lw=0.7, ls=(0, (2.5, 1.5)))
        ax.text(fx + 0.06, 30.6, f"{10**fx:,.0f}", fontsize=FS["value"], color=P.DATASET[co],
                va="top", ha="left")
        ax.text(5.22, fy + 0.9, f"TSS {fy:.0f}", fontsize=FS["value"], color=P.DATASET[co],
                va="bottom", ha="right")
        ax.set_xlim(2.7, 5.3); ax.set_ylim(0, 32)
        ax.set_xticks([3, 4, 5]); ax.set_xticklabels(["$10^3$", "$10^4$", "$10^5$"])
        ax.set_yticks([0, 10, 20, 30])
        frame(ax, "fragments per nucleus" if r == NR - 1 else None,
              "TSS enrichment" if c == 0 else None)
        if c: ax.set_yticklabels([])
        fig.text(x0 / W, (y0 + fh + PS.mm(1.4) + h_t) / H, NICE[co], fontsize=FS["facet name"],
                 fontweight="bold", color=P.DATASET[co], va="bottom")
        fig.text(x0 / W, (y0 + fh + PS.mm(1.4)) / H,
                 f"{len(A):,} kept, {d[co]['n_drop']:,} removed", fontsize=FS["key"],
                 color=P.GRAY, va="bottom")
    ok = PS.audit(fig, FS, "Figure S1a")
    PS.save(fig, f"{OUT}/a/S1a_percell_qc")
    print(f"  wrote S1a_percell_qc  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  floor {'OK' if ok else 'BREACHED'}")


# ============================ b : per-sample medians, 105 mm ====================================
def panel_b():
    rows = list(csv.DictReader(open(f"{ROOT}/analysis/_shared/outputs/atlas_qc_medians_by_sample.csv")))
    meta = {r["Sample"]: r["Dataset"] for r in
            csv.DictReader(open(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv"))}
    DSFIX = {"Regner2025": "Regner_2025", "ENCODE_2021": "ENCODE_Zhang"}
    pts = []
    for r in rows:
        co = DSFIX.get(meta.get(r["sample"], ""), meta.get(r["sample"], ""))
        if co not in P.DATASET: continue
        pts.append((np.log10(float(r["med_nFrags"])), float(r["med_TSS"]), int(r["n"]), co))
    print(f"  b: {len(pts)} of {len(rows)} samples placed")
    # 105 mm, not 85. At 85 this panel sat narrower than its slot beside a and left a band of white
    # at the right edge of the composite. The aspect drops from 0.80 to 0.68 at the same time, so
    # the panel gets wider without also getting taller: 85 x 83 mm becomes about 105 x 87 mm.
    W = PS.mm(float(os.environ.get("S1B_W_MM", 105.0)))
    PAD = PS.mm(0.6)
    probe = plt.figure(figsize=(W, 2.0), dpi=300)
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]; plt.close(probe)
    keyh = 3 * (h_k + PS.mm(1.0))
    left, bottom = PAD + PS.mm(9.5), PAD + PS.mm(11.0)
    aw = W - left - PAD
    ah = aw * 0.68
    H = bottom + ah + PS.mm(1.5) + keyh + PAD
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    for co in COHORTS:
        s = [p for p in pts if p[3] == co]
        if not s: continue
        ax.scatter([p[0] for p in s], [p[1] for p in s],
                   s=[6 + 26 * (p[2] / 15018) for p in s], c=P.DATASET[co], linewidths=0.3,
                   edgecolors="white", alpha=0.85, zorder=3)
    ax.set_xticks([3.5, 4, 4.5]); ax.set_xticklabels(["$10^{3.5}$", "$10^4$", "$10^{4.5}$"])
    frame(ax, "median fragments per nucleus", "median TSS enrichment")
    ax.grid(axis="both", color="#EDEFF2", lw=0.4, zorder=0)
    x, y = PAD, bottom + ah + PS.mm(1.5) + keyh - h_k
    for i, co in enumerate(COHORTS):
        cx, cy = divmod(i, 3)
        xx = PAD + cx * (aw + left - PAD) / 2
        yy = y - cy * (h_k + PS.mm(1.0))
        fig.patches.append(plt.Rectangle((xx / W, (yy + h_k * 0.26) / H), PS.mm(1.7) / W,
                                         (h_k * 0.48) / H, facecolor=P.DATASET[co],
                                         edgecolor="none", transform=fig.transFigure, figure=fig))
        fig.text((xx + PS.mm(2.7)) / W, (yy + h_k * 0.22) / H, NICE[co], fontsize=FS["key"],
                 color="#1F1F1F", va="baseline")
    ok = PS.audit(fig, FS, "Figure S1b")
    PS.save(fig, f"{OUT}/b/S1b_persample_qc")
    print(f"  wrote S1b_persample_qc  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  floor {'OK' if ok else 'BREACHED'}")


# ============================ d : mixing by compartment, 85 mm ==================================
def panel_d():
    # final labels, analysis set, Fig. 1e compartments (5 Nov 2026); the 4 Sept file
    # reintegration/outputs/measure_current_harmony_pairwise.csv used the old 15-label grouping
    rows = list(csv.DictReader(open(f"{ROOT}/analysis/_shared/outputs/integration_mixing_by_compartment_v3.csv")))
    CN = {"malignant": "Malignant epithelial", "normal_epi": "Normal epithelial",
          "immune": "Immune", "stromal": "Stromal"}
    DN = {"Regner2025": "Regner", "HTAN_WUSTL": "HTAN", "BhatNakshatri_2024": "Bhat-Nakshatri"}
    # 0.5 is perfect mixing and 1.0 complete segregation, so SORT ASCENDING = best mixed first
    items = sorted(((CN[r["compartment"]], float(r["same_frac"]),
                     f"{DN.get(r['d1'],r['d1'])} vs {DN.get(r['d2'],r['d2'])}", r["compartment"])
                    for r in rows), key=lambda x: x[1])
    print("  d: " + ", ".join(f"{a} {b:.3f}" for a, b, _, _ in items))
    W = PS.mm(float(os.environ.get("S1D_W_MM", PS.HALF_MM))); PAD = PS.mm(0.6)
    probe = plt.figure(figsize=(W, 2.0), dpi=300)
    w_lab = PS.widest(probe, [a for a, _, _, _ in items], FS["axis text"])
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]; plt.close(probe)
    left = PAD + w_lab + PS.mm(2.5)
    aw = W - left - PAD - PS.mm(6.0)
    ah = PS.mm(float(os.environ.get("S1D_AH_MM", 26.0))); bottom = PAD + PS.mm(8.0)
    H = bottom + ah + PS.mm(1.2) + 2 * (h_k + PS.mm(0.9)) + PAD
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    ys = list(range(len(items)))[::-1]
    for y, (nm, v, pair, key) in zip(ys, items):
        ax.barh(y, v - 0.5, left=0.5, height=0.55, color=P.COMPARTMENT[nm], alpha=0.9)
        ax.text(v + 0.006, y, f"{v:.3f}", fontsize=FS["value"], va="center",
                color=P.COMPARTMENT[nm])
        # inside the bar: drawn at y + 0.42 it sat on the white background and only its descenders showed
        ax.text(0.508, y, pair, fontsize=FS["key"], color="white", va="center", ha="left")
    ax.axvline(0.5, color=P.GRAY, lw=0.7)
    ax.set_yticks(ys); ax.set_yticklabels([a for a, _, _, _ in items], fontsize=FS["axis text"])
    ax.set_xlim(0.5, 1.0); ax.set_xticks([0.5, 0.75, 1.0])
    ax.tick_params(axis="y", length=0)
    frame(ax, "same-cohort fraction among 60 neighbours")
    y0 = bottom + ah + PS.mm(1.2) + (h_k + PS.mm(0.9))
    fig.text(PAD / W, y0 / H, "0.50 is perfect mixing, 1.00 is complete separation",
             fontsize=FS["key"], fontweight="bold", color="#1A2744", va="baseline")
    fig.text(PAD / W, (y0 - h_k - PS.mm(0.9)) / H, "balanced 50/50 sample, 4,000 nuclei per side",
             fontsize=FS["key"], color=P.GRAY, va="baseline")
    ok = PS.audit(fig, FS, "Figure S1d")
    PS.save(fig, f"{OUT}/d/S1d_compartment_mixing")
    print(f"  wrote S1d_compartment_mixing  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  floor {'OK' if ok else 'BREACHED'}")


# ============================ e : the peak set, 85 mm ===========================================
def panel_c():
    pk = collections.defaultdict(list)
    widths = []
    with open(f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv") as fh:
        for r in csv.DictReader(fh):
            s, e = int(r["start"]), int(r["end"])
            # ArchR peaks are GRanges, 1-based and inclusive, so the width is end - start + 1.
            # Taking the difference alone gives 500 and contradicts the canonical 501 bp.
            pk[r["seqnames"]].append((s + e) // 2); widths.append(e - s + 1)
    n_pk = sum(len(v) for v in pk.values())
    tss = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{ROOT}/build/annotation_rna/outputs/gene_tss.csv")):
        tss[r["chr"]].append(int(r["tss"]))
    dists = []
    for chrom, mids in pk.items():
        t = np.array(sorted(tss.get(chrom, [])))
        m = np.array(sorted(mids))
        if not len(t):
            dists.append(np.full(len(m), np.inf)); continue
        i = np.searchsorted(t, m)
        lo = t[np.clip(i - 1, 0, len(t) - 1)]; hi = t[np.clip(i, 0, len(t) - 1)]
        dists.append(np.minimum(np.abs(m - lo), np.abs(m - hi)))
    D = np.concatenate(dists)
    w = np.array(widths)
    BINS = [(0, 1_000, "≤ 1 kb\npromoter"), (1_000, 10_000, "1–10 kb"),
            (10_000, 100_000, "10–100 kb"), (100_000, np.inf, "> 100 kb")]
    frac = [np.mean((D >= a) & (D < b)) for a, b, _ in BINS]
    print(f"  c: {n_pk:,} peaks, widths {w.min()}-{w.max()} bp (median {int(np.median(w))}), "
          f"distal >1 kb = {1-frac[0]:.1%}")
    for (a, b, nm), f in zip(BINS, frac): print(f"       {nm.replace(chr(10),' '):16} {f:6.1%}")
    W = PS.mm(float(os.environ.get("S1C_W_MM", PS.HALF_MM))); PAD = PS.mm(0.6)
    probe = plt.figure(figsize=(W, 2.0), dpi=300)
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]; plt.close(probe)
    left, bottom = PAD + PS.mm(9.0), PAD + PS.mm(12.0)
    aw = W - left - PAD; ah = PS.mm(float(os.environ.get("S1C_AH_MM", 30.0)))
    H = bottom + ah + PS.mm(1.2) + 2 * (h_k + PS.mm(0.9)) + PAD
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    COL = ["#C8102E", "#E58A00", "#6A4C93", "#1F6FB2"]
    for i, (f, (a, b, nm)) in enumerate(zip(frac, BINS)):
        ax.bar(i, 100 * f, width=0.68, color=COL[i], alpha=0.9)
        ax.text(i, 100 * f + 1.2, f"{100*f:.1f}%", fontsize=FS["value"], ha="center",
                va="bottom", color=COL[i])
    ax.set_xticks(range(len(BINS)))
    ax.set_xticklabels([nm for _, _, nm in BINS], fontsize=FS["axis text"], linespacing=1.1)
    ax.set_ylim(0, max(frac) * 100 * 1.22)
    frame(ax, None, "peaks (%)")
    y0 = bottom + ah + PS.mm(1.2) + (h_k + PS.mm(0.9))
    fig.text(PAD / W, y0 / H, f"{n_pk:,} peaks, {int(np.median(w))} bp fixed width",
             fontsize=FS["key"], fontweight="bold", color="#1A2744", va="baseline")
    fig.text(PAD / W, (y0 - h_k - PS.mm(0.9)) / H,
             f"{100*(1-frac[0]):.1f}% lie more than 1 kb from any annotated TSS",
             fontsize=FS["key"], color=P.GRAY, va="baseline")
    ax.set_xlabel("distance to the nearest TSS", fontsize=FS["axis label"], labelpad=3)
    ok = PS.audit(fig, FS, "Figure S1c")
    PS.save(fig, f"{OUT}/c/S1c_peakset")
    print(f"  wrote S1c_peakset  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  floor {'OK' if ok else 'BREACHED'}")


PANELS = {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d}   # e is build_S1e_integration.py
want = [a for a in sys.argv[1:] if a in PANELS] or list(PANELS)
for k in want:
    print(f"\n--- panel {k} ---")
    PANELS[k]()
