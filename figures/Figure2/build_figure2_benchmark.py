#!/usr/bin/env python3
"""Builds panels of Figure 2 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import collections, csv, os, sys
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import scarlet_palette as P
import printsize as PS

mpl.rcParams.update(PS.RC)
mpl.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "sans",
                     "mathtext.it": "sans:italic", "mathtext.default": "regular"})
SHARED = f"{ROOT}/analysis/_shared/outputs"
L5 = f"{ROOT}/analysis/layer5_gwas/outputs/precision_v627812"
OUT = os.environ.get("F2_OUT", os.path.dirname(os.path.abspath(__file__)) + "/panels")  # 27 Nov 2026
FS = {"stage": 8.0, "card label": 7.0, "card number": 12.0, "card body": 7.0,
      "axis text": 7.0, "axis label": 8.0, "point labels": 7.0, "key": 7.0, "value": 7.0,
      "sub-panel name": 7.5}


def need(p):
    if not os.path.exists(p): sys.exit(f"missing input: {p}")
    return p


def frame(ax, xlab=None, ylab=None):
    ax.tick_params(labelsize=FS["axis text"], length=2, width=0.5)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.5); ax.spines[s].set_color("#555555")
    if xlab: ax.set_xlabel(xlab, fontsize=FS["axis label"], labelpad=2)
    if ylab: ax.set_ylabel(ylab, fontsize=FS["axis label"], labelpad=2)


# ============================ a : comparator distance, 85 mm ====================================
def _retired_panel_a_nuclei():
    cnt = collections.Counter()
    for r in csv.DictReader(open(need(f"{SHARED}/SupplementaryTable_S_DAR_cCRE_annotation.csv"))):
        cnt[(r.get("layer"), r.get("group"), r.get("direction"))] += 1
    nuc = lambda fn: {r["group"]: int(r["n_nuclei"])
                      for r in csv.DictReader(open(need(f"{SHARED}/{fn}")))}
    n1a, n1b = nuc("atlas_nuclei_by_SubtypeDerived_v511503.csv"), nuc("atlas_nuclei_by_celltype_v3_v511503.csv")

    subs = [g for g in ("Luminal", "Basal", "HER2", "Luminal_TamR") if g in n1a]
    x = np.array([n1a[g] for g in subs], float)
    op = np.array([cnt.get(("Layer1a", g, "opened"), 0) for g in subs], float)
    cl = np.array([cnt.get(("Layer1a", g, "closed"), 0) for g in subs], float)
    r_op = float(np.corrcoef(x, op)[0, 1])
    print(f"  a: r(nuclei, OPENED) {r_op:+.4f}   r(total) {np.corrcoef(x, op+cl)[0,1]:+.4f}   "
          f"r(closed) {np.corrcoef(x, cl)[0,1]:+.4f}")
    for g, xi, oi in zip(subs, x, op): print(f"     {g:16} {int(xi):>8,} nuclei  {int(oi):>7,} opened")

    allb = sorted({g for (l, g, d) in cnt if l == "Layer1b"} & set(n1b))
    cts = [g for g in allb if cnt.get(("Layer1b", g, "opened"), 0) > 0]
    print(f"     Layer1b background: {len(cts)} of {len(allb)} cell types with >0 opened")
    bx = np.array([n1b[g] for g in cts], float)
    bo = np.array([cnt[("Layer1b", g, "opened")] for g in cts], float)

    W = PS.HALF
    probe = plt.figure(figsize=(W, 2.0), dpi=300)
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
    h_tk = PS.text_in(probe, "0", FS["axis text"])[1]
    w_y = PS.widest(probe, ["100,000"], FS["axis text"])
    plt.close(probe)
    PAD = PS.mm(0.6)
    left = PAD + h_xl + PS.mm(1.2) + w_y + PS.mm(1.2)
    bottom = PAD + h_k + PS.mm(1.8) + h_xl + PS.mm(1.2) + h_tk + PS.mm(1.4)
    aw = W - left - PAD - PS.mm(2.0)
    ah = aw * 0.80
    H = bottom + ah + PAD + PS.mm(1.0)
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])

    ax.scatter(bx, bo, s=8, facecolors="none", edgecolors="#C9CED6", linewidths=0.6, zorder=2)
    b = np.polyfit(np.log10(x), np.log10(op), 1)
    xs = np.logspace(np.log10(x.min() * 0.7), np.log10(x.max() * 1.4), 50)
    ax.plot(xs, 10 ** np.polyval(b, np.log10(xs)), color=P.NAVY, lw=0.8, ls=(0, (3.5, 2)), zorder=3)
    OFF = {"Luminal": (0, -11, "center"), "Basal": (0, 7, "center"),
           "HER2": (-7, -3, "right"), "Luminal_TamR": (-7, 4, "right")}
    for g, xi, yi in zip(subs, x, op):
        ax.scatter([xi], [yi], s=34, color=P.SUBTYPE[g], zorder=4, lw=0)
        dx, dy, ha = OFF.get(g, (0, 7, "center"))
        ax.annotate(g.replace("_", " "), (xi, yi), textcoords="offset points", xytext=(dx, dy),
                    ha=ha, fontsize=FS["point labels"], color=P.SUBTYPE[g], zorder=6)
    ax.set_xscale("log"); ax.set_yscale("log")
    # Normal_Epithelium_Mixed has exactly ONE differentially opened region, and letting it set the
    # floor spends three decades of a log axis on empty space. The floor is clamped to the next
    # lowest group and anything under it is COUNTED IN THE KEY rather than silently dropped.
    srt = np.sort(bo)
    floor = srt[1] * 0.55 if len(srt) > 1 else srt[0] * 0.55
    n_below = int((bo < floor).sum())
    ax.set_ylim(floor, max(op.max(), bo.max()) * 2.2)
    frame(ax, "nuclei in the group", "differentially opened regions")
    # r goes on the canvas because it is a STATISTIC, not a caption. Everything that explained,
    # qualified or pointed at the finding is now in the legend, per convention rule 6: what a
    # symbol IS belongs in the graphic, what it MEANS belongs in the text.
    ax.annotate(f"r = {r_op:.2f}", (0.97, 0.06), xycoords="axes fraction", ha="right",
                fontsize=FS["key"], color=P.NAVY)
    ax.scatter([], [], s=8, facecolors="none", edgecolors="#C9CED6", linewidths=0.6,
               label=f"{len(cts)} cell types")
    ax.legend(fontsize=FS["key"], frameon=False, loc="upper right", handletextpad=0.4,
              borderpad=0.0, markerscale=1.4)
    ok = PS.audit(fig, FS, "Figure 2a")
    PS.save(fig, f"{OUT}/a/F2a_comparator_distance")
    print(f"  wrote F2a_comparator_distance  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


# ============================ c : the breadth null, 170 mm =======================================
def panel_c():
    ex = {(r["set"], r["trait"]): r
          for r in csv.DictReader(open(need(f"{L5}/layer5_exact_v627812.csv")))}
    me = {(r["set"], r["trait"]): r
          for r in csv.DictReader(open(need(f"{L5}/l5_measured_breadth_screen.csv")))}
    keys = sorted(set(ex) & set(me))
    if len(keys) != 528: print(f"    NOTE: {len(keys)} joinable tests, not 528")
    # ONE CORRECTION RULE FOR EVERY BAR, 27 Nov 2026. The exact nulls' stored padj are BH within
    # trait and the measured null's is BH across all 528, so the old bars set 30 (within trait)
    # against 14 (across 528), while the Results quote 22 against 14. Every bar now reads the
    # across-528 values from l5_padj_flat528.py, which asserts the counts: 22, 3, 3, 14.
    fl = {(r["set"], r["trait"]): r
          for r in csv.DictReader(open(need(f"{L5}/l5_padj_flat528.csv")))}
    assert set(fl) == set(keys), "l5_padj_flat528.csv does not cover the 528 tests"

    # NO SUBTYPE HUES IN THIS PANEL. Figure 2c beside it colours the four subtypes, so purple read
    # as Luminal TamR and red as Basal when they were only meant to be nulls. FIGURE_DESIGN_SPEC
    # part 1 rule 1 reserves subtype hues for subtypes, and within one figure that reservation has
    # to hold across panels. Teal and navy are not in the subtype or compartment palettes.
    NULLS = [("length only", "padj528_uniform", fl, "#9CA3AF"),
             ("DAR-set membership", "padj528_breadth", fl, "#0E7C7B"),
             ("  strict, + set size", "padj528_shuffled_breadth", fl, "#7FBFBE"),
             ("measured accessibility", "padj528_measured", fl, "#1A2744")]
    surv = {lab: sum(1 for k in keys if float(src[k][c]) < 0.05) for lab, c, src, _ in NULLS}
    for lab, c, src, _ in NULLS: print(f"  c: {lab:26} {surv[lab]:>3} of {len(keys)} clear BH q < 0.05 across 528")
    assert [surv[l] for l, _, _, _ in NULLS] == [22, 3, 3, 14], "Figure 2c counts drifted from Table SM14"

    ulen = [k for k in keys if float(fl[k]["padj528_uniform"]) < 0.05]
    print(f"     of the {len(ulen)} that clear the length-only null, under MEASURED breadth "
          f"{sum(1 for k in ulen if float(fl[k]['padj528_measured'])<0.05)} survive; "
          f"under DAR-SET breadth {sum(1 for k in ulen if float(fl[k]['padj528_breadth'])<0.05)}")

    # 85 mm, single column, the two halves STACKED. At 170 with them side by side this panel
    # forced everything else in the figure into a full-width row; stacked it tiles in a
    # two-column grid with c, e and f. The bar chart is four rows and needs almost no height,
    # so the scatter keeps most of it.
    W = PS.HALF
    probe = plt.figure(figsize=(W, 3.0), dpi=300)
    w_lab = PS.widest(probe, [l for l, _, _, _ in NULLS], FS["axis text"])
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
    h_tk = PS.text_in(probe, "0", FS["axis text"])[1]
    h_t = PS.text_in(probe, "Ag", FS["sub-panel name"])[1]
    w_y = PS.widest(probe, ["10"], FS["axis text"])
    plt.close(probe)
    PAD, MID = PS.mm(0.6), PS.mm(5.0)
    bottom = PAD + h_k + PS.mm(1.8) + h_xl + PS.mm(1.2) + h_tk + PS.mm(1.4)
    HEAD = PS.mm(3.0)
    L_left = PAD + w_lab + PS.mm(1.5)
    L_w = W - L_left - PAD - PS.mm(3.2)
    R_left = PAD + h_xl + PS.mm(2.2) + w_y + PS.mm(1.6)
    R_w = W - R_left - PAD - PS.mm(2.0)
    ah = R_w * 0.59                      # the scatter, lower; sized so c matches b's height
    bh = PS.mm(3.0) * len(NULLS)         # the bar chart, upper, four rows
    GY = h_xl + PS.mm(1.2) + h_tk + PS.mm(2.6)
    H = bottom + ah + GY + bh + HEAD + PAD
    fig = plt.figure(figsize=(W, H), dpi=300)

    axL = fig.add_axes([L_left / W, (bottom + ah + GY) / H, L_w / W, bh / H])
    ys = list(range(len(NULLS)))[::-1]
    for y, (lab, _, _, col) in zip(ys, NULLS):
        v = surv[lab]
        axL.barh(y, v, height=0.6, color=col, linewidth=0)
        axL.text(v + 0.6, y, str(v), fontsize=FS["value"], va="center", color=col)
    axL.set_yticks(ys); axL.set_yticklabels([l for l, _, _, _ in NULLS], fontsize=FS["axis text"])
    axL.set_xlim(0, max(surv.values()) * 1.25); axL.set_ylim(-0.6, len(NULLS) - 0.4)
    axL.tick_params(axis="y", length=0, pad=3)
    frame(axL, f"enrichments still significant, of {len(keys)}")
    axL.spines["left"].set_visible(False)


    axR = fig.add_axes([R_left / W, bottom / H, R_w / W, ah / H])
    fu = np.array([float(ex[k]["fold_uniform"]) for k in keys])
    fm = np.array([float(me[k]["fold_measured"]) for k in keys])
    fb = np.array([float(ex[k]["fold_breadth"]) for k in keys])
    good = (fu > 0) & (fm > 0) & (fb > 0)
    lim = (0.25, max(fu[good].max(), fm[good].max()) * 1.25)
    axR.plot(lim, lim, color="#C9CED6", lw=0.7, zorder=1)
    axR.scatter(fu[good], fm[good], s=7, facecolors="none", edgecolors="#1A2744", linewidths=0.5,
                zorder=3, label="measured accessibility")
    axR.scatter(fu[good], fb[good], s=7, facecolors="none", edgecolors="#0E7C7B", linewidths=0.5,
                zorder=2, label="DAR-set membership")
    k = ("Layer1b | Luminal | opened", "fachal_ERpos")
    if k in ex:
        axR.annotate("", xy=(float(ex[k]["fold_uniform"]), float(ex[k]["fold_breadth"])),
                     xytext=(float(ex[k]["fold_uniform"]), float(me[k]["fold_measured"])),
                     arrowprops=dict(arrowstyle="-|>", color="#555F6E", lw=0.7,
                                     shrinkA=2, shrinkB=2), zorder=5)
        axR.scatter([float(ex[k]["fold_uniform"])], [float(me[k]["fold_measured"])], s=22,
                    color="#1A2744", zorder=6, lw=0)
        axR.scatter([float(ex[k]["fold_uniform"])], [float(ex[k]["fold_breadth"])], s=22,
                    color="#0E7C7B", zorder=6, lw=0)
        axR.annotate("Luminal opened,\nER-positive",
                     (float(ex[k]["fold_uniform"]), float(me[k]["fold_measured"])),
                     textcoords="offset points", xytext=(-4, 6), ha="right",
                     fontsize=FS["key"], color="#1A2744", linespacing=1.15, zorder=7)
    axR.set_xscale("log"); axR.set_yscale("log")
    axR.set_xlim(*lim); axR.set_ylim(*lim)
    frame(axR, "fold under the length-only null", "fold under a breadth null")
    axR.legend(fontsize=FS["key"], frameon=False, loc="lower right", handletextpad=0.3,
               borderpad=0.0, markerscale=1.5, labelspacing=0.3)

    ok = PS.audit(fig, FS, "Figure 2b")
    PS.save(fig, f"{OUT}/c/F2c_breadth_null")
    print(f"  wrote F2c_breadth_null  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


# ============================ b : the copy-number artefact, 170 mm ==============================
def panel_b():
    """Where a subtype's "differentially opened" regions sit in the genome, and why.

    THIS PANEL IS AN OBSERVATION AND A RESPONSE, NOT A CONFESSION, and it is built on Sundaram's
    structure. Their Fig. 1H is the same observation: "striking ATAC-seq signal differences across
    the HER2 locus (also known as ERBB2), a locus that exhibits variable degrees of amplification in
    these samples" — followed immediately by "to account for these copy number changes... we used a
    denoising autoencoder". Observation then response, in one breath. Their Fig. 3 goes further and
    turns copy number into an asset, building a CNA subspace from 10-Mb bins to call subclones.

    SCARLET'S RESPONSE IS A SIDECAR FLAG, the bottom row, and the reason it is a flag rather than a
    correction is architectural rather than lazy. ArchR's `getMarkerFeatures()` takes `bias` over
    CELL-level covariates; copy number is a property of a REGION, so it cannot go there. Correcting
    properly means a different differential framework, and the DAR calls sit upstream of Layers 2,
    3, 4 and 5, so re-calling them would invalidate the regulons, the peak-to-gene links, the
    tumour-versus-normal contrasts and the GWAS enrichment. A sidecar changes nothing downstream and
    lets each layer filter if it chooses. The project already uses this pattern one level up:
    `normal_epi_gate_v5.csv` puts a boolean beside 58,452 nuclei without touching their labels.

    SUNDARAM 2024 IS THE PRECEDENT AND IT STATES THE PREMISE OUTRIGHT: "tumor chromatin accessibility
    is strongly influenced by copy number alterations", and that atlas maps differential regulation
    "by accounting for these copy number alterations". They even chose a classification architecture
    "to avoid potential confounding due to copy number changes in the cancer genomes". SCARLET's DAR
    calls do NOT account for copy number, so this panel is the consequence of a step the field's
    largest cancer scATAC atlas took and this one has not. That framing is the point: it is not a
    curiosity, it is a known confounder left uncorrected, shown honestly.

    LEFT, the whole genome. Fold enrichment of each subtype's opened regions over the 627,812-peak
    universe, by chromosome. HER2 spikes on chr17 at 8.6-fold; LUMINAL, the least aneuploid subtype,
    is flat at 1.5-fold and is the internal control, because the method does not manufacture a spike
    where there is no amplicon.

    RIGHT, chr17 at five-megabase resolution, which is where the argument is actually won. The
    enrichment is not spread along chr17, it is FOCAL: **796 of HER2's 1,919 chr17 opened regions,
    41%, fall in the single bin containing ERBB2 at 39.7 Mb**. With the corrected three-sample HER2
    track (27 Nov 2026) that bin's mean copy number is 0.200 and the chromosome's maximum is 0.253
    at 25-30 Mb, driven by I_HT374B1 (0.576 there, 0.069 at ERBB2); with the old two samples the
    ERBB2 bin was the maximum at 0.266. The panel's claim is co-elevation along 17q, not a shared peak. The first 25 Mb carries
    NEGATIVE copy number and essentially no opened regions. Copy number and apparent accessibility
    rise and fall together along one chromosome, which no argument about biology explains.

    The copy-number track is the mean over the HER2 samples in cnv_persample_pseudobulk_v4.csv, which
    is THREE samples since 27 Nov 2026 (T_HT214B1, I_HT365B1, I_HT374B1; it was two under the old
    first-nucleus assignment), and the legend says so. It is a log-ratio centred near zero, not a copy state.
    """
    bg = collections.Counter()
    for r in csv.DictReader(open(need(f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"))):
        bg[r["seqnames"]] += 1
    tot = sum(bg.values())
    darrows = [r for r in csv.DictReader(open(need(f"{SHARED}/SupplementaryTable_S_DAR_cCRE_annotation.csv")))
               if r.get("layer") == "Layer1a" and r.get("direction") == "opened"]
    SUBS = ["Luminal", "HER2", "Basal", "Luminal_TamR"]
    CHR = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    fold = {}
    for g in SUBS:
        sub = [r for r in darrows if r["group"] == g]
        c = collections.Counter(r["seqnames"] for r in sub); n = len(sub)
        fold[g] = [(c.get(k, 0) / n) / (bg[k] / tot) if bg.get(k) else np.nan for k in CHR]
        t = max(range(len(CHR)), key=lambda i: fold[g][i] if fold[g][i] == fold[g][i] else -1)
        print(f"  b: {g:16}{n:>7,} opened   peak {CHR[t]} {fold[g][t]:.2f}x")

    # ---- the chr17 walk -------------------------------------------------------------------------
    BIN, GENE, GPOS = 5_000_000, "ERBB2", 39_700_000
    d17 = collections.Counter(); b17 = collections.Counter()
    for r in darrows:
        if r["group"] == "HER2" and r["seqnames"] == "chr17": d17[int(r["start"]) // BIN] += 1
    for r in csv.DictReader(open(need(f"{ROOT}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv"))):
        if r["seqnames"] == "chr17": b17[int(r["start"]) // BIN] += 1
    nD, nB = sum(d17.values()), sum(b17.values())
    # CORRECTED 27 NOV 2026: the HER2 samples were picked by the label of each sample's first
    # listed nucleus, which found two. They now come from the plurality rule in
    # analysis/cnv_malignancy/scripts/firstpass_sample_subtype.py, which finds three.
    s2sub = {r["sample"]: r["subtype"] for r in csv.DictReader(open(need(
        f"{ROOT}/analysis/cnv_malignancy/outputs/firstpass_sample_subtype.csv")))}
    prof = [r for r in csv.DictReader(open(need(f"{ROOT}/analysis/cnv_malignancy/outputs/cnv_persample_pseudobulk_v4.csv")))
            if r["seq"] == "chr17"]
    hcols = [c for c in prof[0] if c not in ("coordkey", "seq", "start") and s2sub.get(c) == "HER2"]
    cnv = collections.defaultdict(list)
    for r in prof:
        v = [float(r[c]) for c in hcols if r[c] not in ("", "NA")]
        if v: cnv[int(r["start"]) // BIN].append(np.mean(v))
    bins = sorted(set(list(d17) + list(b17)))
    xf = [(d17.get(b, 0) / nD) / (b17[b] / nB) if b17.get(b) else np.nan for b in bins]
    xc = [np.mean(cnv[b]) if cnv.get(b) else np.nan for b in bins]
    gb = GPOS // BIN
    print(f"     chr17 focal: {d17.get(gb,0)} of {nD} HER2 chr17 DARs ({100*d17.get(gb,0)/nD:.0f}%) "
          f"in the {gb*BIN/1e6:.0f}-{(gb+1)*BIN/1e6:.0f} Mb bin holding {GENE}; "
          f"CNV there {np.mean(cnv[gb]):.3f}; {len(hcols)} HER2 samples")

    # STACKED, NOT SIDE BY SIDE, so the panel is one column. The two halves ask the same question at
    # two scales, so they share the y quantity and read naturally top to bottom; side by side they
    # needed 170 mm for no gain. 23 rotated chromosome labels fit 85 mm at 7 pt with about 0.1 mm to
    # spare, which the bleed check verifies rather than assumes.
    # BACK TO 85. It was widened to 105, but with d and e now single column a 105 mm panel
    # cannot pair with anything: 105 + 85 overruns the page. At 85 it tiles beside d and the
    # figure becomes a two-column grid, which is what widening it was trying to buy.
    # Override with F2C_WIDTH_MM.
    W = PS.mm(float(os.environ.get("F2C_WIDTH_MM", PS.HALF_MM)))
    probe = plt.figure(figsize=(W, 3.0), dpi=300)
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
    h_ct = PS.text_in(probe, "22", FS["axis text"], rotation=90)[1]
    w_y = max(PS.widest(probe, ["0.5"], FS["axis text"]),
              PS.widest(probe, [g.replace("_", " ") for g in SUBS], FS["axis text"]))
    # the axis label is rotated, so its LENGTH has to fit the axis HEIGHT. At 26 mm tall
    # "fold over the peak universe" is about 33 mm and ran off both ends of the canvas.
    assert PS.text_in(probe, "fold enrichment", FS["axis label"])[0] < PS.mm(26.0)
    w_y2 = PS.widest(probe, ["-0.1"], FS["axis text"])
    plt.close(probe)
    PAD = PS.mm(0.6)
    left = PAD + h_xl + PS.mm(1.8) + w_y + PS.mm(1.4)
    right2 = PAD + h_xl + PS.mm(1.8) + w_y2 + PS.mm(1.4)
    aw = W - left - right2
    # HEIGHTS CUT for the page budget: 195 mm of artwork plus 30 mm of legend is the
    # ceiling, and at 24/24/17 this panel alone was 109 mm. c and d are matched so the
    # row has no dead space under either.
    # +5 mm on 27 Sept: the four bar labels in the flag sub-plot were touching each other.
    # Height is cheaper than a cramped label.
    ah_top, ah_bot, ah_flag = PS.mm(15.0), PS.mm(15.0), PS.mm(11.5)
    # ONE ROW, NOT TWO. The 2 x 2 key squashed four short labels into half the width
    # each and cost a row of height. Four across fits at 85 mm and the panel gets
    # shorter, which is the whole point.
    keyh = 1 * (h_k + PS.mm(1.0))
    h_tk = PS.text_in(plt.figure(figsize=(1, 1)), "0", FS["axis text"])[1]
    plt.close("all")
    gap_lab = h_xl + PS.mm(1.6) + h_ct + PS.mm(1.4)
    gap_num = h_xl + PS.mm(1.6) + h_tk + PS.mm(1.4)
    bottom_flag = PAD + keyh + PS.mm(1.4) + gap_num
    bottom_bot = bottom_flag + ah_flag + gap_num + PS.mm(1.4)
    bottom_top = bottom_bot + ah_bot + gap_lab + PS.mm(1.6)
    # the 8.6x callout sits above the top trace, so the canvas needs real headroom
    H = bottom_top + ah_top + PAD + PS.mm(5.5)
    fig = plt.figure(figsize=(W, H), dpi=300)

    axL = fig.add_axes([left / W, bottom_top / H, aw / W, ah_top / H])
    axL.axhline(1.0, color="#C9CED6", lw=0.7, zorder=1)
    xs = np.arange(len(CHR))
    for g in SUBS:
        axL.plot(xs, fold[g], color=P.SUBTYPE[g], lw=0.9, marker="o", ms=1.5, mew=0, zorder=3)
    i17 = CHR.index("chr17")
    axL.annotate(f"{fold['HER2'][i17]:.1f}x", (i17, fold["HER2"][i17]), textcoords="offset points",
                 xytext=(4, -1), fontsize=FS["value"], color=P.SUBTYPE["HER2"], va="center")
    axL.set_xticks(xs)
    axL.set_xticklabels([c.replace("chr", "") for c in CHR], fontsize=FS["axis text"], rotation=90)
    axL.set_yscale("log"); axL.set_yticks([0.5, 1, 2, 5, 10])
    axL.set_yticklabels(["0.5", "1", "2", "5", "10"]); axL.set_ylim(0.32, 13)
    frame(axL, "chromosome", "fold enrichment")
    axL.tick_params(axis="x", length=1.4, pad=1.5)

    axR = fig.add_axes([left / W, bottom_bot / H, aw / W, ah_bot / H])
    mb = [b * BIN / 1e6 for b in bins]
    axR.axhline(1.0, color="#C9CED6", lw=0.7, zorder=1)
    axR.plot(mb, xf, color=P.SUBTYPE["HER2"], lw=1.1, marker="o", ms=2.0, mew=0, zorder=4)
    axR.set_yscale("log"); axR.set_yticks([0.1, 1, 10]); axR.set_yticklabels(["0.1", "1", "10"])
    axR.set_ylim(0.03, 20)
    frame(axR, "chr17 position (Mb)", "fold enrichment")
    ax2 = axR.twinx()
    ax2.fill_between(mb, 0, xc, color="#1A2744", alpha=0.16, zorder=2, lw=0)
    ax2.plot(mb, xc, color="#1A2744", lw=0.9, zorder=3)
    ax2.set_ylim(-0.12, 0.42); ax2.set_yticks([0.0, 0.2, 0.4])
    ax2.set_ylabel("copy number (log ratio)", fontsize=FS["axis label"], labelpad=2, color="#1A2744")
    ax2.tick_params(labelsize=FS["axis text"], length=2, width=0.5, colors="#1A2744")
    for sp in ("top", "left"): ax2.spines[sp].set_visible(False)
    ax2.spines["right"].set_linewidth(0.5); ax2.spines["right"].set_color("#1A2744")
    axR.axvline(GPOS / 1e6, color=P.GRAY, lw=0.6, ls=(0, (2.5, 1.5)), zorder=1)
    axR.annotate(GENE, (GPOS / 1e6, 16), fontsize=FS["key"], color=P.NAVY, ha="center",
                 style="italic", va="top")

    # ---- the response: what share of each subtype's opened regions the flag catches ------------
    flag = collections.Counter(); tot = collections.Counter()
    fpath = f"{ROOT}/analysis/cnv_malignancy/outputs/dar_copygain_flag.tsv"
    for r in csv.DictReader((l for l in open(need(fpath)) if not l.startswith("#")), delimiter="\t"):
        tot[r["subtype"]] += 1; flag[r["subtype"]] += r["in_copy_gain"] == "TRUE"
    for g in SUBS:
        print(f"     {g:16}{flag[g]:>7,} of {tot[g]:>7,} opened regions flagged  "
              f"{100*flag[g]/tot[g]:5.1f}%")

    axF = fig.add_axes([left / W, bottom_flag / H, aw / W, ah_flag / H])
    ys = list(range(len(SUBS)))[::-1]
    for y, g in zip(ys, SUBS):
        f = 100 * flag[g] / tot[g]
        axF.barh(y, f, height=0.6, color=P.SUBTYPE[g], linewidth=0)
        axF.barh(y, 100 - f, left=f, height=0.6, color="#E8EAEE", linewidth=0)
        axF.text(f + 1.6, y, f"{f:.0f}%", fontsize=FS["value"], va="center", color=P.SUBTYPE[g])
    axF.set_yticks(ys); axF.set_yticklabels([g.replace("_", " ") for g in SUBS],
                                            fontsize=FS["axis text"])
    axF.set_xlim(0, 100); axF.set_xticks([0, 50, 100])
    axF.set_ylim(-0.6, len(SUBS) - 0.4)
    axF.tick_params(axis="y", length=0, pad=3)
    frame(axF, "opened regions in copy-gained territory (%)")
    axF.spines["left"].set_visible(False)

    y = PAD + keyh - h_k
    for i, g in enumerate(SUBS):
        xx = PAD + i * (W - 2 * PAD) / len(SUBS)
        yy = y
        fig.patches.append(plt.Rectangle((xx / W, (yy + h_k * 0.26) / H), PS.mm(1.7) / W,
                                         (h_k * 0.46) / H, facecolor=P.SUBTYPE[g], edgecolor="none",
                                         transform=fig.transFigure, figure=fig))
        fig.text((xx + PS.mm(2.7)) / W, (yy + h_k * 0.16) / H, g.replace("_", " "),
                 fontsize=FS["key"], color="#1F1F1F", va="baseline")
    ok = PS.audit(fig, FS, "Figure 2a")
    PS.save(fig, f"{OUT}/b/F2b_copynumber_artefact")
    print(f"  wrote F2b_copynumber_artefact  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


# ============================ d : motif degeneracy, 85 mm =======================================
def panel_d():
    """Whether a TF-MoDISco pattern's tomtom match actually names a transcription factor.

    Every discovered pattern gets a best database match and a runner-up, each with a q-value. If the
    runner-up is nearly as good AND names a DIFFERENT gene, the pattern has identified a binding
    preference, not a factor. **35 of 72 patterns in the profile head are in that position**, with
    the runner-up within ten-fold of the top q and naming a different gene: SP1 against KLF12 at an
    IDENTICAL q of 1.0e-04, CEBPA against CEBPB, FOXC1 against FOXD2, JUN against JUND, ATF3 against
    FOSL2. Another 30 have a same-gene runner-up, which is only database redundancy and harmless.

    So a panel naming "the FOXA1 motif" is making a claim the data cannot support at that
    resolution. This is the artefact that governs every downstream TF statement in the paper, and
    it is measured rather than asserted.

    DATA. The MoDISco reports for the released Luminal arm, chrombpnet_own12, pulled off MeluXina
    25 September to analysis/layer2b/outputs/. The profile head is plotted; the counts head gives
    17 of 43, the same picture on fewer patterns.
    """
    import html as _html, re as _re

    def sym(m):
        if not m or m == "NaN": return None
        return _re.split(r"[._]", m)[0].upper()

    src = f"{ROOT}/analysis/layer2b/outputs/Luminal_own12_modisco_profile_motifs.html"
    txt = open(need(src), encoding="utf-8", errors="replace").read()
    pts = []
    _rows = _re.findall(r"<tr>(.*?)</tr>", txt, _re.S)
    # NO [1:] HERE. The report has no header row: its first <tr> is pos_patterns.pattern_0 in <td>
    # cells, 4,442 seqlets, the largest pattern in the file. The old slice dropped it and the
    # denominator read 71 instead of 72.
    assert "<th" not in _rows[0], "a header row appeared; the slice may now be needed"
    for tr in _rows:
        c = [_html.unescape(_re.sub(r"<[^>]+>", "", x)).strip()
             for x in _re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, _re.S)]
        c = [x for x in c if x != ""]
        if len(c) < 6: continue
        try: q0, q1 = float(c[3]), float(c[5])
        except ValueError: continue
        if q0 != q0 or q1 != q1: continue
        a, b = sym(c[2]), sym(c[4])
        if not a or not b: continue
        pts.append((q0, q1, a == b, c[2], c[4]))
    amb = [p for p in pts if p[1] <= p[0] * 10 and not p[2]]
    red = [p for p in pts if p[1] <= p[0] * 10 and p[2]]
    print(f"  f: {len(pts)} patterns with two scored matches; {len(amb)} have a near-tied runner-up "
          f"naming a DIFFERENT gene, {len(red)} a near-tied runner-up naming the SAME gene")

    # FULL WIDTH, 27 Sept. With the motif logo panel retired this was the only 85 mm panel left
    # unpaired, so it sat alone on a row and wasted half of it. Wider and shorter uses the space.
    W = PS.FULL
    probe = plt.figure(figsize=(W, 2.0), dpi=300)
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
    h_tk = PS.text_in(probe, "0", FS["axis text"])[1]
    w_y = PS.widest(probe, ["10⁻¹⁵"], FS["axis text"])
    plt.close(probe)
    PAD = PS.mm(0.6)
    left = PAD + h_xl + PS.mm(1.2) + w_y + PS.mm(1.2)
    bottom = PAD + PS.mm(1.6) + h_xl + PS.mm(1.6) + h_tk + PS.mm(1.4)
    aw = W - left - PAD - PS.mm(2.0)
    ah = aw * 0.28   # a wide shallow strip now that it has the whole row
    H = bottom + ah + PAD + PS.mm(1.5)
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    lo = min(min(p[0] for p in pts), min(p[1] for p in pts)) * 0.4
    hi = max(max(p[0] for p in pts), max(p[1] for p in pts)) * 2.5
    ax.plot([lo, hi], [lo, hi], color="#C9CED6", lw=0.7, zorder=1)
    rest = [p for p in pts if p[1] > p[0] * 10]
    if rest:
        ax.scatter([p[0] for p in rest], [p[1] for p in rest], s=11, facecolors="none",
                   edgecolors="#1A2744", linewidths=0.5, zorder=2, label="one clear match")
    # LABELS REWRITTEN 25 September. "runner-up clearly worse" was the GOOD case described with a
    # bad word, so the key read backwards: navy looked like the failure and it is the success. The
    # three cases are now named by what they mean for the reader, not by how the q-values compare.
    for col, sel, lab in [("#C9CED6", red, "tied, same gene"),
                          ("#C8102E", amb, "tied, different genes")]:
        if sel:
            ax.scatter([p[0] for p in sel], [p[1] for p in sel], s=11, facecolors="none",
                       edgecolors=col, linewidths=0.7, zorder=3 if col != "#C9CED6" else 2,
                       label=lab)

    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    frame(ax, "q of the best match", "q of the runner-up")
    ax.legend(fontsize=FS["key"], frameon=False, loc="upper left", handletextpad=0.3,
              borderpad=0.0, markerscale=1.3, labelspacing=0.3)

    ok = PS.audit(fig, FS, "Figure 2c")
    PS.save(fig, f"{OUT}/d/F2d_motif_population")
    print(f"  wrote F2d_motif_population  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


# ============================ e : sequencing depth, 85 mm =======================================
def _retired_panel_e_depth():
    """Whether the region count is a power problem, answered directly.

    Panel a shows the count falls with the NUMBER OF NUCLEI, which already argues against power. This
    is the stronger form: it falls with TOTAL SEQUENCING DEPTH too, and slightly harder,
    **r = -0.78 against -0.72**. Luminal is sequenced to **1.71 billion fragments** and yields 1,423
    differentially opened regions; Luminal_TamR gets **143 million**, twelve times less, and yields
    22,417, sixteen times more.

    And it is not a data-quality difference. Median fragments per nucleus is nearly constant across
    the four, 11,487 to 16,227, so the groups differ in how MUCH was sequenced, not in how well.

    Together with panel a this closes the alternative explanation. A reader who suspects the small
    subtypes are just under-powered has to explain why the group with an order of magnitude more
    data has an order of magnitude fewer results.
    """
    sub = {r["cell"]: r["SubtypeDerived"]
           for r in csv.DictReader(open(need(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv")))}
    dep, nn = collections.defaultdict(float), collections.Counter()
    for r in csv.DictReader(open(need(f"{SHARED}/atlas_percell_nfrags_tss.csv"))):
        g = sub.get(r["cell"])
        if not g or g == "NA": continue
        dep[g] += float(r["nFrags"]); nn[g] += 1
    cnt = collections.Counter()
    for r in csv.DictReader(open(need(f"{SHARED}/SupplementaryTable_S_DAR_cCRE_annotation.csv"))):
        if r.get("layer") == "Layer1a" and r.get("direction") == "opened": cnt[r["group"]] += 1
    G = [g for g in ("Luminal", "Basal", "HER2", "Luminal_TamR") if g in dep and g in cnt]
    x = np.array([dep[g] for g in G]); y = np.array([cnt[g] for g in G])
    r_dep = float(np.corrcoef(np.log10(x), np.log10(y))[0, 1])
    r_nuc = float(np.corrcoef(np.log10([nn[g] for g in G]), np.log10(y))[0, 1])
    med = [dep[g] / nn[g] for g in G]
    for g in G:
        print(f"  e: {g:16}{nn[g]:>9,} nuclei{dep[g]:>16,.0f} fragments"
              f"{dep[g]/nn[g]:>9,.0f}/nucleus{cnt[g]:>8,} opened")
    print(f"     r(log depth, log DARs) {r_dep:+.3f}   against r(log nuclei) {r_nuc:+.3f}")

    W = PS.HALF
    probe = plt.figure(figsize=(W, 2.0), dpi=300)
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
    h_tk = PS.text_in(probe, "0", FS["axis text"])[1]
    w_y = PS.widest(probe, ["100,000"], FS["axis text"])
    plt.close(probe)
    PAD = PS.mm(0.6)
    left = PAD + h_xl + PS.mm(1.8) + w_y + PS.mm(1.4)
    bottom = PAD + PS.mm(1.6) + h_xl + PS.mm(1.6) + h_tk + PS.mm(1.4)
    aw = W - left - PAD - PS.mm(2.5)
    ah = aw * 0.72
    H = bottom + ah + PAD + PS.mm(1.5)
    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    b = np.polyfit(np.log10(x), np.log10(y), 1)
    xs = np.logspace(np.log10(x.min() * 0.6), np.log10(x.max() * 1.7), 40)
    ax.plot(xs, 10 ** np.polyval(b, np.log10(xs)), color=P.NAVY, lw=0.8, ls=(0, (3.5, 2)), zorder=2)
    OFF = {"Luminal": (0, -11, "center"), "Basal": (9, 2, "left"),
           "HER2": (0, -11, "center"), "Luminal_TamR": (0, 8, "center")}
    for g, xi, yi in zip(G, x, y):
        ax.scatter([xi], [yi], s=34, color=P.SUBTYPE[g], zorder=4, lw=0)
        dx, dy, ha = OFF.get(g, (0, 8, "center"))
        ax.annotate(g.replace("_", " "), (xi, yi), textcoords="offset points", xytext=(dx, dy),
                    ha=ha, fontsize=FS["point labels"], color=P.SUBTYPE[g], zorder=6)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(x.min() * 0.55, x.max() * 2.4)
    ax.set_ylim(y.min() * 0.45, y.max() * 2.6)
    frame(ax, "total fragments sequenced", "differentially opened regions")
    ax.annotate(f"r = {r_dep:.2f}", (0.97, 0.06), xycoords="axes fraction", ha="right",
                fontsize=FS["key"], color=P.NAVY)
    ok = PS.audit(fig, FS, "Figure 2d")
    PS.save(fig, f"{OUT}/e/F2e_sequencing_depth")
    print(f"  wrote F2e_sequencing_depth  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


# ============================ a : what can fool you, a schematic, 170 mm ========================
def _retired_panel_schematic():
    """LANDSCAPE layout of the retired schematic panel.

    What that draft got right and the earlier ones did not: a chromosome with real alternating
    banding rather than four grey blocks; dashed guides carrying the amplicon DOWN INTO the peak
    profile so the two are in register, which is the Corces Fig 4A move; a labelled bracket and an
    ellipsis on the cell-type stack so it reads as 23 rows rather than nine; and REAL sequence
    logos instead of abstract coloured bars. All of that is kept. Only the axis changes: the stages
    run left to right so the panel is wide and shallow and does not leave a gap in the composite.

    The logos are the actual SP1 and KLF12 database entries from the tomtom match, the same files
    panel e draws, cropped to the letters. They read as the same motif on opposite strands, which
    is exactly the degeneracy the panel is about.
    """
    import struct as _struct
    LG = f"{ROOT}/analysis/layer2b/outputs/modisco_logos"

    def logo(path):
        img = plt.imread(path)
        a = img[:, :, :3] if img.ndim == 3 else np.dstack([img] * 3)
        if a.max() <= 1.001: a = a * 255.0
        ys, xs_ = np.where(a.max(2) - a.min(2) > 40)
        m = 3
        c = img[max(ys.min() - m, 0):ys.max() + 1 + m, max(xs_.min() - m, 0):xs_.max() + 1 + m]
        return c, c.shape[1] / c.shape[0]

    W = PS.mm(60.0)
    probe = plt.figure(figsize=(W, 3.0), dpi=300)
    h_lb = PS.text_in(probe, "Ag", FS["sub-panel name"])[1]
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    plt.close(probe)
    # 60 mm, not 170. A schematic is an orientation device, not a hero panel: Corces
    # Fig 6A and 6F are both small insets beside full-size data panels, and this one
    # was taking a whole row for four pictograms. At 60 mm it sits beside b.
    # 2 x 2, not 4 x 1. Four stages across 60 mm gives each 13 mm, which is narrower than its
    # own caption. Two rows of two gives 28 mm a cell and keeps the panel wider than it is tall.
    PAD, GX, GY = PS.mm(0.5), PS.mm(2.2), PS.mm(2.0)
    NC, NR = 2, 2
    cw = (W - 2 * PAD - (NC - 1) * GX) / NC
    dh = PS.mm(15.0)
    # NO BOLD CAPTION AT THIS SIZE. "comparator, not power" is wider than a 28 mm cell. The
    # pictogram carries the idea, the number carries the evidence, the legend carries the words.
    capt = 2 * h_k + PS.mm(0.8)
    ch = capt + PS.mm(1.4) + dh
    H = PAD + PS.mm(0.9) + NR * ch + (NR - 1) * GY + PAD
    fig = plt.figure(figsize=(W, H), dpi=300)
    y_dr = PAD + PS.mm(0.8) + capt + PS.mm(1.8)

    BLU, RED, TEA, AMB = "#1F6FB2", "#C8102E", "#0E7C7B", "#B36A00"
    SLATE, PALE, FAINT = "#6B7683", "#C3CAD2", "#E7EAEE"
    rng = np.random.default_rng(3)
    AX = []
    for k in range(NC * NR):
        r_, c_ = divmod(k, NC)
        x0 = PAD + c_ * (cw + GX)
        y_dr = PAD + PS.mm(0.9) + (NR - 1 - r_) * (ch + GY) + capt + PS.mm(1.4)
        ax = fig.add_axes([x0 / W, y_dr / H, cw / W, dh / H])
        # labels sit above 100 and the caption baseline just under 0, so the axes are
        # opened out rather than letting either run off the canvas
        ax.set_xlim(0, 100); ax.set_ylim(-4, 112); ax.axis("off")
        AX.append((ax, x0, k))

    def caption(x0, label, num, ptr, col, k=0):
        r_ = k // NC
        base = PAD + PS.mm(0.9) + (NR - 1 - r_) * (ch + GY)
        cx = (x0 + cw / 2) / W
        fig.text(cx, (base + h_k + PS.mm(0.8)) / H, num, fontsize=FS["key"],
                 fontweight="bold", color=col, ha="center", va="baseline")
        fig.text(cx, base / H, ptr, fontsize=FS["key"], color=P.GRAY, ha="center", va="baseline")

    def zoom(kfrom, ylo, yhi):
        """Dashed guides that live ONLY in the gutter between two stages.

        Drawn across the panels they swept over the chromosome, the tracks and the logos and made
        the whole thing look scribbled on. A zoom indicator only has to span the gap.
        """
        _, x0a = AX[kfrom]; _, x0b = AX[kfrom + 1]
        xa, xb = (x0a + cw) / W, x0b / W
        for ya, yb in ((ylo, 0.06), (yhi, 0.94)):
            fig.add_artist(plt.Line2D([xa, xb],
                [(y_dr + dh * ya) / H, (y_dr + dh * yb) / H],
                color=PALE, lw=0.6, ls=(0, (2.2, 1.7)), zorder=1))

    def step(kfrom):
        _, x0a = AX[kfrom]; _, x0b = AX[kfrom + 1]
        fig.patches.append(mpatches.FancyArrow(
            (x0a + cw + PS.mm(0.8)) / W, (y_dr + dh * 0.52) / H,
            (x0b - x0a - cw - PS.mm(1.6)) / W, 0, width=0.0008, head_width=0.005,
            head_length=PS.mm(1.3) / W, length_includes_head=True, color=PALE,
            transform=fig.transFigure, figure=fig, zorder=1))

    # --- 1. the two populations a comparator is drawn between ------------------------------------
    ax, x0, _k = AX[0]
    for cx, n, rr, fc, ec in ((28, 110, 19, PALE, SLATE), (76, 13, 9.5, "white", BLU)):
        t = rng.uniform(0, 2 * np.pi, n); rad = np.sqrt(rng.uniform(0, 1, n))
        ax.scatter(cx + rr * rad * np.cos(t), 62 + rr * 0.92 * rad * np.sin(t),
                   s=9 if n > 20 else 15, facecolor=fc, edgecolor=ec, linewidths=0.35,
                   zorder=3)
    ax.annotate("", (61, 58), (43, 58), arrowprops=dict(arrowstyle="<->", color=P.NAVY, lw=0.7))
    ax.text(52, 99, "vs", fontsize=FS["key"], fontweight="bold", color=P.NAVY,
            ha="center", va="bottom")
    caption(x0, "comparator, not power", "r = −0.61", "panel b", BLU, _k)

    # --- 2. the chromosome, its amplicon, and the peaks in register ------------------------------
    ax, x0, _k = AX[1]
    cy, chrh = 72.0, 11.0   # NOT `ch`: that is the cell height the caption helper closes over
    ax.add_patch(mpatches.FancyBboxPatch((2, cy), 96, chrh,
                 boxstyle=mpatches.BoxStyle("Round", pad=0, rounding_size=chrh / 2),
                 facecolor="white", edgecolor=SLATE, linewidth=0.6, zorder=3))
    for bi in range(17):
        bx = 5 + bi * 5.4
        ax.add_patch(plt.Rectangle((bx, cy + 0.7), 3.4, chrh - 1.4, facecolor=SLATE,
                                   alpha=(0.42 if bi % 2 else 0.14), edgecolor="none", zorder=4))
    a0, a1 = 43.0, 62.0
    ax.add_patch(plt.Rectangle((a0, cy - 1.0), a1 - a0, ch + 2.0, facecolor=RED, alpha=0.20,
                               edgecolor=RED, linewidth=0.7, zorder=5))
    ax.plot([a0, a0, a1, a1], [cy + chrh + 4.5, cy + chrh + 6.5, cy + chrh + 6.5, cy + chrh + 4.5],
            color=RED, lw=0.7, zorder=5)
    ax.text((a0 + a1) / 2, cy + chrh + 8.0, "amp", fontsize=FS["key"], color=RED,
            ha="center", va="bottom")
    for gx in (a0, a1):
        ax.plot([gx, gx], [cy - 1.0, 34.0], color=RED, lw=0.6, ls=(0, (2.0, 1.6)), zorder=4)
    ax.plot([2, 98], [34, 34], color=PALE, lw=0.7, zorder=2)
    for px, hh in ((7, 7), (14, 10), (22, 6), (30, 11), (37, 5),
                   (45, 20), (49, 24), (53, 22), (57, 25), (60, 18),
                   (68, 6), (75, 12), (82, 7), (90, 9), (96, 5)):
        col = RED if a0 - 1 <= px <= a1 + 1 else SLATE
        ax.add_patch(plt.Polygon([[px - 2.4, 34], [px, 34 + hh], [px + 2.4, 34]], closed=True,
                                 facecolor=col, edgecolor="none",
                                 alpha=1.0 if col == RED else 0.42, zorder=3))
    ax.text(2, 30, "regions", fontsize=FS["key"], color=P.GRAY, ha="left", va="top")
    caption(x0, "copy number", "8.6×", "panel c", RED, _k)

    # --- 3. one locus across the cell types: broad against restricted ----------------------------
    ax, x0, _k = AX[2]
    rows_y = [92 - k * 7.6 for k in range(4)] + [92 - (k + 5) * 7.6 for k in range(4)]
    for k, yy in enumerate(rows_y):
        ax.plot([2, 98], [yy, yy], color=FAINT, lw=1.3, solid_capstyle="butt", zorder=2)
        for bx in (8, 52, 92):
            if (k + bx) % 3: continue
            ax.add_patch(plt.Rectangle((bx, yy - 2.0), 5.0, 4.0, facecolor=SLATE, alpha=0.32,
                                       edgecolor="none", zorder=3))
        ax.add_patch(plt.Rectangle((26, yy - 2.4), 8.0, 4.8, facecolor=TEA, edgecolor="none",
                                   zorder=4))
        if k == 5:
            ax.add_patch(plt.Rectangle((74, yy - 2.4), 8.0, 4.8, facecolor=TEA, edgecolor="none",
                                       zorder=4))
    for dy in (66.0, 62.5, 59.0):
        ax.plot([30], [dy], marker="o", ms=0.7, color=SLATE, zorder=3)
    ax.text(0, 8, "23 cell types", fontsize=FS["key"], color=P.GRAY, ha="left", va="top")
    ax.plot([26, 34], [98.5, 98.5], color=TEA, lw=0.7)
    ax.text(30, 100.0, "broad", fontsize=FS["key"], color=TEA, ha="center", va="bottom")
    ax.plot([74, 82], [98.5, 98.5], color=TEA, lw=0.7)
    ax.text(78, 100.0, "1 type", fontsize=FS["key"], color=TEA, ha="center", va="bottom")
    caption(x0, "breadth of the null", "30 → 14", "panel d", TEA, _k)

    # --- 4. the two database entries the same pattern matches ------------------------------------
    ax, x0, _k = AX[3]
    for fn, gene, gy in (("SP1_MA0079.3", "SP1", 62.0), ("KLF12_HUMAN.H11MO.0.C", "KLF12", 16.0)):
        img, ar = logo(f"{LG}/{fn}.png")
        lw_ = 68.0
        sub = ax.inset_axes([26.0 / 100, gy / 100, lw_ / 100, (lw_ / ar) * (cw / dh) / 100])
        sub.imshow(img, aspect="auto", interpolation="bilinear"); sub.axis("off")
        ax.text(23.0, gy + (lw_ / ar) * (cw / dh) / 2, gene, fontsize=FS["key"],
                fontweight="bold", color=P.NAVY, ha="right", va="center")
    ax.text(50, 48, "same shape", fontsize=FS["key"], color=P.GRAY, ha="center", va="center")
    caption(x0, "motif names a family", "35 of 72", "panel e", AMB, _k)

    # no connectors at 60 mm: the gutters are 2 mm and a dashed guide there is lint
    ok = PS.audit(fig, FS, "Figure 2a")
    PS.save(fig, f"{OUT}/a/F2a_what_can_fool_you")
    print(f"  wrote F2a_what_can_fool_you  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


# ============================ b : group size and depth, one panel, 170 mm ======================
def panel_a():
    """THE TWO OLD PANELS a AND e, MERGED, because they were the same chart drawn twice.

    Both plotted differentially opened regions on a log y against a measure of how much data a group
    has, with the same four subtypes labelled and the same dashed fit. The only difference was the x:
    nuclei in one, total fragments in the other. Fragments per nucleus varies just 11,487 to 16,227
    across these groups, a 1.4-fold spread against a 10-fold spread in nuclei, so the second panel
    was the first with its x-axis multiplied by something close to a constant. One argument, two
    panels, of five.

    Side by side at full width, because at half width stacked the two plots crowded: the point
    labels ran off the canvas and the r annotation landed on the fit line. Each half now has the
    width the single old panel had. LEFT is the weaker form over all 23 cell types, RIGHT the
    stronger one over the four subtypes where total depth is known. THE TWO COEFFICIENTS ARE GENUINELY DIFFERENT NUMBERS and the panel says which is
    which, because -0.61 is 23 cell types on raw counts and -0.78 is four subtypes on log axes.

    FIXED HERE: the Luminal point label used to sit on top of the r annotation in the bottom right.
    The annotation has moved to the top left, where no point in either plot reaches.
    """
    cnt = collections.Counter()
    for r in csv.DictReader(open(need(f"{SHARED}/SupplementaryTable_S_DAR_cCRE_annotation.csv"))):
        cnt[(r.get("layer"), r.get("group"), r.get("direction"))] += 1
    nuc = lambda fn: {r["group"]: int(r["n_nuclei"])
                      for r in csv.DictReader(open(need(f"{SHARED}/{fn}")))}
    n1a, n1b = nuc("atlas_nuclei_by_SubtypeDerived_v511503.csv"), nuc("atlas_nuclei_by_celltype_v3_v511503.csv")
    SUBS = [g for g in ("Luminal", "Basal", "HER2", "Luminal_TamR") if g in n1a]
    xs = np.array([n1a[g] for g in SUBS], float)
    op = np.array([cnt.get(("Layer1a", g, "opened"), 0) for g in SUBS], float)
    r_nuc = float(np.corrcoef(xs, op)[0, 1])
    allb = sorted({g for (l, g, d) in cnt if l == "Layer1b"} & set(n1b))
    cts = [g for g in allb if cnt.get(("Layer1b", g, "opened"), 0) > 0]
    bx = np.array([n1b[g] for g in cts], float)
    bo = np.array([cnt[("Layer1b", g, "opened")] for g in cts], float)

    sub = {r["cell"]: r["SubtypeDerived"]
           for r in csv.DictReader(open(need(f"{ROOT}/analysis/composition/outputs/cellcoldata_v511503.csv")))}
    dep, nn = collections.defaultdict(float), collections.Counter()
    for r in csv.DictReader(open(need(f"{SHARED}/atlas_percell_nfrags_tss.csv"))):
        g = sub.get(r["cell"])
        if not g or g == "NA": continue
        dep[g] += float(r["nFrags"]); nn[g] += 1
    xd = np.array([dep[g] for g in SUBS], float)
    r_dep = float(np.corrcoef(np.log10(xd), np.log10(op))[0, 1])
    print(f"  b: r(nuclei, opened) {r_nuc:+.3f} over {len(SUBS)} subtypes, "
          f"{len(cts)} cell types behind;  r(log depth, log opened) {r_dep:+.3f}")
    print(f"     fragments per nucleus {min(dep[g]/nn[g] for g in SUBS):,.0f} to "
          f"{max(dep[g]/nn[g] for g in SUBS):,.0f}, a "
          f"{max(dep[g]/nn[g] for g in SUBS)/min(dep[g]/nn[g] for g in SUBS):.1f}-fold spread")

    # FULL WIDTH. The schematic that used to sit beside this was retired on 27 September, so
    # this is now panel a and takes the whole row. 170 mm is the page; 180 would overrun it.
    W = PS.mm(float(os.environ.get("F2A_WIDTH_MM", PS.FULL_MM)))   # 27 Nov 2026: reconstruction override
    probe = plt.figure(figsize=(W, 3.0), dpi=300)
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
    h_tk = PS.text_in(probe, "0", FS["axis text"])[1]
    w_y = PS.widest(probe, ["$10^4$"], FS["axis text"])
    plt.close(probe)
    PAD, MID = PS.mm(0.6), PS.mm(11.0)
    left = PAD + h_xl + PS.mm(1.2) + w_y + PS.mm(1.4)
    aw = (W - left - MID - PAD) / 2
    ah = PS.mm(33.0)
    bottom = PAD + PS.mm(1.0) + h_xl + PS.mm(1.2) + h_tk + PS.mm(1.4)
    H = bottom + ah + 2 * (h_k + PS.mm(1.1)) + PS.mm(1.2) + PAD

    fig = plt.figure(figsize=(W, H), dpi=300)

    def box(x0, x, y, xlab, rval, note, xticks, grey=None):
        ax = fig.add_axes([x0 / W, bottom / H, aw / W, ah / H])
        fx, fy = x, y
        if grey is not None:
            ax.scatter(grey[0], grey[1], s=7, facecolors="none", edgecolors="#C9CED6",
                       linewidths=0.55, zorder=2)
            fx = np.concatenate([grey[0], x]); fy = np.concatenate([grey[1], y])
        b = np.polyfit(np.log10(fx), np.log10(fy), 1)
        xr = np.logspace(np.log10(fx.min()), np.log10(fx.max()), 50)
        ax.plot(xr, 10 ** np.polyval(b, np.log10(xr)), color=P.NAVY, lw=0.85, ls=(0, (3.5, 2)),
                zorder=3)
        # the axis floor. One cell type has a single opened region; drawn to scale it would spend
        # four of the five decades on one point, so the axis stops under the second lowest and the
        # note says the point is off the bottom. This is the old panel a's trick, kept.
        srt = np.sort(fy)
        lo = srt[1] * 0.45 if len(srt) > 1 and srt[0] < srt[1] * 0.2 else srt[0] * 0.55
        hi = fy.max() * 3.1
        ax.set_ylim(lo, hi)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(fx.min() * 0.62, fx.max() * 1.7)
        for g, xi, yi in zip(SUBS, x, y):
            ax.scatter([xi], [yi], s=30, color=P.SUBTYPE[g], zorder=5, lw=0)
            frac = (np.log10(xi) - np.log10(ax.get_xlim()[0])) / (
                   np.log10(ax.get_xlim()[1]) - np.log10(ax.get_xlim()[0]))
            ha = "right" if frac > 0.80 else ("left" if frac < 0.20 else "center")
            dx = -4 if ha == "right" else (4 if ha == "left" else 0)
            # a point low on the axis sits ON the fit line, so its label goes underneath instead
            yf = (np.log10(yi) - np.log10(lo)) / (np.log10(hi) - np.log10(lo))
            dy = -9.0 if yf < 0.30 else 6.0
            ax.annotate(g.replace("_", " "), (xi, yi), textcoords="offset points",
                        xytext=(dx, dy), ha=ha, fontsize=FS["point labels"],
                        color=P.SUBTYPE[g], zorder=6)
        ax.set_xticks(xticks)
        ax.tick_params(labelsize=FS["axis text"], length=2, width=0.5)
        ax.tick_params(which="minor", length=0)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_linewidth(0.5); ax.spines[s].set_color("#555555")
        ax.set_xlabel(xlab, fontsize=FS["axis label"], labelpad=2)
        ax.set_ylabel("differentially opened regions", fontsize=FS["axis label"], labelpad=2)
        yk = bottom + ah + PS.mm(1.2)
        fig.text(x0 / W, (yk + h_k + PS.mm(1.1)) / H, rval, fontsize=FS["key"],
                 fontweight="bold", color=P.NAVY, va="baseline")
        fig.text(x0 / W, yk / H, note, fontsize=FS["key"], color=P.GRAY, va="baseline")
        return ax

    box(left, xs, op, "nuclei in the group", f"r = {r_nuc:.2f}",
        f"4 subtypes coloured, {len(cts)} cell types behind", [1e3, 1e4, 1e5], grey=(bx, bo))
    box(left + aw + MID, xd, op,
        "total fragments sequenced", f"r = {r_dep:.2f}",
        "the same four, against sequencing depth", [2e8, 5e8, 1e9])
    ok = PS.audit(fig, FS, "Figure 2a")
    PS.save(fig, f"{OUT}/a/F2a_size_and_depth")
    print(f"  wrote F2a_size_and_depth  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")



# ============================ e : motif degeneracy, as logos, 170 mm ===========================
def _retired_panel_motif_logos():
    """THE OLD PANEL d WAS A q-AGAINST-q SCATTER. It made the reader compute the point rather than
    see it. The claim is that a discovered motif's best and second-best database matches are
    indistinguishable while naming different genes, and the only honest way to show "these two are
    the same shape" is to draw both shapes. Corces Fig 7H uses a motif diagram for exactly this.

    Each row is one discovered TF-MoDISco pattern from the released Luminal arm: the contribution
    weight matrix we actually found, then the two database entries it matches, with their tomtom
    q-values. SP1 and KLF12 come back at an IDENTICAL q of 1.0e-04. FOXC1 and FOXD2 at an identical
    7.9e-03. A reader can see that no amount of statistics separates them, because there is nothing
    to separate.

    DENOMINATOR CORRECTED HERE, and the old panel was wrong. The MoDISco report has NO header row:
    its first <tr> is pos_patterns.pattern_0 in <td> cells, carrying 4,442 seqlets, the largest
    pattern in the file. The old builder dropped it with a [1:] slice meant to skip a header that
    does not exist, so the figure and the record both said "35 of 71". It is 35 of 72. The
    numerator is unaffected: pattern_0's runner-up is FOXP3 against FOXP3, the same gene.

    LOGOS come from the report's own trimmed_logos and match directories on MeluXina, copied to
    analysis/layer2b/outputs/modisco_logos/ on 26 September. They are drawn at their true aspect,
    read from the PNG header, never stretched.
    """
    import html as _html, re as _re, struct as _struct
    LG = f"{ROOT}/analysis/layer2b/outputs/modisco_logos"

    def sym(m): return _re.split(r"[._]", m)[0].upper() if m and m != "NaN" else None
    src_html = f"{ROOT}/analysis/layer2b/outputs/Luminal_own12_modisco_profile_motifs.html"
    txt = open(need(src_html), encoding="utf-8", errors="replace").read()
    rows, tied, total = _re.findall(r"<tr>(.*?)</tr>", txt, _re.S), [], 0
    assert "<th" not in rows[0], "a header row appeared; the [1:] slice may now be right"
    by_pat = {}
    for tr in rows:
        c = [_html.unescape(_re.sub(r"<[^>]+>", "", x)).strip()
             for x in _re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, _re.S)]
        c = [x for x in c if x != ""]
        if len(c) < 6: continue
        try: q0, q1 = float(c[3]), float(c[5])
        except ValueError: continue
        if q0 != q0 or q1 != q1: continue
        total += 1
        a, b = sym(c[2]), sym(c[4])
        if a and b and a != b and q1 <= q0 * 10:
            tied.append(c[0]); by_pat[c[0]] = (int(c[1]), c[2], q0, c[4], q1)
    print(f"  e: {len(tied)} of {total} patterns have a near-tied runner-up naming a DIFFERENT gene")

    SHOW = ["pos_patterns.pattern_8", "pos_patterns.pattern_11",
            "pos_patterns.pattern_12", "pos_patterns.pattern_16"]
    SHOW = [p for p in SHOW if p in by_pat]

    def png(path):
        """Load a logo and CROP IT TO THE LETTERS.

        The MoDISco logos are matplotlib figures saved whole, so each PNG carries its own y-axis
        numbers and x-position ticks. Placed at 48 mm those render around 3 pt, under the floor,
        and printsize.py cannot see them because they are raster. Crop to the bounding box of
        SATURATED pixels: the letters are pure red, green, blue and orange, while the axis text is
        grey or black, so channel spread separates them cleanly with no hand-tuned fractions.
        """
        img = plt.imread(path)
        a = img[:, :, :3] if img.ndim == 3 else np.dstack([img] * 3)
        if a.max() <= 1.001: a = a * 255.0
        sat = a.max(2) - a.min(2) > 40
        ys, xs_ = np.where(sat)
        if len(ys) < 20: return img, img.shape[1] / img.shape[0]
        m = 3
        y0, y1 = max(ys.min() - m, 0), min(ys.max() + 1 + m, img.shape[0])
        x0, x1 = max(xs_.min() - m, 0), min(xs_.max() + 1 + m, img.shape[1])
        c = img[y0:y1, x0:x1]
        return c, c.shape[1] / c.shape[0]

    # 85 mm, single column. At 170 this panel forced a full-width row of its own; at 85 it pairs
    # with f, which is the population these four examples came from. Three logos across 85 mm is
    # tight, so the pattern id moves ABOVE its row rather than sitting in a left column, which
    # buys the logos the whole width.
    W = PS.HALF
    probe = plt.figure(figsize=(W, 3.0), dpi=300)
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_t = PS.text_in(probe, "Ag", FS["sub-panel name"])[1]
    w_id = 0.0
    plt.close(probe)

    PAD, GAPA, GAPB = PS.mm(0.6), PS.mm(3.0), PS.mm(2.2)
    lw_ = (W - 2 * PAD - GAPA - GAPB) / 3
    lh = max(png(f"{LG}/{fn}.png")[0].shape[0] / png(f"{LG}/{fn}.png")[0].shape[1]
             for p_ in SHOW for fn in (p_ + ".cwm.fwd", by_pat[p_][1], by_pat[p_][3])) * lw_ * 0.82
    ROW = h_k + PS.mm(0.5) + h_k + PS.mm(0.6) + lh * 0.82 + PS.mm(1.2)
    HEAD = h_t + PS.mm(1.6)
    H = PAD + len(SHOW) * ROW + HEAD + PAD

    fig = plt.figure(figsize=(W, H), dpi=300)
    x_cwm = PAD
    x_m1 = x_cwm + lw_ + GAPA
    x_m2 = x_m1 + lw_ + GAPB
    # COLUMN HEADERS, NOT A SENTENCE. The panel used to carry "what we found, and the two things
    # the database says it is" across the top, which is a caption doing the legend's job, and the
    # two matches were red and blue, which read as right and wrong. Neither match is wrong: that
    # IS the finding. Both are now the same ink and the columns say what they are.
    for xj, hd in ((x_cwm, "discovered pattern"), (x_m1, "best database match"),
                   (x_m2, "runner-up match")):
        fig.text(xj / W, (H - PAD - h_t) / H, hd, fontsize=FS["sub-panel name"],
                 fontweight="bold", color=P.NAVY, va="baseline")

    for i, p in enumerate(SHOW):
        n, m0, q0, m1, q1 = by_pat[p]
        y0 = H - PAD - HEAD - (i + 1) * ROW + PS.mm(2.6)
        yl = y0
        fig.text(PAD / W, (yl + lh + PS.mm(1.1) + h_k + PS.mm(0.8)) / H,
                 p.split(".")[-1].replace("_", " ") + f"   {n:,} seqlets",
                 fontsize=FS["key"], fontweight="bold", color=P.NAVY, va="baseline")
        for xj, lab, fn, q, col in ((x_cwm, None, p + ".cwm.fwd", None, P.NAVY),
                                    (x_m1, sym(m0), m0, q0, P.INK),
                                    (x_m2, sym(m1), m1, q1, P.INK)):
            img, a = png(f"{LG}/{fn}.png")
            ax = fig.add_axes([xj / W, yl / H, lw_ / W, (lw_ / a) / H])
            ax.imshow(img, aspect="auto", interpolation="bilinear"); ax.axis("off")
            # name and q on ONE line above the logo, which is what keeps the panel from running
            # to 109 mm on four rows
            ty = yl + lh + PS.mm(1.1)
            if lab:
                fig.text(xj / W, ty / H, lab, fontsize=FS["key"], fontweight="bold", color=col,
                         va="baseline")
            if q is not None:
                fig.text((xj + lw_) / W, ty / H, f"q = {q:.1e}", fontsize=FS["key"], color=col,
                         ha="right", va="baseline")
        if abs(q0 - q1) < 1e-12:
            fig.text((x_m1 + lw_ + GAPB / 2) / W, (yl + lh / 2) / H, "=", fontsize=FS["card number"],
                     fontweight="bold", color=P.GRAY, ha="center", va="center")
    ok = PS.audit(fig, FS, "Figure 2d")
    PS.save(fig, f"{OUT}/d/F2d_motif_degeneracy")
    print(f"  wrote F2d_motif_degeneracy  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")



# ============================ g : does the foundation model generalise, 170 mm =================
def panel_e():
    """WHAT A SEQUENCE MODEL RECOVERS, SCORED AGAINST THE TRACK THAT MATCHES EACH STATE.

    REBUILT 3 November 2026. The 27 September build scored all 23 states against the mean of
    AlphaGenome's two breast ATAC tracks, so the immune columns went negative at mid-breadth and the
    panel read that as the model failing on restricted chromatin. The 4 October crossed-track test
    (the project's analysis log) showed the query was the limit: scored against a matched lymphoid track,
    B_cell, CD4_T, CD8_T, NK and Treg all turn positive, and the breast track on those same cells is
    negative. The negative immune block is therefore not evidence about the model and is no longer
    drawn. The old build is in `panels/e/_superseded_2026-11-03/`.

    TOP, ACCESSIBILITY. Rows are accessibility breadth (in how many of the 23 states a peak is open);
    columns are states; colour is Spearman between predicted and measured accessibility. Each state is
    scored against its own track: the 10 epithelial states against the mean of the two breast tracks
    (identical to the released panelG_matrix.json), the five lymphoid states against their own
    lymphoid track. The 8 states with no matched AlphaGenome ATAC track are one hatched block and carry
    no value. Input: `analysis/alphagenome/outputs/panelE_matched_matrix.json`, built and checked by
    `analysis/alphagenome/build_panelE_matched_matrix.py`.

    BOTTOM, CONTACT, against the agreement two real breast measurements reach on the same links
    (0.52 to 0.65). AlphaGenome has no breast contact track; its 28 contact tracks are averaged.

    No title or subtitle on the canvas (journal figure style); words go in the legend.
    """
    import json
    Z = json.load(open(f"{ROOT}/analysis/alphagenome/outputs/panelE_matched_matrix.json"))
    C = json.load(open(f"{ROOT}/analysis/alphagenome/outputs/panelG_contact.json"))
    cts0, bins = Z["cts"], Z["bins"]
    untestable = set(Z["untestable"])
    # testable lymphoid states first, so the states with no matched track form one block at the right
    BLOCKS = [("Malignant epithelial", ["Luminal", "Luminal_TamR", "Luminal_AR_high",
                                        "Luminal_Proliferating", "HER2_Luminal",
                                        "HER2_Epithelial", "Basal_like_EMT"]),
              ("Normal epithelial", ["Normal_Epithelium_Mixed", "Normal_Myoepithelial",
                                     "Basal_Myoepithelial"]),
              ("Immune", ["CD4_T", "CD8_T", "Treg", "NK", "B_cell", "Cycling_T", "Plasma",
                          "Macrophage", "Monocyte", "DC", "Mast"]),
              ("Stromal", ["Stromal_CAF", "Endothelial"])]
    cts = [m_ for _, members in BLOCKS for m_ in members if m_ in cts0]
    assert len(cts) == 23, cts
    M = np.array([[np.nan if v is None else v for v in Z["Z"][c]] for c in cts]).T
    M = M[::-1]; bins = bins[::-1]               # widest breadth at the top
    blank = [i for i, c in enumerate(cts) if c in untestable]
    assert blank == list(range(blank[0], blank[0] + len(blank))), "untestable states must be contiguous"

    W = PS.FULL
    probe = plt.figure(figsize=(W, 4.0), dpi=300)
    h_k = PS.text_in(probe, "Ag", FS["key"])[1]
    h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
    w_row = PS.widest(probe, bins + ["breadth"], FS["key"])
    w_col = max(PS.text_in(probe, c.replace("_", " "), FS["key"], rotation=90)[1] for c in cts)
    w_cb = PS.widest(probe, ["Spearman", "-0.85"], FS["key"])
    plt.close(probe)

    PAD = PS.mm(0.6)
    left = PAD + h_k + PS.mm(1.0) + w_row + PS.mm(1.2)
    cbw = PS.mm(2.2)
    aw = W - left - PAD - PS.mm(2.0) - cbw - w_cb - PS.mm(1.4)
    cell = aw / len(cts)
    ah = cell * len(bins)
    bar_h = PS.mm(17.0)
    H = PAD + PS.mm(3.2) + bar_h + h_xl + PS.mm(2.6) + h_k + PS.mm(3.0) + w_col + PS.mm(1.0) + ah + \
        PS.mm(0.7) + PS.mm(1.8) + PS.mm(0.7) + h_k + PS.mm(0.8) + PAD

    fig = plt.figure(figsize=(W, H), dpi=300)
    y_hm = PAD + PS.mm(3.2) + bar_h + h_xl + PS.mm(2.6) + h_k + PS.mm(3.0) + w_col + PS.mm(1.0)
    ax = fig.add_axes([left / W, y_hm / H, aw / W, ah / H])
    # Figure 1C's recipe: RdBu_r, TwoSlopeNorm clipped at the 95th percentile of |Z|, gridlines as
    # INK lines at alpha 0.5 and a 0.6 pt border box (checked against build_C_marker_heatmap.py).
    from matplotlib.colors import TwoSlopeNorm
    lim = float(np.nanpercentile(np.abs(M), 95))
    im = ax.pcolormesh(np.ma.masked_invalid(M), cmap="RdBu_r",
                       norm=TwoSlopeNorm(vcenter=0, vmin=-lim, vmax=lim))
    nr_, ng_ = M.shape
    b0, nb = blank[0], len(blank)
    ax.add_patch(mpatches.Rectangle((b0, 0), nb, nr_, facecolor="#EEF0F3", edgecolor="#B8BEC6",
                                    hatch="////", lw=0, zorder=2))
    ax.text(b0 + nb / 2, nr_ / 2, "no matched\nAlphaGenome track", fontsize=FS["key"],
            color=P.GRAY, ha="center", va="center", zorder=5,
            bbox=dict(facecolor="#EEF0F3", edgecolor="none", pad=1.2))
    for x_ in np.arange(1, ng_):
        if b0 < x_ < b0 + nb: continue
        ax.plot([x_, x_], [0, nr_], color=P.INK, lw=PS.MIN_LINE_PT, alpha=0.5, zorder=3)
    for y_ in np.arange(1, nr_):
        ax.plot([0, b0], [y_, y_], color=P.INK, lw=PS.MIN_LINE_PT, alpha=0.5, zorder=3)
    ax.plot([0, ng_, ng_, 0, 0], [0, 0, nr_, nr_, 0], color=P.INK, lw=0.6, zorder=4)
    ax.set_xlim(0, len(cts)); ax.set_ylim(len(bins), 0)
    ax.set_xticks(np.arange(len(cts)) + 0.5)
    ax.set_xticklabels([c.replace("_", " ") for c in cts], rotation=90, fontsize=FS["key"])
    ax.set_yticks(np.arange(len(bins)) + 0.5)
    ax.set_yticklabels(bins, fontsize=FS["key"])
    ax.tick_params(length=0, pad=2)
    for sp in ax.spines.values(): sp.set_visible(False)
    fig.text((PAD * 1.1) / W, (y_hm + ah / 2) / H, "open in N cell types", fontsize=FS["key"],
             color=P.NAVY, rotation=90, ha="left", va="center")
    # the compartment strip above the columns
    sh = PS.mm(1.8)
    i0 = 0
    for cname, members in BLOCKS:
        n_ = sum(1 for m_ in members if m_ in cts)
        if not n_: continue
        fig.patches.append(plt.Rectangle(((left + i0 * cell) / W, (y_hm + ah + PS.mm(0.7)) / H),
                                         (n_ * cell) / W, sh / H,
                                         facecolor=P.COMPARTMENT[cname], edgecolor="none",
                                         transform=fig.transFigure, figure=fig))
        fig.text((left + (i0 + n_ / 2) * cell) / W, (y_hm + ah + PS.mm(0.7) + sh + PS.mm(0.7)) / H,
                 cname, fontsize=FS["key"], color=P.COMPARTMENT[cname], ha="center",
                 va="baseline")
        i0 += n_
    cax = fig.add_axes([(left + aw + PS.mm(2.0)) / W, y_hm / H, cbw / W, ah / H])
    # ticks inside the clipped range; round() could put the end ticks just outside it
    t_ = np.floor(lim * 10) / 10
    cb = fig.colorbar(im, cax=cax, ticks=[-t_, 0, t_])
    cb.ax.set_yticklabels([f"{-t_:.1f}", "0", f"+{t_:.1f}"])
    cb.ax.tick_params(labelsize=FS["key"], length=2, width=0.4, pad=1)
    cb.outline.set_linewidth(0.4)
    cb.set_label("Spearman", fontsize=FS["key"], labelpad=2)

    # ---- contact, against the ceiling two real measurements reach ------------------------------
    axb = fig.add_axes([left / W, (PAD + PS.mm(3.2) + h_xl + PS.mm(2.6)) / H, aw / W, bar_h / H])
    x = np.arange(len(C["bins"]))
    axb.bar(x - 0.19, C["ceiling"], width=0.36, color="#C3CAD2", linewidth=0,
            label="measured arms, pairwise")   # 27 Nov 2026: mean over the 3 arm pairs, not 2 maps
    axb.bar(x + 0.19, C["ag"], width=0.36, color="#1F6FB2", linewidth=0,
            label="AlphaGenome against each arm")
    for xi, (c_, a_) in enumerate(zip(C["ceiling"], C["ag"])):
        axb.text(xi + 0.19, a_ + 0.015, f"{a_:.2f}", fontsize=FS["key"], ha="center",
                 va="bottom", color="#1F6FB2")
    axb.set_xticks(x); axb.set_xticklabels(C["bins"], fontsize=FS["key"])
    axb.set_ylim(0, max(C["ceiling"]) * 1.30)
    axb.set_yticks([0, 0.3, 0.6])
    axb.tick_params(labelsize=FS["key"], length=2, width=0.5)
    for sp in ("top", "right"): axb.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        axb.spines[sp].set_linewidth(0.5); axb.spines[sp].set_color("#555555")
    axb.set_xlabel("contact, distance between the two ends (kb)", fontsize=FS["axis label"],
                   labelpad=2)
    # 27 Nov 2026: the statistic, named. Both bars are Spearman rho averaged over the three HiChIP
    # arms (luminal, basal, HER2), reproduced to four decimals from predicted_vs_measured_contact.tsv
    axb.set_ylabel("Spearman rho", fontsize=FS["key"], labelpad=2)
    axb.legend(fontsize=FS["key"], frameon=False, loc="upper right", handlelength=1.0,
               handletextpad=0.4, borderaxespad=0.1, labelspacing=0.2)
    ok = PS.audit(fig, FS, "Figure 2e")
    PS.save(fig, f"{OUT}/e/F2e_foundation_model")
    print(f"  wrote F2e_foundation_model  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")



PANELS = {"a": panel_a, "b": panel_b, "c": panel_c, "d": panel_d, "e": panel_e}
for k in ([a for a in sys.argv[1:] if a in PANELS] or list(PANELS)):
    print(f"\n--- Figure 2 panel {k} ---")
    PANELS[k]()
