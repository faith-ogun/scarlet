#!/usr/bin/env python3
"""Builds panels of Figure S1 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, sys, collections
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import scarlet_palette as P
import printsize as PS

mpl.rcParams.update(PS.RC)
mpl.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "sans",
                     "mathtext.it": "sans:italic", "mathtext.default": "regular"})
OUTDIR = os.environ.get("S1E_OUT", os.path.dirname(os.path.abspath(__file__)) + "/panels")  # 27 Nov 2026
FS = {"cell type names": 7.0, "axis text": 7.0, "axis label": 8.0, "key": 7.0, "value": 7.0,
      "sub-panel name": 7.5}
# Both panels are half-width so they tile flush beside each other, as c and d do. Override for
# a one-off wider render with S1EF_WIDTH_MM; the default is the only size the composite uses.
W_MM = float(os.environ.get("S1EF_WIDTH_MM", PS.HALF_MM))

GLOBAL_CEILING = 3.077        # DECISION_ilisi_stop_chasing section 2, on the 511,503 analysis set

rows = list(csv.DictReader(open(f"{ROOT}/analysis/_shared/outputs/integration_lisi_v3_by_celltype.csv")))
rows.sort(key=lambda r: -float(r["ceiling"]))
print(f"  left: {len(rows)} cell types, ceilings "
      f"{min(float(r['ceiling']) for r in rows):.2f} to {max(float(r['ceiling']) for r in rows):.2f}")
at1 = sum(1 for r in rows if abs(float(r["median_iLISI"]) - 1.0) < 1e-9)
print(f"        {at1} of {len(rows)} at a median iLISI of exactly 1.000; "
      f"exceptions: {[r['celltype'] for r in rows if abs(float(r['median_iLISI'])-1)>1e-9]}")

# ALL FOUR ARE ORIENTED SO THAT HIGHER IS BETTER, which is why the axis can carry one direction.
# The bio pair should stay high, meaning integration did not destroy cell identity; the batch pair
# should rise, meaning cohort structure was removed. The tag is printed beside each metric so the
# reader does not have to know which is which.
MET = [("graph connectivity", "graph_connectivity", "bio"),
       ("isolated-label F1", "isolated_label_f1", "bio"),
       ("batch ASW", "batch_asw", "batch"),
       ("batch variance removed", "pcr_comparison_vs_unintegrated", "batch")]
# "batch variance removed" is scIB's (PCR_pre - PCR_post) / PCR_pre, defined RELATIVE to the
# unintegrated arm, so unintegrated is 0 by construction rather than by measurement. A bar of zero
# length leaving a floating "0.000" reads as a failed measurement, which it is not. That cell is
# drawn as a grey tick marked "reference" instead.
BASELINE = {("unintegrated", "pcr_comparison_vs_unintegrated")}
ARMS = [("unintegrated", "unintegrated", "#9CA3AF"),
        ("Harmony θ = 2", "harmony_t2", "#C8102E"),
        ("PeakVI", "peakvi", "#1F6FB2")]
sc = collections.defaultdict(dict)
for r in csv.DictReader(open(f"{ROOT}/analysis/_shared/outputs/integration_scib_metrics.csv")):
    sc[(r["stage"], r["arm"])][r["metric"]] = float(r["value"])
STAGE, N_SUB = "stage2", 109371
for _, key, _ in MET:
    print(f"  right: {key:34} " + "  ".join(
        f"{lab} {sc[(STAGE, arm)].get(key, 0.0):.3f}" for lab, arm, _ in ARMS))

W = PS.mm(W_MM)
probe = plt.figure(figsize=(W, 4.0), dpi=300)
names = [r["celltype"].replace("_", " ") for r in rows]
w_ct = PS.widest(probe, names, FS["cell type names"])
w_pct = PS.widest(probe, ["100%"], FS["value"])
w_met = max(PS.widest(probe, [m for m, _, _ in MET], FS["axis text"]),
            PS.widest(probe, ["batch"], FS["key"]))
h_k = PS.text_in(probe, "Ag", FS["key"])[1]
h_t = PS.text_in(probe, "Ag", FS["sub-panel name"])[1]
h_xl = PS.text_in(probe, "Ag", FS["axis label"])[1]
h_tk = PS.text_in(probe, "0", FS["axis text"])[1]
W_KEYTXT = {t: PS.text_in(probe, t, FS["key"])[0]
            for t in ["observed median", "composition ceiling"] + [a for a, _, _ in ARMS]}
plt.close(probe)

PAD = PS.mm(0.6)
KEYGAP, KEYROWP = PS.mm(2.0), h_k + PS.mm(1.0)
HEAD = h_t + h_k + PS.mm(2.6)
CMAX = 3.2


def wrap_key(items, avail, gap):
    """Greedy wrap of a swatch-plus-label key into `avail` inches. Returns rows of (item, x)."""
    out, cur, x = [], [], 0.0
    for it in items:
        need = PS.mm(2.6) + W_KEYTXT[it[0]] + gap
        if cur and x + need - gap > avail: out.append(cur); cur, x = [], 0.0
        cur.append((it, x)); x += need
    if cur: out.append(cur)
    return out


def headings(fig, W, H, bottom, ah, bold, grey):
    """The bold factual line and its grey subline above a panel, the pattern c and d already use.
    The grey line states the n. It was lost in an edit once; without it the panel states no n."""
    fig.text(PAD / W, (bottom + ah + PS.mm(1.8) + h_t) / H, bold,
             fontsize=FS["sub-panel name"], fontweight="bold", color="#1A2744", va="baseline")
    fig.text(PAD / W, (bottom + ah + PS.mm(1.8)) / H, grey,
             fontsize=FS["key"], color=P.GRAY, va="baseline")


# ============================ e : iLISI against each cell type's own ceiling ====================
def panel_e():
    left = PAD + w_ct + PS.mm(1.0)
    aw = W - left - w_pct - PS.mm(1.5) - PAD
    ah = PS.mm(3.05) * len(rows)
    KEY = wrap_key([("observed median", None, None), ("composition ceiling", None, None)],
                   W - 2 * PAD, PS.mm(4.0))
    bottom = PAD + len(KEY) * KEYROWP + KEYGAP + h_xl + PS.mm(1.2) + h_tk + PS.mm(1.4)
    H = bottom + ah + HEAD + PAD

    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    for i, r in enumerate(rows):
        ceil, obs = float(r["ceiling"]), float(r["median_iLISI"])
        ax.plot([obs, ceil], [i, i], color="#DCE0E6", lw=1.6, solid_capstyle="round", zorder=1)
        ax.scatter([ceil], [i], s=11, facecolors="white", edgecolors="#6B7280", linewidths=0.7,
                   zorder=3)
        ax.scatter([obs], [i], s=13, c="#C8102E", linewidths=0, zorder=4)
        ax.text(CMAX + 0.06, i, f"{float(r['pct_of_ceiling']):.0f}%", fontsize=FS["value"],
                va="center", ha="left", color=P.GRAY, clip_on=False)
    ax.axvline(GLOBAL_CEILING, color="#6B7280", lw=0.6, ls=(0, (2.5, 1.5)), zorder=2)
    ax.text(GLOBAL_CEILING - 0.05, -1.15, f"atlas-wide ceiling {GLOBAL_CEILING:.3f}",
            fontsize=FS["key"], color="#6B7280", ha="right", va="center", clip_on=False)
    ax.set_xlim(0.95, CMAX); ax.set_xticks([1, 2, 3])
    ax.set_ylim(len(rows) - 0.4, -1.6)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(names, fontsize=FS["cell type names"])
    ax.tick_params(labelsize=FS["axis text"], length=2, width=0.5)
    ax.tick_params(axis="y", length=0, pad=3)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.5); ax.spines["bottom"].set_color("#555555")
    ax.set_xlabel("median iLISI", fontsize=FS["axis label"], labelpad=2)

    headings(fig, W, H, bottom, ah, "per cell type, against its own ceiling",
             f"{len(rows)} cell types, {at1} at a median of exactly 1.000")

    ytop = PAD + len(KEY) * KEYROWP - h_k
    for ri, row in enumerate(KEY):
        for (txt, _, _), dx in row:
            cx, cy = (PAD + dx + PS.mm(0.9)) / W, (ytop - ri * KEYROWP + h_k * 0.30) / H
            filled = txt.startswith("observed")
            fig.patches.append(plt.Circle((cx, cy), PS.mm(0.7) / W,
                                          facecolor="#C8102E" if filled else "white",
                                          edgecolor="none" if filled else "#6B7280",
                                          linewidth=0 if filled else 0.7,
                                          transform=fig.transFigure, figure=fig))
            fig.text((PAD + dx + PS.mm(2.6)) / W, (ytop - ri * KEYROWP + h_k * 0.16) / H, txt,
                     fontsize=FS["key"], color="#1F1F1F", va="baseline")

    os.makedirs(f"{OUTDIR}/e", exist_ok=True)
    ok = PS.audit(fig, FS, "Figure S1e")
    PS.save(fig, f"{OUTDIR}/e/S1e_ilisi_vs_ceiling")
    print(f"  wrote S1e_ilisi_vs_ceiling  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


# ============================ f : composition-robust scIB metrics ===============================
def panel_f():
    left = PAD + w_met + PS.mm(1.5)
    aw = W - left - PAD - PS.mm(2.0)
    # HEIGHT LOCKED TO e, same expression, so the two panels stay the same height side by side and
    # the row has no hole under f. Four metrics over e's 23 rows means a tall row each, which is
    # why the group span below is narrowed: without that the bars would grow with the panel and
    # read as slabs.
    ah = PS.mm(3.05) * len(rows)
    KEY = wrap_key([(a, arm, col) for a, arm, col in ARMS], W - 2 * PAD, PS.mm(3.2))
    bottom = PAD + len(KEY) * KEYROWP + KEYGAP + h_xl + PS.mm(1.2) + h_tk + PS.mm(1.4)
    H = bottom + ah + HEAD + PAD

    fig = plt.figure(figsize=(W, H), dpi=300)
    ax = fig.add_axes([left / W, bottom / H, aw / W, ah / H])
    # The group spans two thirds of its row so the three arms spread out instead of huddling in
    # the middle of a tall row, and the bars are filled to half their slot so they stay thin while
    # doing it. Thickness times spread, not one or the other.
    nb = len(ARMS); bh = 0.66 / nb
    for mi, (mlab, key, kind) in enumerate(MET):
        for ai, (alab, arm, col) in enumerate(ARMS):
            v = sc[(STAGE, arm)].get(key, 0.0)
            y = mi + (ai - (nb - 1) / 2) * bh
            if (arm, key) in BASELINE:
                ax.plot([0.004] * 2, [y - bh * 0.25, y + bh * 0.25], color=col, lw=1.6,
                        solid_capstyle="butt")
                ax.text(0.018, y, "reference", fontsize=FS["value"], va="center", color=col,
                        style="italic")
                continue
            ax.barh(y, v, height=bh * 0.50, color=col, linewidth=0)
            ax.text(v + 0.012, y, f"{v:.3f}", fontsize=FS["value"], va="center", color=col)
    ax.set_yticks(range(len(MET)))
    ax.set_yticklabels([m for m, _, _ in MET], fontsize=FS["axis text"])
    for mi, (_, _, kind) in enumerate(MET):
        ax.text(-0.012, mi + 0.30, kind, fontsize=FS["key"], color=P.GRAY, ha="right", va="center",
                transform=ax.get_yaxis_transform(), clip_on=False)
    ax.set_ylim(len(MET) - 0.5, -0.5)
    # room at the right for the value labels, which ran off a hard 0-to-1 limit
    ax.set_xlim(0, 1.17); ax.set_xticks([0, 0.5, 1.0])
    ax.tick_params(labelsize=FS["axis text"], length=2, width=0.5)
    ax.tick_params(axis="y", length=0, pad=3)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.5); ax.spines["bottom"].set_color("#555555")
    ax.set_xlabel("score; higher is better for all four", fontsize=FS["axis label"], labelpad=2)

    headings(fig, W, H, bottom, ah, "composition-robust metrics", f"{N_SUB:,} nuclei, balanced")

    ytop = PAD + len(KEY) * KEYROWP - h_k
    for ri, row in enumerate(KEY):
        for (txt, _, col), dx in row:
            fig.patches.append(plt.Rectangle(((PAD + dx) / W,
                                              (ytop - ri * KEYROWP + h_k * 0.22) / H),
                                             PS.mm(1.7) / W, (h_k * 0.46) / H, facecolor=col,
                                             edgecolor="none", transform=fig.transFigure, figure=fig))
            fig.text((PAD + dx + PS.mm(2.6)) / W, (ytop - ri * KEYROWP + h_k * 0.16) / H, txt,
                     fontsize=FS["key"], color="#1F1F1F", va="baseline")

    os.makedirs(f"{OUTDIR}/f", exist_ok=True)
    ok = PS.audit(fig, FS, "Figure S1f")
    PS.save(fig, f"{OUTDIR}/f/S1f_scib_metrics")
    print(f"  wrote S1f_scib_metrics  {W*PS.MM:.0f} x {H*PS.MM:.0f} mm  "
          f"floor {'OK' if ok else 'BREACHED'}")


PANELS = {"e": panel_e, "f": panel_f}
if __name__ == "__main__":
    want = [a for a in sys.argv[1:] if a in PANELS] or list(PANELS)
    for k in want:
        PANELS[k]()
