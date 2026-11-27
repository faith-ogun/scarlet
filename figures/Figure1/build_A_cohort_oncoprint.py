#!/usr/bin/env python3
"""Builds panels of Figure 1 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, sys
from collections import Counter
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import scarlet_palette as P
import printsize as PS

mpl.rcParams.update(PS.RC)
OUT = os.path.dirname(os.path.abspath(__file__))

FS = {"track labels": 7.0, "cohort names": 7.0, "cohort n": 7.0,
      "axis numbers": 7.0, "legend": 7.0, "legend titles": 7.0}
W_MM = float(os.environ.get("A_WIDTH_MM", PS.FULL_MM))

CURATED = "TissueType_curated__SEE_README_whitelist_is_source_of_truth"
HTAN_UNKNOWN = {"I_HT384B1", "T_HT384B1", "T_HT514B1", "T_HT517B1", "T_HT545B1"}
rows = list(csv.DictReader(open(f"{ROOT}/analysis/_shared/outputs/per_sample_metadata.csv")))
for r in rows:
    r["n"] = int(r["n_atlas"])
    cur = (r.get(CURATED) or "").strip()
    if cur: r["TissueType"] = cur
    elif r["TissueType"].strip() == "": r["TissueType"] = "Normal"
    if r["Subtype"] == "":
        r["Subtype"] = "Unknown" if r["Sample"] in HTAN_UNKNOWN else "Normal"

DS_ORDER = ["Kumegawa_2022","Fang_2024","Regner2025","BhatNakshatri_2024","HTAN_WUSTL","ENCODE_2021"]
DS_NAME  = {"Kumegawa_2022":"Kumegawa","Fang_2024":"Fang","Regner2025":"Regner",
            "BhatNakshatri_2024":"Bhat-Nakshatri","HTAN_WUSTL":"HTAN WUSTL","ENCODE_2021":"ENCODE"}
DS_COL   = {"Kumegawa_2022":"Kumegawa_2022","Fang_2024":"Fang_2024","Regner2025":"Regner_2025",
            "BhatNakshatri_2024":"BhatNakshatri_2024","HTAN_WUSTL":"HTAN_WUSTL",
            "ENCODE_2021":"ENCODE_Zhang"}
SUB_ORDER = {"Normal":0,"Luminal":1,"Luminal_TamR":2,"Luminal-HER2":3,"HER2":4,"Basal":5,"Unknown":6}
TIS_ORDER = {"Normal":0,"Tumour":1,"Unknown":2}
SUBN = {"Luminal_TamR":"Luminal TamR"}
rows.sort(key=lambda r: (DS_ORDER.index(r["Dataset"]), TIS_ORDER[r["TissueType"]],
                         SUB_ORDER[r["Subtype"]], -r["n"]))
N    = len(rows)
nmax = max(r["n"] for r in rows)
ntot = sum(r["n"] for r in rows)
subc, tisc, plac = (Counter(r[k] for r in rows) for k in ("Subtype", "TissueType", "Platform"))
print(f"{N} samples, {ntot:,} nuclei, largest sample {nmax:,}")
print("  subtype ", dict(subc)); print("  tissue  ", dict(tisc)); print("  platform", dict(plac))

LEGENDS = [("Subtype",  [(SUBN.get(k, k), P.SUBTYPE[k], subc[k])
                         for k in SUB_ORDER if subc.get(k)]),
           ("Tissue",   [(k, P.TISSUE[k], tisc[k]) for k in TIS_ORDER if tisc.get(k)]),
           ("Platform", [(k.replace("_", " "), P.PLATFORM[k], plac[k])
                         for k in P.PLATFORM if plac.get(k)])]

# ---- measure everything the layout has to hold ------------------------------------------------
W = PS.mm(W_MM)
probe = plt.figure(figsize=(W, 3.0), dpi=300)
TRACKS = ["Nuclei", "Subtype", "Tissue", "Platform"]
w_rowlab = PS.widest(probe, TRACKS, FS["track labels"], weight="bold")
w_grid   = PS.widest(probe, ["15k"], FS["axis numbers"])
h_line   = PS.text_in(probe, "Ag", FS["cohort names"])[1]
W_DSNAME = {k: PS.text_in(probe, v, FS["cohort names"], weight="bold")[0]
            for k, v in DS_NAME.items()}
W_DSN    = {k: PS.text_in(probe, f"n={n}", FS["cohort n"])[0]
            for k, n in [(d, 99) for d in DS_NAME]}
h_leg    = PS.text_in(probe, "Ag", FS["legend"])[1]
w_legtit = PS.widest(probe, [t for t, _ in LEGENDS], FS["legend titles"], weight="bold")
ITEM_W   = {}
for title, items in LEGENDS:
    for lab, _, n in items:
        ITEM_W[(title, lab)] = PS.text_in(probe, f"{lab} {n}", FS["legend"])[0]
plt.close(probe)

PAD     = PS.mm(0.6)
SWATCH  = PS.mm(2.2)
GAPI    = PS.mm(3.2)                       # between legend items
left    = PAD + w_rowlab + PS.mm(1.0) + w_grid + PS.mm(0.8)
right   = PAD
plotw   = W - left - right
colw    = plotw / N
BARH    = PS.mm(13.0)                      # the nuclei bars
TRKH    = PS.mm(2.9)                       # each metadata track
TRKGAP  = PS.mm(0.35)
HEADH   = h_line * 2 + PS.mm(2.4)          # cohort name over its n, clear of the top gridline
LEGGAP  = PS.mm(2.2)

# wrap the legend to the page so it never runs off and never needs a separate block
lines, cur, curw = [], [], 0.0
for title, items in LEGENDS:
    need = w_legtit + PS.mm(1.4)
    if cur and curw + need > plotw: lines.append(cur); cur, curw = [], 0.0
    cur.append(("title", title, None)); curw += need
    for lab, col, n in items:
        iw = ITEM_W[(title, lab)]
        need = SWATCH + PS.mm(1.0) + iw + GAPI
        if curw + need > plotw: lines.append(cur); cur, curw = [], 0.0
        cur.append(("item", (lab, n, iw), col)); curw += need
    cur.append(("break", None, None)); curw = plotw + 1      # each family starts a new line
    lines.append(cur); cur, curw = [], 0.0
if cur: lines.append(cur)
lines = [l for l in lines if any(k != "break" for k, _, _ in l)]

legh = len(lines) * (h_leg + PS.mm(1.1))
H = PAD + legh + LEGGAP + 3 * TRKH + 2 * TRKGAP + PS.mm(1.0) + BARH + HEADH + PAD

ax_y = PAD + legh + LEGGAP
fig = plt.figure(figsize=(W, H), dpi=300)
ax = fig.add_axes([left / W, ax_y / H, plotw / W, (H - ax_y - PAD) / H])
ax.set_xlim(-0.5, N - 0.5); ax.set_ylim(0, H - ax_y - PAD); ax.axis("off")
U = 1.0                                     # the axes' y units are inches, so nothing is guessed

y_plat = 0.0
y_tis  = y_plat + TRKH + TRKGAP
y_sub  = y_tis + TRKH + TRKGAP
y_bar  = y_sub + TRKH + PS.mm(1.0)
y_head = y_bar + BARH + PS.mm(0.9)   # the cohort rule clear of the topmost gridline

for gv in (5000, 10000, 15000):
    if gv <= nmax:
        y = y_bar + BARH * gv / nmax
        ax.plot([-0.5, N - 0.5], [y, y], color="#D8DCE2", lw=0.4, zorder=1)
        ax.text(-0.5 - PS.mm(0.8) / colw, y, f"{gv//1000}k", fontsize=FS["axis numbers"],
                color=P.GRAY, va="center", ha="right", clip_on=False)

BW = 0.84
for i, r in enumerate(rows):
    x = i - BW / 2
    ax.add_patch(Rectangle((x, y_bar), BW, BARH * r["n"] / nmax,
                           facecolor=P.DATASET[DS_COL[r["Dataset"]]], edgecolor="none", zorder=3))
    for y0, col in ((y_sub, P.SUBTYPE[r["Subtype"]]), (y_tis, P.TISSUE[r["TissueType"]]),
                    (y_plat, P.PLATFORM[r["Platform"]])):
        ax.add_patch(Rectangle((x, y0), BW, TRKH, facecolor=col, edgecolor="white", lw=0.3))

i = 0
while i < N:
    ds = rows[i]["Dataset"]; j = i
    while j < N and rows[j]["Dataset"] == ds: j += 1
    x0, x1 = i - 0.5, j - 0.5
    ax.plot([x0 + 0.1, x1 - 0.1], [y_head + PS.mm(0.5)] * 2, color=P.DATASET[DS_COL[ds]],
            lw=2.0, solid_capstyle="butt", clip_on=False)
    # ENCODE is two samples wide, so a label centred on its span hangs off the page. Clamp each
    # label by ITS OWN measured half-width, separately: clamping "n=2" by the width of "ENCODE"
    # shoved it 1.9 columns left, over the white HTAN/ENCODE separator, which then painted out
    # half the 2. The colour rule still marks the true span either way.
    def clamp(w): 
        h = w / colw / 2
        return min(max((x0 + x1) / 2, -0.5 + h), N - 0.5 - h)
    cx = clamp(W_DSNAME[ds])
    ax.text(cx, y_head + PS.mm(1.3), DS_NAME[ds], fontsize=FS["cohort names"],
            color=P.NAVY, ha="center", va="bottom", fontweight="bold", clip_on=False, zorder=6)
    ax.text(clamp(W_DSN[ds]), y_head - PS.mm(1.2), f"n={j-i}", fontsize=FS["cohort n"],
            color=P.GRAY, ha="center", va="top", clip_on=False, zorder=6)
    if j < N:
        ax.plot([x1, x1], [0, y_bar + BARH], color="white", lw=1.2, zorder=4)
    i = j

for lab, yc in (("Nuclei", y_bar + BARH / 2), ("Subtype", y_sub + TRKH / 2),
                ("Tissue", y_tis + TRKH / 2), ("Platform", y_plat + TRKH / 2)):
    ax.text(-0.5 - (PS.mm(1.0) + w_grid + PS.mm(0.8)) / colw, yc, lab,
            fontsize=FS["track labels"], color=P.NAVY, va="center", ha="right",
            fontweight="bold", clip_on=False)

# ---- the wrapped legend, drawn straight onto the figure so it sits tight under the plot ---------
y = ax_y - LEGGAP - h_leg
for line in lines:
    x = left
    for kind, val, col in line:
        if kind == "title":
            fig.text(x / W, (y + h_leg * 0.18) / H, val, fontsize=FS["legend titles"],
                     color=P.NAVY, fontweight="bold", va="baseline")
            x += w_legtit + PS.mm(1.4)
        elif kind == "item":
            lab, n, iw = val
            fig.patches.append(Rectangle((x / W, (y + h_leg * 0.22) / H), SWATCH / W,
                                         (h_leg * 0.55) / H, facecolor=col, edgecolor="none",
                                         transform=fig.transFigure, figure=fig))
            fig.text((x + SWATCH + PS.mm(1.0)) / W, (y + h_leg * 0.18) / H, f"{lab} {n}",
                     fontsize=FS["legend"], color=P.INK, va="baseline")
            x += SWATCH + PS.mm(1.0) + iw + GAPI
    y -= h_leg + PS.mm(1.1)

ok = PS.audit(fig, FS, "Figure 1A")
print(f"      {N} columns at {colw*PS.MM:.2f} mm each")
PS.save(fig, f"{OUT}/A_cohort_oncoprint")
print(f"wrote A_cohort_oncoprint  {W*PS.MM:.1f} x {H*PS.MM:.1f} mm  floor {'OK' if ok else 'BREACHED'}")
