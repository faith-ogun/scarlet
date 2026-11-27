#!/usr/bin/env python3
"""Builds panels of Figure 1 (panels are relettered in the final figure files). Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import csv, os, re, sys, collections
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba

ROOT = "/path/to/scarlet"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scarlet_palette import DATASET, PLATFORM, INK, GRAY
import printsize as PS

mpl.rcParams.update(PS.RC)
OUT = os.path.dirname(os.path.abspath(__file__))
L1  = f"{ROOT}/analysis/layer1_accessibility"

FS = {"legend": 7.0, "sub-panel name": 7.5}
W_MM = float(os.environ.get("D_WIDTH_MM", PS.cols(2) * PS.MM))   # one of two across 170 mm
# calibrated against _run.R, geom_point(size=.18) over a cloud of about 165 mm, so panels B and
# D render at the same density whatever width they are built at
REF_DOT_MM, REF_CLOUD_MM = 0.18, 165.0

PLAT = {"Kumegawa_2022":"Bio-Rad_ddSEQ","ENCODE_Zhang":"sci-ATAC","Fang_2024":"10x_Chromium",
        "Regner_2025":"10x_Chromium","BhatNakshatri_2024":"10x_Chromium","HTAN_WUSTL":"10x_Chromium"}
def dataset_of(cell):
    p = cell.split("#")[0]
    if p.startswith("Regner_"): return "Regner_2025"
    if p.startswith(("I_HT", "T_HT")): return "HTAN_WUSTL"
    if p.startswith("ENCODE_"): return "ENCODE_Zhang"
    if re.match(r"^(NT|PT|RT)_rep", p): return "Fang_2024"
    if p.startswith("Pool"): return "BhatNakshatri_2024"
    if re.match(r"^P\d", p): return "Kumegawa_2022"
    return "Unknown"

umap = list(csv.DictReader(open(f"{L1}/figures/umap_coords_celltype.csv")))
ann  = list(csv.DictReader(open(f"{ROOT}/build/annotation_rna/outputs/cell_annotations.csv")))
X    = np.array([[float(u["UMAP1"]), float(u["UMAP2"])] for u in umap])
v3   = np.array([a["celltype_v3"] for a in ann])
cells = [a["cell"] for a in ann]
if len(v3) != len(X): sys.exit(f"coords and annotations disagree: {len(X)} vs {len(v3)}")

KEEP = v3 != "Low_Quality_Doublet"
X = X[KEEP]
cells = [c for c, k in zip(cells, KEEP) if k]
ds = np.array([dataset_of(c) for c in cells])
pl = np.array([PLAT.get(d, "10x_Chromium") for d in ds])
N = len(ds)
print(f"analysis set: {N:,} nuclei ({(~KEEP).sum():,} doublets excluded)")
if N != 511503: print(f"  NOTE: expected 511,503, got {N:,}.")
if (ds == "Unknown").any(): sys.exit(f"{(ds=='Unknown').sum():,} barcodes did not parse to a cohort")

rng = np.random.default_rng(1)
PERM = rng.permutation(N)
Xs = X[PERM]
SUBS = [("cohort", ds[PERM], DATASET, "D_dataset_umap"),
        ("platform", pl[PERM], PLATFORM, "D_platform_umap")]
for name, cats, pal, _ in SUBS:
    c = collections.Counter(cats)
    print(f"  {name}: " + ", ".join(f"{k} {v:,}" for k, v in c.most_common()))


def draw(fig, rect, cats, pal, label, w_in):
    """UMAP on the left of the rect, its key down the right. The key carries n, because the visual
    weight of a colour is uninterpretable without the size of the cohort behind it."""
    counts = collections.Counter(cats)
    keys = [k for k in pal if (cats == k).any()]
    entries = [f"{k.replace('_', ' ').replace('BhatNakshatri', 'Bhat-Nakshatri')}  {counts[k]:,}" for k in keys]
    x0, y0, w, uw = rect          # the caller already sized the square cloud
    ax = fig.add_axes([x0 / w_in, y0 / fig.get_size_inches()[1],
                       uw / w_in, uw / fig.get_size_inches()[1]])
    dot_pt = REF_DOT_MM * (uw * PS.MM / REF_CLOUD_MM) / PS.MM * 72.0
    rgba = np.array([to_rgba(pal[c]) for c in cats])
    ax.scatter(Xs[:, 0], Xs[:, 1], s=dot_pt ** 2, c=rgba, linewidths=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color("#CCCCCC"); s.set_linewidth(0.5)
    ax.set_xlim(X[:, 0].min() - 0.6, X[:, 0].max() + 0.6)
    ax.set_ylim(X[:, 1].min() - 0.6, X[:, 1].max() + 0.6)
    hs = [plt.Line2D([], [], marker="o", ls="", ms=3.0, mfc=pal[kk], mec="none") for kk in keys]
    lg = ax.legend(hs, entries, fontsize=FS["legend"], frameon=False, loc="upper left",
                   bbox_to_anchor=(1.03, 1.0), handletextpad=0.35, labelspacing=0.42,
                   borderpad=0.0, handlelength=0.8)
    return ax, uw, lg


def build(which):
    """which: a single sub-panel's file stem, or None for the assembled pair."""
    subs = SUBS if which is None else [s for s in SUBS if s[3] == which]
    if not subs: sys.exit(f"no sub-panel called {which}")
    GAP = PS.mm(3.0)
    W = PS.mm(W_MM)
    SW = len(subs) * W + (len(subs) - 1) * GAP
    probe = plt.figure(figsize=(SW, 2.0), dpi=300)
    h_name = PS.text_in(probe, "cohort", FS["sub-panel name"], weight="bold")[1]
    # KEY_PAD covers the marker, the handle-text gap and matplotlib's own legend padding, none of
    # which a text measurement sees. 0.11 was too tight and the platform key ran off the page.
    KEY_PAD = 0.21
    w_key_max = max(PS.widest(probe, [f"{k.replace('_',' ')}  {collections.Counter(c)[k]:,}"
                                      for k in p if (c == k).any()], FS["legend"]) + KEY_PAD
                    for _, c, p, _ in subs)
    plt.close(probe)
    PAD = PS.mm(0.6)
    uw = W - 2 * PAD - w_key_max - 0.045
    H = PAD + uw + 0.030 + h_name + PAD
    fig = plt.figure(figsize=(SW, H), dpi=300)
    legs = []
    for i, (name, cats, pal, _) in enumerate(subs):
        x0 = i * (W + GAP) + PAD
        legs.append(draw(fig, (x0, PAD, W - 2 * PAD, uw), cats, pal, name, SW)[2])
        fig.text(x0 / SW, (H - PAD - h_name) / H, name, fontsize=FS["sub-panel name"],
                 fontweight="bold", color=INK, va="bottom")
    # A legend that overruns the canvas is invisible here and obvious in print, so MEASURE the
    # drawn legend rather than trusting the estimate the layout was built from.
    fig.canvas.draw()
    for name, lg in zip([s[0] for s in subs], legs):
        r = lg.get_window_extent(renderer=fig.canvas.get_renderer()).x1 / fig.dpi
        if r > SW - PS.mm(0.3):
            sys.exit(f"the {name} key reaches {r*PS.MM:.1f} mm on a {SW*PS.MM:.1f} mm canvas; "
                     f"raise KEY_PAD")
    return fig, SW, H


for name, _, _, stem in SUBS:
    fig, sw, h = build(stem)
    PS.save(fig, f"{OUT}/{stem}")
    print(f"  wrote {stem}  {sw*PS.MM:.1f} x {h*PS.MM:.1f} mm")

fig, sw, h = build(None)
ok = PS.audit(fig, FS, "Figure 1D, assembled pair")
PS.save(fig, f"{OUT}/D_integration_pair")
print(f"wrote D_integration_pair  {sw*PS.MM:.1f} x {h*PS.MM:.1f} mm  floor {'OK' if ok else 'BREACHED'}")
