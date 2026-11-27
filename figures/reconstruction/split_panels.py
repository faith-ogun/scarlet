#!/usr/bin/env python3
"""Splits three builder panels whose parts go to different figures, by vector cropping only (nothing redrawn or rescaled).

    python3 figures/reconstruction/split_panels.py

 Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import os
import subprocess
import sys

from pypdf import PdfReader, PdfWriter
from pypdf.generic import RectangleObject

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.dirname(HERE)
OUT = os.environ.get("RECON_OUT", f"{HERE}/out/panels")
PT = 72 / 25.4

# source, (W, H) mm, [(new id, folder, stem, x0, y_top, x1, y_bottom) in mm from the TOP left]
SPLITS = [
    (f"{FIG}/Figure2/panels/e/F2e_foundation_model.pdf", (170, 103),
     [("NF6a1", "NF6", "alphagenome_accessibility", 0, 0, 170, 74.0),
      ("NF8a", "NF8", "alphagenome_contact", 0, 74.0, 170, 103)]),
    (f"{FIG}/Figure5/panels/C/F5c_soft_syntax.pdf", (170, 89),
     [("NF6d1", "NF6", "spacing_excess", 0, 0, 55.0, 89),
      ("NS10o", "NS10", "orientation_pooled", 55.0, 0, 113.7, 89),
      ("NF6d2", "NF6", "spacing_examples", 113.7, 0, 170, 89)]),
    (f"{FIG}/Figure5/panels/D/F5d_cistromes.pdf", (170, 79),
     [("NF6e", "NF6", "cistrome_coverage", 0, 0, 81.0, 79),
      ("NS10c", "NS10", "cistrome_cumulative", 81.0, 0, 170, 79)]),
]


def crop(src, W, H, x0, yt, x1, yb, dst):
    r = PdfReader(src)
    w = PdfWriter()
    p = r.pages[0]
    mb = p.mediabox
    assert abs(float(mb.width) - W * PT) < 1 and abs(float(mb.height) - H * PT) < 1, (src, mb)
    box = RectangleObject([x0 * PT, (H - yb) * PT, x1 * PT, (H - yt) * PT])
    p.mediabox = box
    p.cropbox = box
    w.add_page(p)
    with open(dst + ".pdf", "wb") as fh:
        w.write(fh)
    subprocess.run(["pdftocairo", "-png", "-r", "600", "-singlefile", dst + ".pdf", dst],
                   check=True)
    subprocess.run(["pdftocairo", "-svg", dst + ".pdf", dst + ".svg"], check=True)


def main():
    for src, (W, H), parts in SPLITS:
        if not os.path.exists(src):
            sys.exit(f"missing {src}")
        for nid, folder, stem, x0, yt, x1, yb in parts:
            d = f"{OUT}/{folder}"
            os.makedirs(d, exist_ok=True)
            dst = f"{d}/{nid}_{stem}"
            crop(src, W, H, x0, yt, x1, yb, dst)
            print(f"  {nid:6s} {x1 - x0:5.1f} x {yb - yt:5.1f} mm  <- {os.path.relpath(src, FIG)}")


if __name__ == "__main__":
    main()
