#!/usr/bin/env python3
"""Additional file 2: the 25 supplementary figures with their legends, as one A4 PDF. Figures go in at 1:1 as vector artwork; legends come from supplementary_legends_FINAL.md, citations are numbered in order of first use, and fonts are embedded (checked with pdffonts).

    python3 figures/reconstruction/produce_final.py            # the figures first
    python3 figures/reconstruction/build_additional_file_2.py

 Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README."""
import html
import os
import re
import shutil
import subprocess
import sys

import fitz
from reportlab.lib.fonts import addMapping
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas as rl_canvas
from reportlab.platypus import Paragraph

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = f"{HERE}/supplementary_legends_FINAL.md"
SET = os.environ.get("FIGURES_OUT", f"{HERE}/out/figures")
FIGS = f"{SET}/Supplementary figures"
OUT = os.environ.get("AF2_OUT", f"{HERE}/out/Additional_file_2.pdf")
TMP = os.environ.get("TMPDIR", "/tmp") + "/recon_final"
PT = 72 / 25.4
A4W, A4H = 210 * PT, 297 * PT
LM, TOP, BOT = 20 * PT, 12 * PT, 15 * PT   # 27 Nov 2026: 16/18 left S22's legend a line short
FONTDIR = os.environ.get("FONTDIR", "/System/Library/Fonts/Supplemental")   # Times New Roman and Arial
CSS = """
@font-face {font-family: AF; src: url("Times New Roman.ttf");}
@font-face {font-family: AF; src: url("Times New Roman Bold.ttf"); font-weight: bold;}
@font-face {font-family: AF; src: url("Times New Roman Italic.ttf"); font-style: italic;}
body {font-family: AF; font-size: 9pt; line-height: 1.3; color: #1F1F1F; margin: 0;}
p {margin: 0 0 4pt 0;}
h1 {font-family: AF; font-size: 14pt; font-weight: bold; color: #1A2744; margin: 0 0 8pt 0;}
.ref {font-size: 9pt; margin: 0 0 3pt 0;}
.toc {font-size: 9.5pt; margin: 0 0 3pt 0;}
"""


def parse():
    text = open(SRC).read()
    body, refs = text.split("\n## References\n")
    figs = re.findall(r"^## (Figure S(\d+))\. (.+?)\n(.+?)(?=\n## |\Z)", body, re.S | re.M)
    keys = dict(re.findall(r"^- (\w+): (.+)$", refs, re.M))
    order, out = [], []
    for name, n, title, leg in figs:
        leg = leg.strip()
        for k in re.findall(r"\{(\w+)\}", leg):
            if k not in keys:
                sys.exit(f"{name}: no reference for {{{k}}}")
            if k not in order:
                order.append(k)
        out.append((name, int(n), title.strip(), leg))
    assert [f[1] for f in out] == list(range(1, len(out) + 1)), "figures out of order"
    return out, order, keys


# TEXT IS SET WITH REPORTLAB, NOT PyMuPDF's HTML BOX (27 Nov 2026). The HTML box wrote every hyphen
# as a soft hyphen (U+00AD) in the text layer, so "lineage-matched" could not be searched for or
# copied out of the PDF. ReportLab keeps the hyphen; each text block is set as its own small PDF and
# placed on the page as vector, like the figures.
for nm, f in (("AF", "Times New Roman.ttf"), ("AF-B", "Times New Roman Bold.ttf"), ("AF-I", "Times New Roman Italic.ttf"),
              ("AF-BI", "Times New Roman Bold Italic.ttf")):
    pdfmetrics.registerFont(TTFont(nm, f"{FONTDIR}/{f}"))
addMapping("AF", 0, 0, "AF"); addMapping("AF", 1, 0, "AF-B")
addMapping("AF", 0, 1, "AF-I"); addMapping("AF", 1, 1, "AF-BI")
ST = {"body": ParagraphStyle("body", alignment=4, fontName="AF", fontSize=9, leading=11.7, textColor="#1F1F1F"),
      "h1": ParagraphStyle("h1", fontName="AF-B", fontSize=14, leading=17, textColor="#1A2744",
                           spaceAfter=8),
      "toc": ParagraphStyle("toc", fontName="AF", fontSize=9.5, leading=12.5, spaceAfter=3),
      "ref": ParagraphStyle("ref", fontName="AF", fontSize=9, leading=11.5, spaceAfter=3)}
_n = [0]


def block(items, width):
    """[(markup, style)] set as one PDF block `width` pt wide; returns (path, height in pt)."""
    paras = [(Paragraph(m, ST[s]), ST[s]) for m, s in items]
    hs = [p.wrap(width, 10_000)[1] for p, _ in paras]
    gaps = [st.spaceAfter for _, st in paras]
    H = sum(hs) + sum(gaps[:-1])
    _n[0] += 1
    path = f"{TMP}/af2_block_{_n[0]}.pdf"
    c = rl_canvas.Canvas(path, pagesize=(width, H), initialFontName="AF", initialFontSize=9)
    y = H
    for (p, st), h in zip(paras, hs):
        y -= h
        p.drawOn(c, 0, y)
        y -= st.spaceAfter
    c.save()
    return path, H


def put(page, path, y0):
    src = fitz.open(path)
    r = src[0].rect
    page.show_pdf_page(fitz.Rect(LM, y0, LM + r.width, y0 + r.height), src, 0)
    src.close()
    return y0 + r.height


def to_html(name, title, leg, order):
    t = html.escape(leg)
    # adjacent citations merge: {A}{B} -> [1,2]
    t = re.sub(r"((?:\{\w+\})+)",
               lambda m: "[" + ",".join(str(order.index(k) + 1) for k in re.findall(r"\{(\w+)\}", m.group(1)))
               + "]", t)
    t = re.sub(r"\(([a-z])\)", r"<b>(\1)</b>", t)
    return f"<b>{html.escape(name)}. {html.escape(title)}</b> {t}"


def footer(page, n, last):
    page.insert_text(fitz.Point(LM, A4H - 7.5 * PT), f"Additional file 2. Supplementary Figures S1 to S{last}",
                     fontsize=8, fontname="AF", fontfile=f"{FONTDIR}/Arial.ttf", color=(0.42, 0.45, 0.5))
    s = str(n)
    w = fitz.get_text_length(s, fontname="helv", fontsize=8)
    page.insert_text(fitz.Point(A4W - LM - w, A4H - 7.5 * PT), s, fontsize=8, fontname="AF",
                     fontfile=f"{FONTDIR}/Arial.ttf", color=(0.42, 0.45, 0.5))


def main():
    figs, order, keys = parse()
    last = len(figs)
    os.makedirs(TMP, exist_ok=True)
    doc = fitz.open()
    TW = A4W - 2 * LM
    room = lambda y0: A4H - BOT - y0

    # contents
    page = doc.new_page(width=A4W, height=A4H)
    toc = ([(f"Additional file 2. Supplementary Figures S1 to S{last}", "h1")]
           + [(f"<b>{html.escape(n)}.</b> {html.escape(t)}", "toc") for n, _, t, _ in figs]
           + [("Each figure is followed by its legend; references cited in the legends are listed "
               "at the end.", "toc")])
    path, H = block(toc, TW)
    assert H <= room(TOP), "contents do not fit one page"
    put(page, path, TOP)
    pages_of = {}
    for name, n, title, leg in figs:
        page = doc.new_page(width=A4W, height=A4H)
        pages_of[name] = doc.page_count
        src = fitz.open(f"{FIGS}/{name}.pdf")
        r = src[0].rect
        assert abs(r.width - 170 * PT) < 0.5, (name, r.width / PT)
        # the composite carries its own 4 mm white margin on every side, so it is placed 4 mm higher
        # and the legend starts 1 mm inside its foot: the page margin and the figure margin are the
        # same white space, not two (27 Nov 2026, so S22's legend sits under S22)
        rect = fitz.Rect(LM, TOP - 4 * PT, LM + r.width, TOP - 4 * PT + r.height)
        page.show_pdf_page(rect, src, 0)
        src.close()
        path, H = block([(to_html(name, title, leg, order), "body")], TW)
        where = "under the figure"
        if H <= room(rect.y1 - 1 * PT):
            put(page, path, rect.y1 - 1 * PT)
        else:                               # never shrunk to fit: the legend would start a page
            page = doc.new_page(width=A4W, height=A4H)
            assert H <= room(TOP), f"{name} legend longer than a page"
            put(page, path, TOP)
            where = "ON THE NEXT PAGE"
        words = len(re.sub(r"\{\w+\}", "", leg).split())
        print(f"  {name:11s} figure {r.height / PT:5.1f} mm, legend {words:3d} words, {where}")
    # references
    page = doc.new_page(width=A4W, height=A4H)
    path, H = block([("References", "h1")] + [(f"{i}. {html.escape(keys[k])}", "ref")
                                              for i, k in enumerate(order, 1)], TW)
    assert H <= room(TOP), "references do not fit one page"
    put(page, path, TOP)
    for i, pg in enumerate(doc, 1):
        footer(pg, i, last)
    doc.set_metadata({"title": f"Additional file 2. Supplementary Figures S1 to S{last}",
                      "author": "Faith Ogundimu", "creator": "SCARLET build_additional_file_2.py",
                      "producer": "PyMuPDF"})
    doc.subset_fonts()
    os.makedirs(TMP, exist_ok=True)
    tmp = f"{TMP}/additional_file_2.pdf"
    doc.save(tmp, garbage=4, deflate=True)
    doc.close()
    fonts = subprocess.run(["pdffonts", tmp], capture_output=True, text=True).stdout.splitlines()[2:]
    bad = [l for l in fonts if l.split() and (l.split()[-5] != "yes" or "Type 3" in l)]
    if bad:
        sys.exit("font problem:\n" + "\n".join(bad))
    shutil.copyfile(tmp, OUT)
    n = fitz.open(OUT).page_count
    print(f"  {n} pages, {len(order)} references, all fonts embedded -> {OUT}")


if __name__ == "__main__":
    main()
