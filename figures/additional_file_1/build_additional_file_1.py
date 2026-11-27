#!/usr/bin/env python3
"""Additional file 1 (Supplementary Methods) as the submission PDF. HTML comments and provenance brackets in the source are dropped, pandoc shapes the tables with af1_pdf.lua and af1_pdf.css, and WeasyPrint prints it; the build stops if an open marker is left in the source. Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README.

    python3 figures/additional_file_1/build_additional_file_1.py [OUT.pdf] [--src MD]
"""
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

PROVENANCE = re.compile(r"\s*\[(?:(?:scripts?|sources?|artefact|report):|jobs? )[^\]]*\]")
OPEN = re.compile(r"\[(after Step B|OPEN:[^\]]*|->[^\]]*)\]")


def clean(md):
    md = re.sub(r"<!--.*?-->", "", md, flags=re.S)
    md = PROVENANCE.sub("", md)
    n_open = len(OPEN.findall(md))
    # pandoc's docx writer renders a span of class "mark" as highlighted text
    md = OPEN.sub(lambda m: "[\\[" + m.group(1).replace("->", "→") + "\\]]{.mark}", md)
    left = PROVENANCE.findall(md)
    assert not left, f"provenance bracket survived: {left[:3]}"
    return md, n_open


SRC = os.path.join(HERE, "Additional_file_1_supplementary_methods.md")
OUT = os.path.join(HERE, "Additional_file_1.pdf")
WEASYPRINT = os.environ.get("WEASYPRINT", "weasyprint")
TITLE = "SCARLET: Additional file 1, Supplementary Methods"


def build(raw, out, subtitle=None):
    md, n_open = clean(raw)
    if subtitle is None and n_open:
        sys.exit(f"{n_open} open marker(s) left in the source; resolve them before building the submission file")
    md = re.sub(r"\A\s*# [^\n]*\n", "", md)
    head = f'---\ntitle: "{TITLE}"\n' + (f'subtitle: "{subtitle}"\n' if subtitle else "") + "---\n\n"
    with tempfile.TemporaryDirectory() as tmp:
        src, html = os.path.join(tmp, "af1.md"), os.path.join(tmp, "af1.html")
        open(src, "w").write(head + md)
        subprocess.run(["pandoc", src, "-f", "markdown+mark", "-t", "html5", "-s", "-o", html,
                        f"--lua-filter={os.path.join(HERE, 'af1_pdf.lua')}",
                        f"--css={os.path.join(HERE, 'af1_pdf.css')}"], check=True)
        subprocess.run([WEASYPRINT, html, out], check=True, stderr=subprocess.DEVNULL)
    return out


def main():
    args = sys.argv[1:]
    src = SRC
    if "--src" in args:
        i = args.index("--src")
        src = args[i + 1]
        del args[i:i + 2]
    out = args[0] if args else OUT
    build(open(src).read(), out)
    print("wrote", out)


if __name__ == "__main__":
    main()
