#!/usr/bin/env python3
"""The peak list the AlphaGenome runners read (_atlas_peaks.tsv), cut from the CRE map deposited at Zenodo (atlas_627812_peaks_CRE_map.csv.gz). Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README.

    python3 06_benchmarks/make_atlas_peaks.py /path/to/atlas_627812_peaks_CRE_map.csv.gz

The runners take the peak coordinates from this file and carry the other columns through to their
output tables, where nothing downstream reads them. The deposited map is a later revision than the
table the original runs used: coordinates, accessibility_breadth and ctcf_motif are the same for all
627,812 peaks, while ATAC_signal and cCRE_class were revised.
"""
import csv
import gzip
import os
import sys

ROOT = os.environ.get("SCARLET_ROOT", "/path/to/scarlet")
OUT = f"{ROOT}/analysis/alphagenome/outputs/_atlas_peaks.tsv"
COLS = ["chr", "start", "end", "ATAC_signal", "accessibility_breadth", "cCRE_class", "ctcf_motif"]


def main(src):
    with (gzip.open(src, "rt") if src.endswith(".gz") else open(src)) as fh:
        rows = [[r[c] for c in COLS] for r in csv.DictReader(fh)]
    assert len(rows) == 627_812, f"{len(rows):,} peaks, not 627,812"
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT + ".part", "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        fh.writelines("\t".join(r) + "\n" for r in rows)
    os.replace(OUT + ".part", OUT)
    print(f"  wrote {OUT}: {len(rows):,} peaks")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
