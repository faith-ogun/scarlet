#!/usr/bin/env python3
"""The region centres the motif-grammar steps read (interpreted_regions/<state>.centres.tsv): for each ChromBPNet model, the chromosome and summit of every region in its chrombpnet_nobias.interpreted_regions.bed, in the file's order, which the seqlet indices refer to. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README.

    python3 10_sequence_models/export_region_centres.py <state> <chrombpnet_nobias.interpreted_regions.bed> [<state> <bed> ...]

The BED is in narrowPeak layout, so the summit is start (column 2) plus the summit offset (column 10).
A seqlet at offset s in the 500 bp window modisco reads sits at summit - 250 + s.
"""
import os
import sys

ROOT = os.environ.get("SCARLET_ROOT", "/path/to/scarlet")
OUT = f"{ROOT}/analysis/layer2b_grammar/outputs/interpreted_regions"


def export(state, bed):
    rows = []
    with open(bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append(f"{f[0]}\t{int(f[1]) + int(f[9])}\n")
    os.makedirs(OUT, exist_ok=True)
    dst = f"{OUT}/{state}.centres.tsv"
    with open(dst, "w") as fh:
        fh.writelines(rows)
    print(f"  {state}: {len(rows):,} regions -> {dst}")


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a or len(a) % 2:
        sys.exit(__doc__)
    for state, bed in zip(a[::2], a[1::2]):
        export(state, bed)
