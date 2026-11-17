#!/usr/bin/env python3
"""Step B0 of the Sundaram et al. 2024 TCGA breast holdout: the authors' breast nuclei and their labels. Part of the SCARLET analysis code (15_held_out_cohort). Paths are placeholders; see the repository README."""
import csv
import glob
import os
import re
import sys
from collections import Counter

import openpyxl

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "inputs", "author_nuclei_brca.csv")
XLSX = glob.glob(os.path.expanduser(
    "~/Library/Mobile Documents/com~apple~CloudDocs/FAITH/PhD/Subtype-resolved*/datasets/sundaram/"
    "metadata/science.adk9217_tables_s1_to_s24/adk9217_Suppl. Excel_seq1_v2.xlsx"))
assert len(XLSX) == 1, XLSX            # the folder name ends in U+200B, hence the glob

LONG = re.compile(r"^scATAC_BRCA_([0-9A-F]{8})_[0-9A-F_]+_X\d{3}_S\d{2}_B\d_(T\d)$")


def short_name(long_name):
    m = LONG.match(long_name)
    assert m, long_name
    uuid8, tag = m.groups()
    # only 8D1E6006 (TCGA-A2-A0EY) was sequenced twice; it alone keeps its T1 / T2 tag
    return f"BRCA_{uuid8}_{tag}" if uuid8 == "8D1E6006" else f"BRCA_{uuid8}"


def main():
    wb = openpyxl.load_workbook(XLSX[0], read_only=True, data_only=True)
    rows = []
    for tab in ("TableS1", "TableS2"):
        it = wb[tab].iter_rows(values_only=True)
        head = next(it)
        col = {h: i for i, h in enumerate(head)}
        for r in it:
            if r[0] is None or "_BRCA_" not in str(r[col["Sample"]]):
                continue
            long_name, barcode = r[col["Barcode"]].split("#")
            assert long_name == r[col["Sample"]], r[:2]
            s = short_name(long_name)
            rows.append({
                "cellName": f"{s}#{barcode}",
                "Sample": s,
                "AuthorTable": tab.replace("Table", ""),
                "AuthorLabel": "Tumour" if tab == "TableS1" else r[col["celltype"]],
                "AuthorTSS": r[col["TSSEnrichment"]],
                "AuthorFrags": r[col["nFrags"]],
            })

    by_tab = Counter(x["AuthorTable"] for x in rows)
    names = [x["cellName"] for x in rows]
    print(f"breast nuclei: {len(rows):,} (S1 {by_tab['S1']:,}, S2 {by_tab['S2']:,}), "
          f"libraries: {len({x['Sample'] for x in rows})}")
    assert len(rows) == 52975 and by_tab["S1"] == 49425 and by_tab["S2"] == 3550, by_tab
    assert len({x["Sample"] for x in rows}) == 16
    assert len(set(names)) == len(names), "duplicate cell names"
    assert min(x["AuthorTSS"] for x in rows) >= 4

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT + ".part", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(sorted(rows, key=lambda x: x["cellName"]))
    os.replace(OUT + ".part", OUT)
    for s, n in sorted(Counter(x["Sample"] for x in rows).items()):
        print(f"  {s:18s} {n:6,d}")
    print("labels:", dict(Counter(x["AuthorLabel"] for x in rows).most_common()))
    print("written:", OUT)


if __name__ == "__main__":
    sys.exit(main())
