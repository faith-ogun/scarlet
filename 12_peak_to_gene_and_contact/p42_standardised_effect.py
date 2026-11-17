#!/usr/bin/env python3
"""The antibody-free replication effect, Figure S9, computed from released artefacts only. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import os
import sys

import numpy as np
import pandas as pd

ROOT = "/path/to/scarlet"
SRC = f"{ROOT}/analysis/layer3_peak2gene/outputs/abc_wang/p42_antibody_free_replication.csv"
DST = f"{ROOT}/analysis/layer3_peak2gene/outputs/abc_wang/p42_standardised_effect.csv"

RECORDED = {"contrast_yost": 0.31, "contrast_cell": 0.0068,
            "z_yost": 16.5, "z_cell": 2.883}


def main():
    if not os.path.exists(SRC):
        sys.exit(f"missing input: {SRC}")
    d = pd.read_csv(SRC)
    g = d.set_index("group")
    for k in ("Luminal_minus_Basal", "MWU_z"):
        if k not in g.index:
            sys.exit(f"input lacks the {k} row; it has {list(g.index)}")

    cell_c = float(g.loc["Luminal_minus_Basal", "median_log2_luminal_over_basal"])
    yost_c = float(g.loc["Luminal_minus_Basal", "p27_yost_median"])
    cell_z = float(g.loc["MWU_z", "median_log2_luminal_over_basal"])
    yost_z = float(g.loc["MWU_z", "p27_yost_median"])

    print("  the four peak sets, median log2 luminal over basal contact")
    print(d[~d.group.isin(["Luminal_minus_Basal", "MWU_z"])].to_string(index=False))
    print(f"\n  LINEAGE CONTRAST, luminal minus basal")
    print(f"    Yost TCGA-HiChIP, antibody-based : {yost_c:+.4f}")
    print(f"    cell lines, antibody-free        : {cell_c:+.4f}")
    print(f"    attenuation on the contrast      : {yost_c/cell_c:.1f}-fold")
    print(f"\n  MANN-WHITNEY z, scale-free")
    print(f"    Yost                             : {yost_z:.3f}")
    print(f"    cell lines                       : {cell_z:.3f}")
    print(f"    attenuation on z                 : {yost_z/cell_z:.1f}-fold")
    print(f"\n  Both are positive and both are attenuated. The two scales disagree "
          f"({yost_c/cell_c:.0f}-fold against {yost_z/cell_z:.0f}-fold), so report both.")
    print("  A z of 2.883 in the antibody-free map is significant at the conventional cut, which")
    print("  is what makes this a replication rather than a failure.")

    got = {"contrast_yost": round(yost_c, 4), "contrast_cell": round(cell_c, 4),
           "z_yost": round(yost_z, 3), "z_cell": round(cell_z, 3)}
    if RECORDED:
        bad = {k: (v, got[k]) for k, v in RECORDED.items() if not np.isclose(v, got[k], rtol=1e-3)}
        if bad:
            sys.exit(f"drift against the recorded result: {bad}")
        print("\n  matches the recorded result")

    pd.DataFrame([
        dict(quantity="lineage contrast, luminal minus basal", yost=yost_c, cell_lines=cell_c,
             attenuation=round(yost_c / cell_c, 2)),
        dict(quantity="Mann-Whitney z", yost=yost_z, cell_lines=cell_z,
             attenuation=round(yost_z / cell_z, 2)),
    ]).to_csv(DST, index=False)
    print(f"  wrote {DST}")


if __name__ == "__main__":
    sys.exit(main())
