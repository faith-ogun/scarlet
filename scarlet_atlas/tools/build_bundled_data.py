"""Build the small data files that ship inside the scarlet_atlas package.

Maintainer tool, not part of the installed package. It reads the analysis outputs of the
SCARLET paper, checks them against each other, and writes three files plus a manifest to
src/scarlet_atlas/data/:

  links.tsv.gz          the 67,301 peak-to-gene links (element, gene, correlation, FDR) with
                        the confidence tier of Table SM34
  open_states.tsv.gz    for every Table D1 element, in Table D1 row order, a 0/1 flag per cell
                        state: 1 when the element is above that state's median (the breadth rule)
  risk_regions_12.tsv   the 12 luminal tumour-gained regions holding fine-mapped risk variants
  MANIFEST.json         sources, checksums, row counts, the state order, and the checksum of the
                        Table D1 element order that open_states.tsv.gz is aligned to

Every check raises on failure, so a file is only written when the inputs agree. Gzip output is
written with mtime 0, so a rebuild from the same inputs is byte-identical.

Usage: set SCARLET_ROOT to the analysis repository (the one holding analysis/ and hub/) and
SCARLET_TABLES to the folder of manuscript tables, or pass each path explicitly:
    SCARLET_ROOT=/path/to/scarlet SCARLET_TABLES=/path/to/tables python tools/build_bundled_data.py
    python tools/build_bundled_data.py [--d1 ...] [--links ...] [--sm33 ...] [--cpm ...]
                                       [--breadth ...] [--sm03 ...] [--risk ...] [--deposit-d1 ...]
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
from datetime import date

import numpy as np
import pandas as pd

REPO = os.environ.get("SCARLET_ROOT", "/path/to/scarlet")
REMOTE = os.environ.get("SCARLET_TABLES", "/path/to/tables")
DEFAULTS = {
    "d1": f"{REPO}/FERR-deliverables/TableD1_breast_CRE_map.csv",
    "links": f"{REPO}/analysis/layer3_peak2gene/outputs/Layer3_peak2gene_links.csv",
    "sm33": f"{REMOTE}/SM33_SM34_peak_to_gene_links_with_confidence_tiers.csv",
    "cpm": f"{REPO}/analysis/alphagenome/outputs/peak_activity_by_celltype_v3_CPM.tsv.gz",
    "breadth": f"{REPO}/analysis/reactivation/outputs/s5_peak_breadth_measured.csv",
    "sm03": f"{REMOTE}/SM03_differential_accessibility_with_cCRE_annotation.csv.gz",
    "risk": f"{REPO}/hub/risk_regions_12.tsv",
    "deposit_d1": f"{REMOTE}/atlas_627812_peaks_CRE_map.csv.gz",
}
OUT = os.path.join(os.path.dirname(__file__), "..", "src", "scarlet_atlas", "data")


def md5_file(path: str, decompress: bool = False) -> str:
    h = hashlib.md5()
    opener = gzip.open if decompress else open
    with opener(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_bytes(b: bytes) -> str:
    return hashlib.md5(b).hexdigest()


def write_gz(path: str, text: str) -> bytes:
    bio = io.BytesIO()
    with gzip.GzipFile(filename="", fileobj=bio, mode="wb", mtime=0, compresslevel=9) as f:
        f.write(text.encode())
    data = bio.getvalue()
    tmp = path + ".part"
    with open(tmp, "wb") as f:
        f.write(data)
    os.replace(tmp, path)
    return data


def ids(chr_, start, end) -> pd.Series:
    return chr_.astype(str) + ":" + start.astype(str) + "-" + end.astype(str)


def order_checksum(element_ids) -> str:
    return md5_bytes("\n".join(element_ids).encode())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k, v in DEFAULTS.items():
        ap.add_argument(f"--{k.replace('_', '-')}", dest=k, default=v)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    manifest: dict = {"built": date.today().isoformat(), "sources": {}, "files": {}}

    # ---- Table D1: the element order everything else is aligned to ----
    d1 = pd.read_csv(a.d1, usecols=["chr", "start", "end", "accessibility_breadth"])
    assert len(d1) == 627_812, len(d1)
    d1_ids = ids(d1.chr, d1.start, d1.end)
    assert not d1_ids.duplicated().any()
    d1_set = set(d1_ids)
    manifest["sources"]["table_d1"] = {"file": os.path.basename(a.d1), "md5": md5_file(a.d1), "rows": len(d1)}
    if os.path.exists(a.deposit_d1):
        same = md5_file(a.deposit_d1, decompress=True) == manifest["sources"]["table_d1"]["md5"]
        manifest["sources"]["table_d1"]["identical_to_deposit_copy"] = same
        assert same, "Table D1 and the Zenodo copy differ"

    # ---- links: the analysis output, cross-checked against the published SM33/SM34 table ----
    lk = pd.read_csv(a.links)
    assert len(lk) == 67_301 and lk.peak.nunique() == 45_556 and lk.gene.nunique() == 9_828
    assert lk.peak.isin(d1_set).all(), "a linked peak is not a Table D1 element"
    sm = pd.read_csv(a.sm33)
    m = lk.merge(sm, left_on=["peak", "gene"], right_on=["peak", "linked_gene"], how="outer", indicator=True)
    assert (m._merge == "both").all(), m._merge.value_counts()
    assert (m.Correlation == m.correlation).all() and (m.FDR_x == m.FDR_y).all()
    tiers = m.set_index(["peak", "gene"]).confidence_tier
    out = lk[["peak", "gene", "Correlation", "FDR"]].rename(
        columns={"peak": "element_id", "Correlation": "correlation"})
    out["confidence_tier"] = [tiers[(p, g)] for p, g in zip(lk.peak, lk.gene)]
    assert out.confidence_tier.value_counts().to_dict() == {"T3": 33_628, "T4": 25_366, "T2": 8_206, "T1": 101}
    text = out.to_csv(sep="\t", index=False, float_format="%.17g", lineterminator="\n")
    data = write_gz(os.path.join(OUT, "links.tsv.gz"), text)
    back = pd.read_csv(io.BytesIO(gzip.decompress(data)), sep="\t")
    assert (back.correlation.values == lk.Correlation.values).all() and (back.FDR.values == lk.FDR.values).all()
    manifest["sources"]["links"] = {"file": os.path.basename(a.links), "md5": md5_file(a.links), "rows": len(lk)}
    manifest["sources"]["links_tiers"] = {"file": os.path.basename(a.sm33), "md5": md5_file(a.sm33), "rows": len(sm)}
    manifest["files"]["links.tsv.gz"] = {"md5": md5_bytes(data), "bytes": len(data), "rows": len(out),
                                          "distinct_elements": int(out.element_id.nunique()),
                                          "distinct_genes": int(out.gene.nunique())}

    # ---- per-state open flags: the breadth rule applied to the 23-state CPM matrix ----
    cpm = pd.read_csv(a.cpm, sep="\t")
    assert len(cpm) == 627_812 and cpm.shape[1] == 24, cpm.shape
    assert set(cpm.peak) == d1_set
    states = [c for c in cpm.columns if c != "peak"]
    M = cpm.set_index("peak").loc[d1_ids.values].to_numpy(float)
    Mn = M / np.maximum(M.sum(0), 1)                  # each state scaled to its own total
    open_ = Mn > np.median(Mn, axis=0)                # above that state's median element
    breadth = open_.sum(1)
    assert (breadth == d1.accessibility_breadth.values).all(), "flags do not reproduce Table D1 breadth"
    bm = pd.read_csv(a.breadth)
    assert (ids(bm.seqnames, bm.start, bm.end).values == d1_ids.values).all()
    assert (breadth == bm.breadth.values).all(), "flags do not reproduce the measured-breadth file"
    lines = ["\t".join(states)] + ["\t".join("1" if x else "0" for x in row) for row in open_]
    data = write_gz(os.path.join(OUT, "open_states.tsv.gz"), "\n".join(lines) + "\n")
    manifest["sources"]["state_cpm_matrix"] = {"file": os.path.basename(a.cpm), "md5": md5_file(a.cpm), "rows": len(cpm)}
    manifest["sources"]["measured_breadth"] = {"file": os.path.basename(a.breadth), "md5": md5_file(a.breadth), "rows": len(bm)}
    manifest["files"]["open_states.tsv.gz"] = {
        "md5": md5_bytes(data), "bytes": len(data), "rows": int(len(open_)), "states": states,
        "aligned_to": "Table D1 row order",
        "table_d1_order_md5": order_checksum(d1_ids.values),
        "rule": "1 when the element's accessibility, scaled to the state's total, exceeds the state's median element",
        "rows_matching_table_d1_breadth": int((breadth == d1.accessibility_breadth.values).sum()),
    }

    # ---- risk-carrying regions ----
    if os.path.exists(a.risk):
        rr = pd.read_csv(a.risk, sep="\t")
        assert len(rr) == 12 and rr.band.nunique() == 10, (len(rr), rr.band.nunique())
        rid = ids(rr.chrom, rr.start, rr.end)
        assert rid.isin(d1_set).all(), "a risk region is not a Table D1 element"
        s3 = pd.read_csv(a.sm03, low_memory=False)
        g = s3[(s3.contrast == "tumour vs normal (per cell type)") & (s3.group == "Luminal")
               & (s3.direction == "gained in tumour")]
        assert len(g) == 1_832
        lfc = dict(zip(ids(g.seqnames, g.start, g.end), g.Log2FC))
        assert all(r in lfc for r in rid), "a risk region is not in the luminal tumour-gained set"
        assert all(abs(round(lfc[r], 3) - v) < 1e-9 for r, v in zip(rid, rr.log2FC))
        with open(a.risk, "rb") as f:
            raw = f.read()
        with open(os.path.join(OUT, "risk_regions_12.tsv"), "wb") as f:
            f.write(raw)
        manifest["sources"]["risk_regions"] = {"file": os.path.basename(a.risk), "md5": md5_bytes(raw), "rows": len(rr)}
        manifest["files"]["risk_regions_12.tsv"] = {"md5": md5_bytes(raw), "bytes": len(raw), "rows": len(rr),
                                                     "loci": int(rr.band.nunique())}
    else:
        print("risk regions file not found; skipped:", a.risk)

    with open(os.path.join(OUT, "MANIFEST.json"), "w") as f:
        json.dump(manifest, f, indent=2)
        f.write("\n")
    for k, v in manifest["files"].items():
        print(f"{k}: {v['bytes'] / 1e6:.2f} MB, {v['rows']:,} rows")


if __name__ == "__main__":
    main()
