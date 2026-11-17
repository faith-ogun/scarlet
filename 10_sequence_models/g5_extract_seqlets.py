#!/usr/bin/env python3
"""Figure 5 step 5: pull every seqlet's coordinates out of all 22 models, for the syntax panel. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import glob, gzip, os, re
import h5py
import numpy as np

L2B = "/path/to/tier2/layer2b"
OUT = f"{L2B}/grammar"
os.makedirs(OUT, exist_ok=True)


def find_models():
    """G1's discovery, with the guard g1 did not have.

    g1 globbed chrombpnet_own* and took whatever it found. That is safe only while each cell type
    has exactly one such directory, which is the state Mast was NOT in: its own12 sat on the bad
    +0.326 bias next to the good own046 and contributed 98 phantom patterns before it was
    deprecated. A silent second directory is the exact failure that already happened once, so this
    stops rather than quietly doubling a cell type's seqlets.
    """
    hits = {}
    for d in sorted(glob.glob(f"{L2B}/work/*/chrombpnet_own*")):
        h5 = f"{d}/auxiliary/interpret_subsample/modisco_results_profile_scores.h5"
        if not os.path.exists(h5) or "_deprecated" in d:
            continue
        ct = d.split("/work/")[1].split("/")[0]
        model = os.path.basename(d)
        if ct in hits:
            raise SystemExit(f"two models for {ct}: {hits[ct][0]} and {model}. Deprecate one.")
        hits[ct] = (model, h5)
    return hits


def seqlets(h5, ct, model):
    rows, widths = [], set()
    with h5py.File(h5, "r") as f:
        for sign in ("pos_patterns", "neg_patterns"):
            if sign not in f:
                continue
            for pname, g in f[sign].items():
                if "seqlets" not in g:
                    continue
                s = g["seqlets"]
                n = s["start"].shape[0]
                widths.add(int(s["sequence"].shape[1]))
                ex = np.asarray(s["example_idx"]).astype(np.int32)
                st = np.asarray(s["start"]).astype(np.int32)
                en = np.asarray(s["end"]).astype(np.int32)
                rc = np.asarray(s["is_revcomp"]).astype(np.int8)
                # the SAME key g1 wrote, so seqlets join straight onto g4's motif assignment
                key = f"{ct}|{sign}|{pname}"
                for i in range(n):
                    rows.append((key, ct, model, sign, pname, ex[i], st[i], en[i], rc[i]))
    return rows, widths


def main():
    models = find_models()
    print(f"{len(models)} models")
    out = f"{OUT}/g5_seqlets.csv.gz"
    widths, total = set(), 0
    with gzip.open(out, "wt") as fh:
        fh.write("key,cell_type,model,sign,pattern,example_idx,start,end,is_revcomp\n")
        for ct, (model, h5) in models.items():
            rows, w = seqlets(h5, ct, model)
            widths |= w
            total += len(rows)
            for r in rows:
                fh.write("%s,%s,%s,%s,%s,%d,%d,%d,%d\n" % r)
            print(f"  {ct:26s} {model:18s} {len(rows):>8,} seqlets")
    print(f"\n{total:,} seqlets from {len(models)} models -> {out}")
    print(f"seqlet window widths seen: {sorted(widths)}")
    print(f"size: {os.path.getsize(out) / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
