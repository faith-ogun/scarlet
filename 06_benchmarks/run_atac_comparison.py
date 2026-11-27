#!/usr/bin/env python3
"""AlphaGenome predicted ATAC against SCARLET's measured accessibility, for the 627,812 atlas peaks in the two breast ATAC tracks (needs ALPHAGENOME_API_KEY; checkpointed per window). Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv, json, os, sys, time
import numpy as np
from alphagenome.models import dna_client
from alphagenome.data import genome

ROOT = "/path/to/scarlet"
PEAKS = f"{ROOT}/analysis/alphagenome/outputs/_atlas_peaks.tsv"   # written by the caller
OUT = f"{ROOT}/analysis/alphagenome/outputs/predicted_vs_measured_atac.tsv"
STATE = f"{ROOT}/analysis/alphagenome/outputs/_atac_windows_done.json"
WIN = dna_client.SEQUENCE_LENGTH_1MB
LIMIT = int(os.environ.get("AG_LIMIT", "0"))
STEP = int(os.environ.get("AG_STEP", "1"))        # subsample peaks 1-in-STEP

def main():
    rows = []
    with open(PEAKS) as fh:
        for i, r in enumerate(csv.DictReader(fh, delimiter="\t")):
            if i % STEP: continue
            rows.append(r)
    print(f"  {len(rows):,} peaks (1 in {STEP})")

    byw = {}
    for r in rows:
        mid = (int(r["start"]) + int(r["end"])) // 2
        anchor = (mid // (WIN // 2)) * (WIN // 2)
        byw.setdefault((r["chr"], anchor), []).append((mid, r))
    print(f"  {len(byw):,} windows")

    done = set()
    if os.path.exists(STATE):
        done = {tuple(x) for x in json.load(open(STATE))}
    todo = [k for k in sorted(byw) if k not in done]
    if LIMIT: todo = todo[:LIMIT]
    print(f"  {len(done)} done, {len(todo)} this pass")

    client = dna_client.create(os.environ["ALPHAGENOME_API_KEY"])
    TERMS = ["EFO:0001203", "UBERON:0008367"]      # MCF-7, breast epithelium
    new = not os.path.exists(OUT)
    fh = open(OUT, "a")
    if new:
        fh.write("chr\tstart\tend\tatac_signal\tbreadth\tcCRE_class\tctcf\t"
                 "ag_breast_mean\tag_mcf7\tag_breastepi\tag_peak_max\tag_track_sd\n")
    t0 = time.time()
    br_idx = all_idx = None
    for i, key in enumerate(todo, 1):
        c, anchor = key
        try:
            pr = client.predict_interval(
                interval=genome.Interval(c, anchor, anchor + WIN),
                requested_outputs=[dna_client.OutputType.ATAC], ontology_terms=TERMS)
            at = pr.atac
        except Exception as e:
            print(f"    {c}:{anchor} FAILED {type(e).__name__}: {str(e)[:100]}")
            continue
        if br_idx is None:
            bs = at.metadata["biosample_name"].astype(str).tolist()
            br_idx = list(range(len(bs)))
            print(f"    ATAC tracks returned: {bs}")
        v = at.values                                  # (1,048,576, 2) at base-pair resolution
        res = WIN // v.shape[0]                        # 1
        for mid, r in byw[key]:
            # MEAN OVER THE WHOLE PEAK, not one bin. The peaks are 500 bp and the prediction is
            # per base, so a single-base read would be noise.
            s0 = (int(r["start"]) - anchor) // res
            e0 = (int(r["end"]) - anchor) // res
            s0, e0 = max(s0, 0), min(e0, v.shape[0])
            if e0 - s0 < 10: continue
            seg = v[s0:e0, :]
            m = seg.mean(0)
            mcf7 = float(m[0]); bep = float(m[1]) if m.size > 1 else float("nan")
            fh.write(f"{r['chr']}\t{r['start']}\t{r['end']}\t{r['ATAC_signal']}\t"
                     f"{r['accessibility_breadth']}\t{r['cCRE_class']}\t{r['ctcf_motif']}\t"
                     f"{float(np.mean(m)):.5f}\t{mcf7:.5f}\t{bep:.5f}\t"
                     f"{float(seg.max()):.5f}\t{float(m.std()):.5f}\n")
        fh.flush(); done.add(key)
        json.dump([list(k) for k in done], open(STATE, "w"))
        if i % 25 == 0 or i == len(todo):
            el = time.time() - t0
            print(f"    {i}/{len(todo)}  {el/i:.1f}s each  eta {(len(todo)-i)*el/i/60:.0f} min",
                  flush=True)
    fh.close(); print("DONE_AG_ATAC")

main()
