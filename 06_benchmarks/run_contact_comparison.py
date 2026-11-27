#!/usr/bin/env python3
"""AlphaGenome predicted contact against SCARLET's measured HiChIP contact on the peak-to-gene links, read from 1 Mb windows (needs ALPHAGENOME_API_KEY; checkpointed per window). Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv, json, os, re, sys, time
import numpy as np

ROOT = "/path/to/scarlet"
LINKS = f"{ROOT}/analysis/layer3_peak2gene/outputs/A7_link_contact.csv"
OUT = f"{ROOT}/analysis/alphagenome/outputs/predicted_vs_measured_contact.tsv"
STATE = f"{ROOT}/analysis/alphagenome/outputs/_windows_done.json"
LIMIT = int(os.environ.get("AG_LIMIT", "0"))          # 0 = all windows

from alphagenome.models import dna_client
from alphagenome.data import genome
WIN = dna_client.SEQUENCE_LENGTH_1MB                   # 1,048,576
RES = 2048

def load_links():
    rows = []
    with open(LINKS) as fh:
        for r in csv.DictReader(fh):
            m = re.match(r"^(chr[\w]+):(\d+)-(\d+)$", r["peak"])
            if not m or r["kr_luminal"] in ("", "NA"): continue
            c, s, e = m.group(1), int(m.group(2)), int(m.group(3))
            pmid = (s + e) // 2
            tss = pmid + int(r["dist"])                # dist is signed, peak -> TSS
            rows.append((c, pmid, tss, r))
    return rows

def main():
    links = load_links()
    print(f"  {len(links):,} links with measured contact")
    # assign to a window anchored so both ends fall inside
    byw = {}
    dropped = 0
    for c, pmid, tss, r in links:
        lo, hi = min(pmid, tss), max(pmid, tss)
        if hi - lo >= WIN: dropped += 1; continue
        anchor = (lo // (WIN // 2)) * (WIN // 2)       # half-overlapping tiles
        if hi >= anchor + WIN:
            anchor = anchor - (WIN // 2)
            if anchor < 0 or hi >= anchor + WIN: dropped += 1; continue
        byw.setdefault((c, anchor), []).append((pmid, tss, r))
    print(f"  {len(byw):,} windows cover them; {dropped} links dropped as unspannable")

    done = set()
    if os.path.exists(STATE): done = set(tuple(x) for x in json.load(open(STATE)))
    todo = [k for k in sorted(byw) if list(k) not in [list(d) for d in done]]
    if LIMIT: todo = todo[:LIMIT]
    print(f"  {len(done)} windows already done, {len(todo)} to run this pass")

    client = dna_client.create(os.environ["ALPHAGENOME_API_KEY"])
    new = not os.path.exists(OUT)
    fh = open(OUT, "a")
    if new:
        fh.write("peak\tgene\tdist\tkr_luminal\tkr_basal\tkr_HER2\t"
                 "ag_mean\tag_sd\tag_min\tag_max\tn_tracks\n")
    t0 = time.time()
    for i, key in enumerate(todo, 1):
        c, anchor = key
        try:
            iv = genome.Interval(c, anchor, anchor + WIN)
            pr = client.predict_interval(interval=iv,
                                         requested_outputs=[dna_client.OutputType.CONTACT_MAPS],
                                         ontology_terms=None)
            v = pr.contact_maps.values                 # (512, 512, 28)
        except Exception as e:
            print(f"    window {c}:{anchor} FAILED {type(e).__name__}: {str(e)[:120]}")
            continue
        nb = v.shape[0]
        for pmid, tss, r in byw[key]:
            bi, bj = (pmid - anchor) // RES, (tss - anchor) // RES
            if not (0 <= bi < nb and 0 <= bj < nb): continue
            cell = v[bi, bj, :]
            fh.write(f"{r['peak']}\t{r['gene']}\t{r['dist']}\t{r['kr_luminal']}\t"
                     f"{r['kr_basal']}\t{r['kr_HER2']}\t{float(np.mean(cell)):.5f}\t"
                     f"{float(np.std(cell)):.5f}\t{float(np.min(cell)):.5f}\t"
                     f"{float(np.max(cell)):.5f}\t{cell.size}\n")
        fh.flush()
        done.add(key)
        json.dump([list(k) for k in done], open(STATE, "w"))
        if i % 10 == 0 or i == len(todo):
            el = time.time() - t0
            print(f"    {i}/{len(todo)} windows  {el/i:.1f}s each  "
                  f"eta {(len(todo)-i)*el/i/60:.0f} min", flush=True)
    fh.close()
    print(f"  wrote {OUT}")
    print("DONE_AG_CONTACT")

main()
