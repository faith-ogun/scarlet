#!/usr/bin/env python3
"""ChIP-Atlas bed05 peak calls (Q < 1e-05, hg38) for the H3K27ac tracks, so test 2 can run. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import glob, os, re, subprocess
D = "/path/to/project/FERR/data/gse85158"
n = 0
for bw in sorted(glob.glob(f"{D}/*H3K27ac*.bw")):
    m = re.search(r"(SRX\d+)", os.path.basename(bw))
    if not m: continue
    s = m.group(1)
    out = bw.replace(".bw", ".bed")
    if os.path.exists(out) and os.path.getsize(out) > 10000:
        print(f"  have {os.path.basename(out)}"); n += 1; continue
    url = f"https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05/{s}.05.bed"
    subprocess.run(["curl","-sL","-f","--retry","3","-o",out,url])
    ok = os.path.exists(out) and os.path.getsize(out) > 10000
    lines = sum(1 for _ in open(out)) if ok else 0
    print(f"  {'ok  ' if ok else 'FAIL'} {os.path.basename(out):40s} {lines:>7,} peaks")
    n += ok
    if not ok and os.path.exists(out): os.remove(out)
print(f"  peak files: {n}")
