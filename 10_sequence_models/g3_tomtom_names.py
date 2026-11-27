#!/usr/bin/env python3
"""Figure 5 step 3: read the TOMTOM match for every pattern out of the modisco reports. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import csv, glob, os, re, collections

L2B = "/path/to/tier2/layer2b"
WORK = os.environ.get("L2B_WORK", f"{L2B}/work")
OUT = os.environ.get("L2B_OUT", f"{L2B}/grammar")
G1 = os.environ.get("L2B_G1", "")          # released g1_patterns.csv, for the row-count check
WANT = ["pattern", "num_seqlets", "match0", "qval0", "match1", "qval1", "match2", "qval2"]


def strip(c):
    return re.sub(r"<[^>]+>", "", c).strip()


rows = []
for d in sorted(glob.glob(f"{WORK}/*/chrombpnet_own*")):
    h = f"{d}/evaluation/modisco_profile/motifs.html"
    if not os.path.exists(h):
        continue
    ct = os.path.basename(os.path.dirname(d))
    html = open(h, errors="ignore").read()
    hdr = [strip(t) for t in re.findall(r"<th>(.*?)</th>", html, re.S)]
    missing = [w for w in WANT if w not in hdr]
    if missing:
        raise SystemExit(f"{ct}: report header is missing {missing}; header was {hdr}")
    ix = {w: hdr.index(w) for w in WANT}
    n_ct = 0
    for tr in re.findall(r"<tr>(.*?)</tr>", html, re.S):
        tds = [strip(c) for c in re.findall(r"<td>(.*?)</td>", tr, re.S)]
        if not tds or "pattern" not in tds[0]:
            continue
        if len(tds) != len(hdr):
            raise SystemExit(f"{ct}: row has {len(tds)} cells against {len(hdr)} headers: {tds[:3]}")
        g = lambda w: tds[ix[w]]
        sign, pname = g("pattern").split(".", 1)
        rows.append(dict(cell_type=ct, sign=sign, pattern=pname,
                         key=f"{ct}|{sign}|{pname}", n_seqlets=g("num_seqlets"),
                         match0=g("match0"), qval0=g("qval0"),
                         match1=g("match1"), qval1=g("qval1"),
                         match2=g("match2"), qval2=g("qval2")))
        n_ct += 1
    print(f"  {ct:26s} {n_ct:>4d} rows")

if G1:
    want = collections.Counter(r["cell_type"] for r in csv.DictReader(open(G1)))
    got = collections.Counter(r["cell_type"] for r in rows)
    bad = {k: (got.get(k, 0), v) for k, v in want.items() if got.get(k, 0) != v}
    if bad:
        raise SystemExit(f"rows parsed against released patterns differ: {bad}")
    print(f"  row counts match the released pattern table in all {len(want)} cell types")

with open(f"{OUT}/g3_tomtom.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

named = sum(1 for r in rows if r["match0"])
qs = sorted(float(r["qval0"]) for r in rows if r["qval0"] and r["qval0"].lower() != "nan")  # 5 rows carry no match
print(f"\n{len(rows)} patterns, {named} with a TOMTOM match printed")
if qs:
    import statistics
    print(f"  qval0: min {qs[0]:.3g}  median {statistics.median(qs):.3g}  max {qs[-1]:.3g}")
    for t in (0.05, 0.01, 0.001):
        print(f"  qval0 <= {t:<6g} {sum(1 for q in qs if q <= t):>5d} of {len(rows)}")
print(f"wrote {OUT}/g3_tomtom.csv")
