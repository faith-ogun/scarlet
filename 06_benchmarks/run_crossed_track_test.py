"""CROSSED-TRACK TEST. Does AlphaGenome resolve cell type, or does it only predict whatever. Part of the SCARLET analysis code (06_benchmarks). Paths are placeholders; see the repository README."""
import csv, json, os, time
import numpy as np
from alphagenome.models import dna_client
from alphagenome.data import genome

ROOT  = "/path/to/scarlet"
PEAKS = f"{ROOT}/analysis/alphagenome/outputs/_atlas_peaks.tsv"
OUT   = f"{ROOT}/analysis/alphagenome/outputs/crossed_track_test.tsv"
STATE = f"{ROOT}/analysis/alphagenome/outputs/_crossed_windows_done.json"
WIN   = dna_client.SEQUENCE_LENGTH_1MB
SEED  = 20261004

# queried track -> the atlas state it is matched to. Order is the column order of the output.
TERMS = [
    ("EFO:0001203",    "mcf7",   "epi"),   # MCF-7
    ("UBERON:0008367", "brepi",  "epi"),   # breast epithelium
    ("CL:0000236",     "bcell",  "lym"),   # B cell          -> B_cell
    ("CL:0000624",     "cd4t",   "lym"),   # CD4+ ab T cell  -> CD4_T
    ("CL:0000625",     "cd8t",   "lym"),   # CD8+ ab T cell  -> CD8_T
    ("CL:0000623",     "nk",     "lym"),   # natural killer  -> NK
    ("CL:0000792",     "treg",   "lym"),   # regulatory T    -> Treg
]
CURIES = [t[0] for t in TERMS]
NAMES  = [t[1] for t in TERMS]

def main():
    rows = list(csv.DictReader(open(PEAKS), delimiter="\t"))
    byw = {}
    for r in rows:
        mid = (int(r["start"]) + int(r["end"])) // 2
        anchor = (mid // (WIN // 2)) * (WIN // 2)
        byw.setdefault((r["chr"], anchor), []).append((mid, r))
    print(f"  {len(rows):,} peaks in {len(byw):,} windows", flush=True)

    done = {tuple(x) for x in json.load(open(STATE))} if os.path.exists(STATE) else set()
    todo = sorted(byw)
    np.random.default_rng(SEED).shuffle(todo)          # unbiased if stopped early
    todo = [k for k in todo if k not in done]
    print(f"  {len(done)} done, {len(todo)} this pass", flush=True)

    client = dna_client.create(os.environ["ALPHAGENOME_API_KEY"])
    new = not os.path.exists(OUT)
    fh = open(OUT, "a")
    if new:
        fh.write("chr\tstart\tend\tbreadth\t" + "\t".join(f"ag_{n}" for n in NAMES) + "\n")

    t0, fails, checked = time.time(), 0, False
    for i, key in enumerate(todo, 1):
        c, anchor = key
        try:
            at = client.predict_interval(
                interval=genome.Interval(c, anchor, anchor + WIN),
                requested_outputs=[dna_client.OutputType.ATAC],
                ontology_terms=CURIES).atac
        except Exception as e:
            fails += 1
            print(f"    {c}:{anchor} FAILED {type(e).__name__}: {str(e)[:120]}", flush=True)
            if fails > 40:
                raise SystemExit(f"ABORTING: {fails} window failures, something is wrong")
            continue
        v = at.values
        if not checked:
            # the API returns tracks in ITS order, not the order asked for, so bind columns by
            # curie rather than trusting position. Getting this wrong would silently transpose
            # the whole diagonal and invert the answer.
            got = at.metadata["ontology_curie"].astype(str).tolist()
            col = [got.index(x) for x in CURIES]
            print(f"    {v.shape[1]} tracks: {at.metadata['biosample_name'].astype(str).tolist()}", flush=True)
            checked = True
        res = WIN // v.shape[0]
        for mid, r in byw[key]:
            s0 = max((int(r["start"]) - anchor) // res, 0)
            e0 = min((int(r["end"]) - anchor) // res, v.shape[0])
            if e0 - s0 < 10: continue
            m = v[s0:e0, :].mean(0)                     # mean over the peak, as in the original run
            fh.write(f"{r['chr']}\t{r['start']}\t{r['end']}\t{r['accessibility_breadth']}\t"
                     + "\t".join(f"{float(m[j]):.5f}" for j in col) + "\n")
        fh.flush(); done.add(key)
        json.dump([list(k) for k in done], open(STATE, "w"))
        if i % 25 == 0 or i == len(todo):
            el = time.time() - t0
            print(f"    {i}/{len(todo)}  {el/i:.2f}s each  eta {(len(todo)-i)*el/i/60:.0f} min  "
                  f"({fails} failed)", flush=True)
    print(f"DONE {len(done)} windows, {fails} failures", flush=True)

main()
