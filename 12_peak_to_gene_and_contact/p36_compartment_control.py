#!/usr/bin/env python3
"""Is 's lineage-contact result folding, or is it compartment?. Part of the SCARLET analysis code (12_peak_to_gene_and_contact). Paths are placeholders; see the repository README."""
import collections
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l3_retest_signflip_contact import mwu_z

ROOT = "/path/to/scarlet"
L3 = f"{ROOT}/analysis/layer3_peak2gene"
COMP = f"{L3}/data/yost_contact/yost_compartments_100kb.npz"
OUT = f"{L3}/outputs/abc_yost"


def load_comp():
    if not os.path.exists(COMP):
        sys.exit(f"no compartment file at {COMP}\n"
                 f"  run hpc/FERR/scripts/45_yost_compartments.sh and copy the npz down first")
    z = np.load(COMP)
    res = int(z["_resolution"][0])
    ev = {}
    for arm in ("luminal", "basal"):
        for c in z["_chroms"]:
            k = f"ev_{arm}_{c}"
            if k in z:
                ev[(arm, str(c))] = z[k]
    return ev, res


def comp_of(ev, arm, chrom, pos, res):
    """A (+1), B (-1) or unknown (0) for one coordinate in one arm."""
    a = ev.get((arm, chrom.replace("chr", "")))
    if a is None:
        return 0
    b = pos // res
    if b < 0 or b >= len(a) or not np.isfinite(a[b]):
        return 0
    return 1 if a[b] > 0 else -1


def main():
    ev, res = load_comp()
    print("=" * 96)
    print("P36: is P27 folding, or is it compartment?")
    print("=" * 96)
    print(f"compartments at {res//1000} kb, {len({k[1] for k in ev})} chromosomes per arm\n")

    # Rebuild P27's pair table by re-running its own loader, so the pairs are identical.
    import p27_lineage_contact as P27
    pairs = P27.build_pairs() if hasattr(P27, "build_pairs") else None
    if pairs is None:
        sys.exit("p27_lineage_contact.py has no build_pairs(); refactor it to expose one so this\n"
                 "control scores exactly the same pairs rather than a lookalike set.")

    rows = []
    for rec in pairs:
        c, peak_mid, tss, grp, lr = (rec["chrom"], rec["peak_mid"], rec["tss"],
                                     rec["group"], rec["log2_lum_basal"])
        cl_p, cb_p = comp_of(ev, "luminal", c, peak_mid, res), comp_of(ev, "basal", c, peak_mid, res)
        cl_g, cb_g = comp_of(ev, "luminal", c, tss, res), comp_of(ev, "basal", c, tss, res)
        rows.append(dict(group=grp, lr=lr, cl_p=cl_p, cb_p=cb_p, cl_g=cl_g, cb_g=cb_g,
                         stable=(cl_p == cb_p != 0 and cl_g == cb_g != 0),
                         allA=(cl_p == cb_p == cl_g == cb_g == 1)))
    print(f"{len(rows):,} pairs carried compartment calls in both arms\n")

    # ---- 1. do luminal-opened regions switch compartment between arms? ----
    print("=" * 96)
    print("1. Compartment switching at the peak, by which subtype opens it")
    print("=" * 96)
    print(f"{'opened by':16s} {'n':>8s} {'A in both':>10s} {'B in both':>10s} "
          f"{'A lum / B bas':>14s} {'B lum / A bas':>14s}")
    for grp in ("Luminal", "Basal", "HER2", "Luminal_TamR"):
        g = [r for r in rows if r["group"] == grp]
        if not g:
            continue
        aa = sum(1 for r in g if r["cl_p"] == 1 and r["cb_p"] == 1)
        bb = sum(1 for r in g if r["cl_p"] == -1 and r["cb_p"] == -1)
        ab = sum(1 for r in g if r["cl_p"] == 1 and r["cb_p"] == -1)
        ba = sum(1 for r in g if r["cl_p"] == -1 and r["cb_p"] == 1)
        n = len(g)
        print(f"{grp:16s} {n:8,d} {100*aa/n:9.1f}% {100*bb/n:9.1f}% "
              f"{100*ab/n:13.1f}% {100*ba/n:13.1f}%")
    print("\n  a large 'A lum / B bas' column at Luminal-opened peaks would mean the objection bites")
    # SAVED, 28 September. This table was printed and never written, so Figure 6 panel e had no
    # machine-readable source for the second finding and would have had to quote the log.
    import csv as _csv
    with open(f"{OUT}/p36_compartment_asymmetry.csv", "w", newline="") as _fh:
        _w = _csv.writer(_fh)
        _w.writerow(["opened_by", "n", "A_both", "B_both", "A_lum_B_bas", "B_lum_A_bas"])
        for grp in ("Luminal", "Basal", "HER2", "Luminal_TamR"):
            g = [r for r in rows if r["group"] == grp]
            if not g:
                continue
            n = len(g)
            _w.writerow([grp, n,
                         round(100 * sum(1 for r in g if r["cl_p"] == 1 and r["cb_p"] == 1) / n, 2),
                         round(100 * sum(1 for r in g if r["cl_p"] == -1 and r["cb_p"] == -1) / n, 2),
                         round(100 * sum(1 for r in g if r["cl_p"] == 1 and r["cb_p"] == -1) / n, 2),
                         round(100 * sum(1 for r in g if r["cl_p"] == -1 and r["cb_p"] == 1) / n, 2)])

    # ---- 2 and 3. re-run the P27 contrast inside compartment-controlled strata ----
    _strata = []

    def contrast(sel, label):
        lum = np.array([r["lr"] for r in rows if r["group"] == "Luminal" and sel(r)])
        bas = np.array([r["lr"] for r in rows if r["group"] == "Basal" and sel(r)])
        if len(lum) < 30 or len(bas) < 30:
            print(f"{label:44s} too few pairs ({len(lum)} / {len(bas)})")
            return None
        z = mwu_z(lum, bas)
        d = float(np.median(lum) - np.median(bas))
        print(f"{label:44s} {len(lum):7,d} {len(bas):7,d} {d:+9.4f} {z:+9.1f}")
        _strata.append(dict(stratum=label, n_luminal=len(lum), n_basal=len(bas),
                            median_difference=round(d, 4), mwu_z=round(z, 4)))
        return z

    print("\n" + "=" * 96)
    print("2 and 3. The P27 contrast, inside compartment-controlled strata")
    print("=" * 96)
    print(f"{'stratum':44s} {'n lum':>7s} {'n bas':>7s} {'med diff':>9s} {'MWU z':>9s}")
    z_all = contrast(lambda r: True, "all pairs (this is P27 as published)")
    z_stable = contrast(lambda r: r["stable"], "compartment IDENTICAL in both arms")
    z_allA = contrast(lambda r: r["allA"], "both anchors in A, in both arms")
    # the per-stratum n and median difference, which p36_compartment_control.csv never carried
    with open(f"{OUT}/p36_strata.csv", "w", newline="") as _fh:
        _w = _csv.DictWriter(_fh, fieldnames=list(_strata[0].keys()))
        _w.writeheader(); _w.writerows(_strata)

    print("\n" + "=" * 96)
    if z_stable is None:
        print("  NOT ENOUGH PAIRS to judge. Report that, do not report a verdict.")
    elif z_stable > 3:
        print(f"""  THE EFFECT IS NOT A COMPARTMENT SWITCH. Restricting to pairs whose compartment is
  identical in both arms leaves z = {z_stable:+.1f}, against {z_all:+.1f} for the full set. No pair in
  this stratum can have changed compartment between arms, so whatever is producing the
  difference is operating within a fixed compartment assignment. That is the reading P27
  claims, and it now has its control.""")
    elif z_stable > 0:
        print(f"""  PARTLY COMPARTMENT. z falls from {z_all:+.1f} to {z_stable:+.1f} once compartment switching is
  removed. The effect survives in direction but a meaningful share of it was compartment.
  Report both numbers and let the smaller one carry the claim.""")
    else:
        print(f"""  THE EFFECT WAS COMPARTMENT. Holding compartment fixed removes it entirely
  (z = {z_stable:+.1f}). P27 must be restated: it is a statement about A/B compartment
  membership following lineage, not about enhancer-promoter folding. That is still a
  result, and it is a different one.""")
    print("=" * 96)

    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/p36_compartment_control.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["stratum", "z", "n_pairs_total"])
        for nm, z in (("all pairs", z_all), ("compartment identical in both arms", z_stable),
                      ("both anchors A in both arms", z_allA)):
            w.writerow([nm, "" if z is None else f"{z:.4f}", len(rows)])
    print(f"\nwrote {OUT}/p36_compartment_control.csv")


if __name__ == "__main__":
    main()
