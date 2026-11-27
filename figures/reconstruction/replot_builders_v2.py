#!/usr/bin/env python3
"""The eight builder panels the ten-figure layout replots at a set size, written into the v2 bundle under the names produce_final.py reads. Each builder runs with the size settings below; a builder's default output is left as it was. Part of the SCARLET analysis code (figures). Paths are placeholders; see the repository README.

    python3 figures/reconstruction/replot_builders_v2.py            # all eight
    python3 figures/reconstruction/replot_builders_v2.py NF2a NF8f  # named panels
"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.dirname(HERE)
V2 = os.path.join(os.environ.get("RECON_DIR", f"{HERE}/out"), "v2", "panels")
EXTS = ("pdf", "png", "svg")
TMP = "{TMP}"          # stands for a fresh temporary folder, given to builders that take an output setting

# new panel, builder, arguments, settings, where the builder writes the panel. A path that does not
# start with {TMP} is the builder's own default output, which is saved first and put back afterwards.
REPLOTS = [
    ("NF1/NF1b_cohort_oncoprint", "Figure1/build_A_cohort_oncoprint.py", [],
     {"A_WIDTH_MM": "162"}, "Figure1/A_cohort_oncoprint"),
    ("NF2/NF2a_size_and_depth", "Figure2/build_figure2_benchmark.py", ["a"],
     {"F2_OUT": TMP, "F2A_WIDTH_MM": "162"}, f"{TMP}/a/F2a_size_and_depth"),
    ("NF2/NF2b_copynumber_artefact", "Figure2/build_figure2_benchmark.py", ["b"],
     {"F2_OUT": TMP, "F2C_WIDTH_MM": "79"}, f"{TMP}/b/F2b_copynumber_artefact"),
    ("NF4/NF4b_arch_per_cohort", "Figure3/build_F3_hierarchy.py", ["c"],
     {"F3_OUT": TMP, "F3C_W": "162", "F3C_H": "47"}, f"{TMP}/F3c_arch_per_cohort"),
    ("NF4/NF4d_motif_cascade_103mm", "Figure3/build_F3_hierarchy.py", ["d"],
     {"F3_OUT": TMP, "F3D_W": "103", "F3D_H": "68"}, f"{TMP}/F3d_motif_cascade"),
    ("NF4/NF4e_within_library_pairing_compact", "FigureS9/build_S7_patient_privacy.py", ["b"],
     {"S7_OUT": TMP, "S7B_W": "55", "S7B_H": "68"}, f"{TMP}/S7b_within_library_pairing"),
    ("NF7/NF7b_link_distance", "Figure6/build_F6e_link_range.py", ["79", "58"],
     {}, "Figure6/panels/e/F6e_link_range"),
    ("NF8/NF8f_ccnd1_locus_fullwidth", "Figure6/build_F6i_ccnd1_tracks.py", [],
     {"F6I_OUT": TMP, "F6I_DRAWN_MM": "162", "F6I_PLACED_MM": "162", "F6I_H_MM": "82", "F6I_GENE_MM": "19"},
     f"{TMP}/F6i_ccnd1_tracks"),
]


def run(new, script, args, env, made):
    with tempfile.TemporaryDirectory() as tmp:
        env = {k: v.replace(TMP, tmp) for k, v in env.items()}
        for k, v in env.items():                    # builders expect their letter folders to exist
            if k.endswith("_OUT"):
                for L in "abcdefgh":
                    os.makedirs(f"{v}/{L}", exist_ok=True)
        own = not made.startswith(TMP)
        made = made.replace(TMP, tmp) if not own else f"{FIGS}/{made}"
        keep = {}
        if own:                                     # save the default build this run overwrites
            for e in EXTS:
                if os.path.exists(f"{made}.{e}"):
                    keep[e] = f"{tmp}/default.{e}"
                    shutil.copy2(f"{made}.{e}", keep[e])
        r = subprocess.run([sys.executable, f"{FIGS}/{script}", *args], env=dict(os.environ, **env),
                           cwd=FIGS, capture_output=True, text=True)
        print("\n".join(r.stdout.strip().splitlines()[-6:]))
        try:
            if r.returncode:
                print(r.stderr[-3000:])
                sys.exit(f"{new} failed")
            os.makedirs(os.path.dirname(f"{V2}/{new}"), exist_ok=True)
            for e in EXTS:
                shutil.copyfile(f"{made}.{e}", f"{V2}/{new}.{e}")
        finally:
            if own:
                for e in EXTS:
                    if e in keep:
                        shutil.copy2(keep[e], f"{made}.{e}")
                    elif os.path.exists(f"{made}.{e}"):
                        os.remove(f"{made}.{e}")
    print(f"  {new}  <- {script} {' '.join(args)} {' '.join(f'{k}={v}' for k, v in env.items())}")


if __name__ == "__main__":
    want = sys.argv[1:]
    for new, script, args, env, made in REPLOTS:
        if want and os.path.basename(new).split("_")[0] not in want:
            continue
        print(f"\n=== {new}")
        run(new, script, args, env, made)
