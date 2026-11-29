#!/usr/bin/env python3
"""Deterministic synthetic CG trajectory generator for MuSSIC golden-reference
data, used to validate isotope-mixing (Slice 8). A gas of single-bead
"molecules" (each molecule IS one bead, BA = 3x AT1) - no second bead type and
no intramolecular bonds at all, so the weighted total F_CG(Q) depends only on
the self/single-bead scattering term and the (trivial, single-type) unbound
pair term, isolating isotope-mixing's effect on those two pieces from any
intramolecular cross-term complexity. Fixed seed, stdlib-only -> fully
reproducible, no third-party deps.
"""
import random

SEED = 20261129
N_MOLECULES = 200
BOX = 40.0  # cubic box, Angstroms
N_FRAMES = 3
OUT = "CG_trajectory"

rng = random.Random(SEED)

with open(OUT, "w") as fh:
    for frame in range(N_FRAMES):
        fh.write(f"{N_MOLECULES}\n")
        fh.write(f"frame {frame + 1}\n")
        for m in range(N_MOLECULES):
            x, y, z = (rng.uniform(0.0, BOX) for _ in range(3))
            fh.write(f"BA {x:.6f} {y:.6f} {z:.6f}\n")

print(f"wrote {N_FRAMES} frames, {N_MOLECULES} beads/frame, to {OUT}")
