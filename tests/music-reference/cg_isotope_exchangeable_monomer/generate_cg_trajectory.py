#!/usr/bin/env python3
"""Deterministic synthetic CG trajectory generator for MuSSIC golden-reference
data, used to validate exchangeable-atom pooling (Slice 8). Same "monomer gas"
design as cg_isotope_mix_monomer/ (every molecule is a single bead BA, no
second bead type, no intramolecular bonds), but BA here is 2xAT1 + 1xAT2,
both AT1 and AT2 flagged exchangeable, to exercise MuSSIC's system-wide
exchangeable-atom scattering-length pooling (neutronsq_cg.F:131-159) in
isolation from both the self-term mixing (Slice 8, mix_flag) and
intramolecular cross-term mixing (Slice 9) mechanisms. Fixed seed,
stdlib-only -> fully reproducible, no third-party deps.
"""
import random

SEED = 20261130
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
