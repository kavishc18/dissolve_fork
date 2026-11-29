#!/usr/bin/env python3
"""Deterministic synthetic CG trajectory generator for MuSSIC golden-reference
data, used to validate NPT (growing-box) handling (Slice 10). A gas of
single-bead "molecules" (every molecule is one bead BA = 1xAT1), with the
cubic box genuinely growing frame-to-frame (20 -> 30 -> 40 Angstroms) - under
MuSSIC's "ensemble: NPT", each frame's second header line carries the box
dimensions directly (rdtraj_cg.F:41-45) instead of a comment, and the
bead-bead cutoff/bin count is re-derived from the CURRENT frame's box every
frame (rdtraj_cg.F:63-89), growing monotonically as the trajectory
progresses. Positions are uniform-random within each frame's own (different-
sized) box. Fixed seed, stdlib-only -> fully reproducible, no third-party
deps.
"""
import random

SEED = 20261201
N_MOLECULES = 150
BOX_SIZES = [20.0, 30.0, 40.0]  # cubic box, Angstroms, genuinely growing per frame
OUT = "CG_trajectory"

rng = random.Random(SEED)

with open(OUT, "w") as fh:
    for box in BOX_SIZES:
        fh.write(f"{N_MOLECULES}\n")
        fh.write(f"{box:.6f} {box:.6f} {box:.6f}\n")
        for m in range(N_MOLECULES):
            x, y, z = (rng.uniform(0.0, box) for _ in range(3))
            fh.write(f"BA {x:.6f} {y:.6f} {z:.6f}\n")

print(f"wrote {len(BOX_SIZES)} frames, {N_MOLECULES} beads/frame, to {OUT}")
