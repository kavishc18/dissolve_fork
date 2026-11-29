#!/usr/bin/env python3
"""Convert the MuSSIC-format CG_trajectory (natoms line, 'boxx boxy boxz'
header, then 'label x y z' lines per frame) into Dissolve's "hisf" (formatted
DL_POLY HISTORY, no file-level header) trajectory format, so the SAME
positions/box used to generate the real MuSSIC reference output
(tests/music-reference/cg_npt_growing_box/) can be fed to Dissolve's
ImportTrajectory module. Per-frame hisf syntax (src/io/import/
trajectory_dlpoly.cpp, format keyword 'hisf'):
    timestep <n> <natoms> <keytrj=0> <imcon=1> <tstep>
    ax ay az      (cell row 1)
    bx by bz      (cell row 2)
    cx cy cz      (cell row 3)
    <atom name/id line - content ignored, just skipped>
    rx ry rz
    ... (natoms times)
"""
import sys

SRC = "CG_trajectory"
OUT = "cg_npt_growing_box.hisf"

with open(SRC) as fh:
    lines = [l.rstrip("\n") for l in fh]

idx = 0
frameIndex = 0
with open(OUT, "w") as out:
    while idx < len(lines) and lines[idx].strip() != "":
        natoms = int(lines[idx]); idx += 1
        boxx, boxy, boxz = (float(v) for v in lines[idx].split()); idx += 1
        frameIndex += 1
        out.write(f"timestep {frameIndex} {natoms} 0 1 0.001\n")
        out.write(f"{boxx:.6f} 0.000000 0.000000\n")
        out.write(f"0.000000 {boxy:.6f} 0.000000\n")
        out.write(f"0.000000 0.000000 {boxz:.6f}\n")
        for i in range(natoms):
            parts = lines[idx].split(); idx += 1
            label, x, y, z = parts[0], float(parts[1]), float(parts[2]), float(parts[3])
            out.write(f"{label}  {i + 1}\n")
            out.write(f"{x:.6f} {y:.6f} {z:.6f}\n")

print(f"wrote {frameIndex} frames to {OUT}")
