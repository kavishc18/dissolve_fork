"""Convert the LAMMPS dump to the plain xyz trajectory format read by both MuSSIC (CG_trajectory)
and Dissolve's ImportTrajectory: per frame a count line, a comment line, then 'label x y z'.
Beads are written in molecule order (CE, C3, C3, CE per molecule), coordinates wrapped into the box.
"""
import sys

L = 84.9147
labels = {1: "CE", 2: "C3"}
out = open(sys.argv[2], "w")
nframes = 0
with open(sys.argv[1]) as f:
    while True:
        line = f.readline()
        if not line:
            break
        if line.startswith("ITEM: TIMESTEP"):
            step = int(f.readline())
            f.readline()
            n = int(f.readline())
            for _ in range(4):
                f.readline()  # box bounds header + 3 lines
            f.readline()  # ITEM: ATOMS ...
            rows = []
            for _ in range(n):
                i, mol, t, x, y, z = f.readline().split()
                rows.append((int(i), int(t), float(x) % L, float(y) % L, float(z) % L))
            rows.sort()
            nframes += 1
            out.write(f"{n}\nframe {nframes} (LAMMPS step {step})\n")
            for _, t, x, y, z in rows:
                out.write(f"{labels[t]} {x:.6f} {y:.6f} {z:.6f}\n")
out.close()
print(nframes, "frames written to", sys.argv[2])
