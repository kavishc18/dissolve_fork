"""Build a LAMMPS data file for coarse-grained dodecane, following MuSSIC's own
usability_tests/dodecane model: 1600 molecules, 4 beads each (CE-C3-C3-CE), box 84.9147 A.

Bead types: 1 = CE (CH3-CH2-CH2, 43.09 amu), 2 = C3 (CH2-CH2-CH2, 42.08 amu).
Molecules start as straight chains on a cubic lattice with random orientations; a soft-potential
push-off in the LAMMPS input removes any overlaps before the real force field is switched on.
"""
import math
import random

random.seed(20261221)

L = 84.9147
NMOL = 1600
BOND = 3.9  # A, initial bead-bead spacing (equals the bond r0 in the force field)
NLAT = 12   # 12^3 = 1728 lattice sites, 1600 used

sites = [(i, j, k) for i in range(NLAT) for j in range(NLAT) for k in range(NLAT)]
random.shuffle(sites)
sites = sites[:NMOL]
a = L / NLAT

atoms, bonds, angles = [], [], []
aid = 0
for m, (i, j, k) in enumerate(sites, start=1):
    cx, cy, cz = (i + 0.5) * a, (j + 0.5) * a, (k + 0.5) * a
    # random unit vector
    z = random.uniform(-1, 1)
    phi = random.uniform(0, 2 * math.pi)
    r = math.sqrt(1 - z * z)
    ux, uy, uz = r * math.cos(phi), r * math.sin(phi), z
    ids = []
    for b in range(4):
        s = (b - 1.5) * BOND
        x, y, zz = (cx + s * ux) % L, (cy + s * uy) % L, (cz + s * uz) % L
        aid += 1
        btype = 1 if b in (0, 3) else 2
        atoms.append((aid, m, btype, x, y, zz))
        ids.append(aid)
    for b in range(3):
        bonds.append((len(bonds) + 1, 1, ids[b], ids[b + 1]))
    for b in range(2):
        angles.append((len(angles) + 1, 1, ids[b], ids[b + 1], ids[b + 2]))

with open("dodecane_cg.data", "w") as f:
    f.write("CG dodecane, MuSSIC dodecane model (CE-C3-C3-CE)\n\n")
    f.write(f"{len(atoms)} atoms\n{len(bonds)} bonds\n{len(angles)} angles\n\n")
    f.write("2 atom types\n1 bond types\n1 angle types\n\n")
    f.write(f"0.0 {L} xlo xhi\n0.0 {L} ylo yhi\n0.0 {L} zlo zhi\n\n")
    f.write("Masses\n\n1 43.09\n2 42.08\n\n")
    f.write("Atoms # molecular\n\n")
    for a_ in atoms:
        f.write("%d %d %d %.6f %.6f %.6f\n" % a_)
    f.write("\nBonds\n\n")
    for b_ in bonds:
        f.write("%d %d %d %d\n" % b_)
    f.write("\nAngles\n\n")
    for g in angles:
        f.write("%d %d %d %d %d\n" % g)
print(len(atoms), "beads,", len(bonds), "bonds,", len(angles), "angles")
