# MuSSIC — Architecture Notes

> Local working notes only. Not for commit/push. Produced by reading the actual
> Fortran source, `.inc` headers, `MuSSIC_documentation.pdf`, and the
> `usability_tests/` example inputs at `/home/kc1806/projects/MuSSIC`
> (git remote: `https://github.com/disorderedmaterials/MuSSIC.git`, local HEAD
> `d9c14d0`). Every non-trivial claim below is cited to a specific file:line.
> Where the source and the documentation disagree, or where something could
> not be resolved from source+docs, this is called out explicitly rather than
> guessed.

Note on naming: the plan document calls this codebase "MUSIC"; the actual
project name in the repo/docs/README is **MuSSIC** — "**Mu**ltiscale
**S**imulation **S**cattering **I**ntensity **C**alculator". Binary name:
`scattcg`. Authors per `MuSSIC_documentation.pdf` p.1: HB Kolli, T Youngs,
G Jiménez-Serratos, TF Headen (STFC, UK, March 2024).

---

## 1. Purpose & physics method

MuSSIC computes **neutron scattering structure factors** — partial/total
radial distribution functions `g(r)` and partial/total structure factors
`S(Q)`/`F(Q)` — either directly from an **atomistic** MD trajectory, or from a
**coarse-grained (CG)** bead trajectory, and can also **map** an atomistic
trajectory onto CG beads on the fly (README.md:9-16; `src/main.F:8-23`).

It targets disordered/liquid-like soft-matter systems: polymer melts and
surfactant micelles in water (README.md:8-9; tested systems in
`usability_tests/`: dodecane melt, SDS+water, C16TAB+water, PA66 polymer).

The method is explicitly the **coarse-grained Empirical Potential Structure
Refinement (EPSR) scattering model of Alan Soper**, *Biochim. Biophys. Acta*
1861(6), 2017, 1652–1660 (`MuSSIC_documentation.pdf` p.2 "About MuSSIC";
cross-checked, not just taken on trust — see §5 below for how the code
implements each term of that model).

### Atomistic physics (documentation pp.2-7, verified against `neutronsq.F`)

- Differential cross-section: `d.c.s = F(Q) + Σ c_i b_i²` (self-scattering +
  structural part) — doc eq.(1).
- Total structure factor as weighted sum of Faber–Ziman partials:
  `F(Q) = Σ_{i=1,j≥i} c_i c_j b_i b_j [S_ij(Q) − 1]` — doc eq.(2); matches
  `neutronsq.F:316-349` where `print_weight(i,j)=c(i)*c(j)*bcd(i)*bcd(j)*multiplier`
  and `d_unbound_wsq`/`d_bound_wsq` are summed per `i,j` pair with `multiplier`
  = 2 for `i≠j`, 1 for `i=j` — i.e. exactly `(2-δ_ij)`.
- `S_ij(Q)-1 = 4πρ ∫ r² [g_ij(r)-1] sin(Qr)/(Qr) dr` (doc eq.3, Faber-Ziman) —
  implemented as the sine-transform in `sinefFt.F` (see §5).
- **Isotopic substitution**: scattering length of an atom type under partial
  D-substitution is `b_H^eff = ratio*b_D + (1-ratio)*b_H` (doc p.3) —
  implemented in `getdata.F:148-156` (`scattering_lengths` keyword) combined
  with per-isotopologue `natural`/`isotope` fractions read in `getdata.F:182-192`,
  and combined in `neutronsq.F:96-102` as
  `bcd(i) = natural(deu_step,i)*bc(i) + isotope(deu_step,i)*bc(ntypes+1)`
  (`bc(ntypes+1)` is the deuterium scattering length, the last entry under the
  `scattering_lengths` keyword — `getdata.F:153-155`).
- **Exchangeable atoms** (e.g. labile hydrogens that equilibrate with solvent
  D/H): their effective `b_i` is replaced by the concentration-weighted
  average of the exchangeable atoms' `b` values — doc eq.
  `b_i = b_i * ex_conc`; implemented in `neutronsq.F:108-129`
  (`wt_factor`/`total_num` accumulated over exchangeable types, then
  `bcd(i) = wt_factor/total_num` for `ex(i)==1`).
- **Intra- vs inter-molecular split**: `F(Q) = F_intra(Q) + F_inter(Q)`
  (doc p.4) — in code this is the `bound_*` (intramolecular, i.e. atoms in the
  same molecule, computed via the molecule-local PBC-unwrapped coordinates in
  `rdf.F:181-300`) vs `unbound_*` (= total − bound,
  `rdf.F:346` `unbound_hist(i,j,k) = histogram(i,j,k)-bound_hist(i,j,k)`)
  split threaded through `rdf.inc`, `sq.inc`, `neutronsq.inc` and the
  `d_bound_wsq`/`d_unbound_wsq` arrays in `neutronsq.F:334-349`.
  **Important subtlety the doc states but is easy to miss**: the weighting
  matrix `Wt_ij` is the *same* for intra and inter cases *except* for atom
  types that are isotopically mixed (partially substituted) **and not
  exchangeable** — in that case intra uses the pure `b_H` or `b_D` of each
  individual intra-chain replicate rather than the concentration-averaged
  mixture value (doc p.5, Case 2 "Benzene" table, "H or D" column; this is
  implemented in `neutronsq.F:171-260`, the `else` branch for
  `deut_flag(deu_step,i)==2`, which recomputes `bj`/`bk` per-case rather than
  reusing `bcd`).

### CG physics (documentation pp.8-13, verified against `neutronsq_cg.F`,
`bead_size.F`, `sq_cg.F`)

For CG systems you can no longer treat a bead as a point scatterer of fixed
`b`; instead each bead type `s` has a **scattering-length density
distribution** built from the atoms notionally inside it:
`n_s(r) = Σ_i [N_i^s b_i] ρ(r_s)` (doc p.8), where `ρ(r_s)` is either a
**Gaussian** or **uniform-sphere** density profile (doc p.8 fig.2). The
bead's **form factor** `f_s(Q)` is the Fourier transform of that density
(doc p.9):

`f_s(Q) = Σ_i [N_i^s b_i] · 4π ∫ r² ρ(r_s) sin(Qr_s)/(Qr_s) dr_s`

This is implemented in `bead_size.F:80-122` as (note: code does **not**
multiply by `Σ_i N_i^s b_i` here — see Discrepancy D1 below):
- Gaussian: `FF(i,j) = exp(-0.5*(binw(j)*0.51*sigma(1,i))^2)` (`bead_size.F:88`)
- Uniform sphere: `FF(i,j) = (3/(Q·σ)^3) * (sin(Q·σ) - cos(Q·σ)·Q·σ)`
  (`bead_size.F:102-104`) — this is the standard normalized sphere form
  factor `3(sin x - x cos x)/x³` with `x = Q·σ`.
- `no_FF`: `FF(i,j)=1` (`bead_size.F:116`), i.e. point-bead fallback.

Total CG cross-section (doc p.9-10):
`d.c.s = (1/N_A)[Σ_s c_s Σ_i N_i^(s) b_i² + F_CG^single-bead(Q) + F_CG^cross-bead(Q)]`,
`F_CG(Q) = F_CG^single-bead(Q) + F_CG^cross-bead(Q)`. The **self/single-bead
term** accounts for scattering between atoms *within the same bead*
(`F_CG^single-bead(Q) = Σ_s c_s [Σ_i N_i^(s)(N_i^(s)-1) b_i² + 2Σ_i Σ_j N_i^(s) b_i N_j^(s) b_j] f_s²(Q)`,
doc p.10, simplifiable to `Σ_s c_s[Σ_i Σ_{j≥i}(2-δ_ij)N_i^(s)b_i N_j^(s)b_j − Σ_i N_i^(s)b_i] f_s²(Q)`).
This matches `neutronsq_cg.F:230-260` (`weight(i)` accumulated from
`c(i)*num_atm_bead(i,j)*num_atm_bead(i,k)*bc1*bc2*multiplier` over constituent
atom-type pairs `j,k` inside bead `i`) and is applied with the `FF(i,k)²`
bead-shape factor and normalised by `avg_noa_bead` in
`neutronsq_cg.F:601-605`:
`d_totalweightedsq(k) += weight(i)*FF(i,k)^2 / avg_noa_bead`.
`avg_noa_bead = Σ_i noa_bead(i)*c(i)` is the concentration-weighted mean
number of atoms per bead (`neutronsq_cg.F:43-53`), i.e. it stands in for
Soper's `N_A` normalisation in the doc's cross-section formula.

The **cross-bead term** is the familiar partial-structure-factor sum but now
weighted by `CGWt_st = c_s c_t [Σ_i N_i^(s) b_i][Σ_i N_i^(t) b_i]` and the
product of the two beads' form factors `f_s(Q) f_t(Q)` (doc p.11). In code:
`neutronsq_cg.F:632-636`:
`d_unbound_wsq(i,j,k) = unbound_partialsq(i,j,k)*weight1(i,j)*c(i)*c(j)*multiplier*FF(i,k)*FF(j,k)/avg_noa_bead`
and the equivalent `d_bound_wsq` using `intra_weight(i,j)` instead of
`weight1(i,j)` for the intramolecular part — `weight1(i,j)` is the per-bead
effective scattering length product analogous to `CGWt_st` (its construction
at `neutronsq_cg.F:397` `weight1(i,j) = weight1(i,j) + temp(i)*temp(j)`, where
`temp(i)` is the bead's isotope-aware effective `b`, built in
`neutronsq_cg.F:165-192` from the constituent atom types' `bcd`).

Intra/inter split for CG is defined identically to the atomistic case (doc
p.11: "Intra and Inter molecular scatterings are obtained following the same
equation as in the scattering from atomistic simulations").

**Bead radius / `sigma`** can come from three sources, selected by
`bead_size.F:30-66`:
1. User-specified fixed `bead_radius` in `model.dat` (`iradius=1`,
   `rdmodel.F:94-103`) — used as-is.
2. If beads are chemically bonded in a chain (`bonded(i)!=0`, from
   `bead_connectivity` in `model.dat`, `rdmodel.F:117-138`) and no radius was
   given, the radius is **half the average inter-bead bond distance** computed
   over the trajectory (`sigma(1,i) = sigma(1,i)/sigma_cnt(i)/2.0` —
   **however `sigma`/`sigma_cnt` accumulation was not found populated
   anywhere in the 22 source files searched** — see Discrepancy D2 below).
3. If unbonded and no radius given: crude heuristic
   `sigma(1,i) = noa_bead(i)*0.2d0` (`bead_size.F:54`, i.e. 0.2 Å per atom in
   the bead) — an uncommented, seemingly ad hoc fallback with no documented
   physical justification found in the PDFs.
4. If `run_type == 'compare_CG_atomistic'`, radius is instead overridden with
   `sigma_rmsd(1,i)`, the **RMS deviation of constituent atoms from the
   bead's center-of-geometry**, measured directly from the atomistic
   trajectory during the CG-mapping step (`bead_size.F:61-65`;
   accumulated in `cg_mapping.F:252-285`, note: it's a mean of squared
   displacements then `sqrt`'d — a per-bead RMSD, not an RMS radius of
   gyration in the strict sense, and it is a **simple (unweighted) centroid**,
   not a mass-weighted center of mass — see `cg_mapping.F:200-214`, the
   mass-weighting code is present but commented out).

---

## 2. Inputs

Three to four files are required, discovered/opened in `ofiles.F:34-58`:
`input.dat`, `model.dat`, and depending on `run_type`: `trajectory`
(atomistic, xyz) and/or `CG_trajectory` (xyz) (`main.F:179-186,310-352`).

### `input.dat` — keyword-driven, order-insensitive-ish text format

Parsed by `getdata.F` as a loop reading one keyword-name line (matched by
fixed-width prefix, e.g. `line(1:3).eq.'run'`) then one or more value lines
immediately after it (`getdata.F:57-270`). Comment lines start with `#`
(`getdata.F:258-259`); the loop is terminated on EOF, not on `endinput`
specifically (the `endinput` branch at `getdata.F:261` is a no-op — falls
through to the "unrecognised line" `else` with no numeric match protection,
but since it's never actually reached before EOF in practice, see
Discrepancy D4 below). An unrecognised keyword is a **hard parse error**
(`istop=1; stop`, `getdata.F:264-269`) — so the format is strict about
exact keyword spelling and requires every value to follow on its own line(s).

Keywords actually recognized (cross-checked against both `getdata.F` and the
two example files below — several keywords commented out in the source,
e.g. `traj_format`, `nframes`, `isotopic_substitution`, `file_format`, are
**not currently active** despite appearing in older comments):

| Keyword | Value(s) | Notes |
|---|---|---|
| `run` | `atomistic` \| `CG` \| `compare_CG_atomistic` | gates which trajectory file(s) are required (`getdata.F:61-72`) |
| `nproc` | integer | used only to scale reported wall-clock time (`main.F:488-492`); **OpenMP thread count is not set from this** — see D3 |
| `title` | string | free text, written to outputs |
| `ntypes` | integer | number of distinct atom types (atomistic) |
| `box_length` | 3 doubles | `boxx boxy boxz`, Å |
| `bin_width` | double | `g(r)` histogram bin width, Å (Fortran literal form `0.1d0` used throughout examples) |
| `ensemble` | `NVT` \| `NPT` | if NPT, box dims are re-read from the trajectory every frame (`rdtraj.F:41-45`) |
| `label_atom` | `ntypes` strings | one per line, atom-type labels matching trajectory labels |
| `scattering_lengths` | `ntypes` doubles + 1 more | per-atom-type coherent scattering length (×0.1 applied in code, `getdata.F:151,154` — i.e. values are given in fm and converted to the code's internal units of 10 fm = 1 unit, consistent with the ~6.6 fm carbon figure seen in examples being read as `6.646d0`→`0.6646`); **the extra trailing value is the deuterium scattering length**, used wherever `bc(ntypes+1)` appears |
| `exchangeable_atoms` | count + that many labels | §1 |
| `form_factor` | `Gaussian` \| `uniform` \| `no_FF` | only meaningful for CG runs (`bead_size.F`) |
| `number_isotopologues` | integer | |
| `isotopologues` | per isotopologue: name pair line, header line, then `ntypes` lines of `label natural isotope` | natural+isotope fractions must sum to 1.0 per type or the run aborts (`neutronsq.F:96-102`) |
| `qmin`, `qdelta`, `qmax` | doubles | Q-grid in Å⁻¹; **`qmin` is overwritten later** by `initialize.F:65` (`qmin = 2π/cutoff`) — the user's `qmin` from `input.dat` is only used indirectly via the log-spacing formula, see D5 |
| `binning` | `linear` \| `log_linear` | selects bin spacing scheme in `initialize.F:82-110`; `log_linear` sets a hardcoded `log_width = 0.001d0` (`getdata.F:230-234`, not user-configurable) |
| `broadening` | `OmegaDependentGaussian` \| `none` | §5 |
| `FWHM` | double | Gaussian broadening FWHM, Å⁻¹ |
| `windowfn` | `Lorch0` \| `none` | Lorch-type window function for the FT |
| `endinput` | — | marks end of file but is not functionally required (see D4) |

Numeric literals throughout the example inputs use Fortran double-precision
exponent notation (`6.646d0`), which `list-directed READ` parses fine, but a
plain `6.646` would also work — the `d0` suffix is a convention, not a
requirement enforced by the parser.

**Annotated example** (`usability_tests/dodecane/input.dat`, a
`compare_CG_atomistic` run comparing an atomistic dodecane melt against its
CG mapping):
```
run:
compare_CG_atomistic        # requires BOTH trajectory and CG_trajectory
nproc:
20                           # cosmetic only (D3)
title:
Dodecane
ntypes:
3                            # CT3, CT2, HC (united-atom carbons + H)
box_length:
84.9147   84.9147   84.9147  # cubic box, Å
bin_width:
0.1d0
ensemble:
NVT                          # box fixed for every frame
label_atom:
CT3
CT2
HC
scattering_lengths:
6.646d0                      # CT3 (really just carbon b, since UA)
6.646d0                      # CT2
-3.739d0                     # HC (hydrogen, negative b)
6.671d0                      # trailing extra value = deuterium b
form_factor:
Gaussian                     # CG bead form factor model
exchangeable_atoms:
0                            # none
number_isotopologues:
3
isotopologues:
sample_1   H
atom    natural   isotope
CT3       1.0      0.0
CT2       1.0      0.0
HC        1.0      0.0
sample_2   D
atom    natural   isotope
CT3       1.0      0.0
CT2       1.0      0.0
HC        0.0      1.0
sample_3   HD
atom    natural   isotope
CT3       1.0      0.0
CT2       1.0      0.0
HC        0.5      0.5       # 50:50 H/D isotopologue
qmin:
0.01d0
qdelta:
0.01d0
qmax:
15.0d0
binning:
log_linear
broadening:
OmegaDependentGaussian
FWHM:
0.02d0
windowfn:
Lorch0
endinput
```

### `model.dat` — system/CG-mapping topology

Parsed by `rdmodel.F` with the same keyword-line-then-value-lines convention.
Required for **all** run types (species/molecule description); the
CG-specific keywords (`num_CGbead_types`, `label_bead`, `bead_radius`,
`beads_per_molecule`, `bead_connectivity`, `num_atom_types_CGbead`,
`cg_mapping`) are only parsed/required when `run_type != 'atomistic'`
(guarded per-keyword, e.g. `rdmodel.F:74-75`). At least one of bead radius or
bead connectivity must be supplied for non-atomistic runs
(`rdmodel.F:202-213`).

Keywords:

| Keyword | Meaning |
|---|---|
| `num_species` | number of distinct molecule/species types |
| `nmol_species` | molecule count per species |
| `size_per_species` | atom count per species |
| `num_CGbead_types` | distinct bead types across the whole system |
| `label_bead` | `index label` pairs for each bead type |
| `bead_radius` | one value per bead type (optional if `bead_connectivity` given) |
| `beads_per_molecule` | beads per molecule, per species |
| `bead_connectivity` | `bead_types × bead_types` 0/1 adjacency matrix — any row/col with a 1 marks that bead type as "bonded" (chain-mapped) |
| `num_atom_types_CGbead` | per bead type: how many distinct atom types compose it, then `atomtype_index count` pairs |
| `cg_mapping` | explicit per-molecule, per-section, per-bead **list of atom indices (1-based, local to the molecule)** that are averaged (center-of-geometry) to form that bead — this is the atom→bead assignment table |

**Annotated example** (`usability_tests/dodecane/model.dat`, matches the
input above — 1600 dodecane molecules, 38 atoms each, mapped onto 4 beads of
2 types CE/C3):
```
num_species
1
nmol_species
1600
size_per_species
38                 # 38 atoms per dodecane molecule (united-atom)
num_CGbead_types
2
label_bead
1       CE         # end bead
2       C3         # middle bead
beads_per_molecule
4                  # each dodecane -> 4 beads: CE-C3-CE... (see cg_mapping)
bead_radius
1.63               # Å, CE
1.57               # Å, C3
num_atom_types_CGbead
2
1     1            # bead type 1 (CE) contains 1 atom of atom-type 1 (CT3)...
2     2            # ...and 2 atoms of atom-type 2 (CT2)
2
2     3            # bead type 2 (C3) contains 3 atoms of atom-type 2 (CT2)
3     6            # ...and 6 atoms of atom-type 3 (HC)
cg_mapping
1                  # molecule 1 (only species)
3                  # 3 "sections" along the chain
1        1       1 # bead_num=1 bead of this type, rep_num=1 repeat, atom_step=1
CE      10         # bead label CE, 10 atoms contribute to its COG
1
2
3
4
5
6
7
8
9
10
1       2      9   # 1 bead, repeated 2x, stepping 9 atoms each repeat
C3      9
11
12
13
14
15
16
17
18
19
1       1       1
CE      10
29
30
31
32
33
34
35
36
37
38
endinput
```
Interpretation (from `rdmodel.F:162-184` and `cg_mapping.F:106-145`): for
each molecule, for each "section" the format gives
`(num beads of this kind in the section) (how many times this bead pattern
repeats) (atom-index step size between repeats)`, then for each bead in the
section its label and the count+list of local atom indices whose coordinates
are chain-unwrapped and averaged (`cg_mapping.F:145-249`, simple arithmetic
mean after intramolecular PBC unwrapping, not mass-weighted — see D6) to
produce the bead center.

### Trajectory format (both `trajectory` and `CG_trajectory`)

Confirmed from `rdtraj.F:33-58` / `rdtraj_cg.F:36-53` / `cg_mapping.F:20-56`:
a simple **concatenated multi-frame XYZ-like text format**, one frame after
another with no blank separators:
```
<natoms>
<comment line (only read if ensemble==NPT, as box_x box_y box_z; otherwise
 a single line is skipped unconditionally)>
<label> <x> <y> <z>
<label> <x> <y> <z>
...  (natoms lines, grouped implicitly by the species/molecule ordering
      defined in model.dat — NOT necessarily matching the file's own
      label order for later per-species unwrapping, see rdtraj.F:48-62)
```
with coordinates in Å. There is no explicit end-of-frame marker; EOF or a
failed read (`iostat`) on the `natoms` line ends the loop
(`rdtraj.F:37-39`, `ierr` checked in `main.F:222-232`). The second line's
content is **discarded** for NVT (`read(io2,*)` with no variable,
`rdtraj.F:44`), so it can contain an arbitrary comment, but must still exist
as a line to preserve frame alignment.

The CG trajectory (`CG_trajectory`) is the same format but one line per bead
instead of per atom, generated by `cg_mapping.F:349-359` when
`run_type='compare_CG_atomistic'`, or supplied directly by the user as a
pre-existing file when `run_type='CG'`.

No separate "coarse-grain mapping file" exists beyond the `cg_mapping` block
inside `model.dat` — the mapping table and the bead topology are both defined
there.

---

## 3. Outputs

All outputs are plain-text, whitespace-separated columns, one `write(fu,*)`
record per row, written to the current working directory with filenames
built from atom-type/bead-type/isotopologue labels. No binary or structured
(JSON/HDF5/NeXus) output exists.

Confirmed from `ofiles.F`, `initialize.F:31-36`, `partial_rdf.F:54-87`,
`sq.F:94-129`, `neutronsq.F:54-64,389-454`, and their `_cg` equivalents
(`sq_cg.F:94-127`, same structure):

| File pattern | Written by | Content |
|---|---|---|
| `out.log` | `ofiles.F:38` | run log: parsed keyword echoes, intra/inter weight matrices, bead radii, timings |
| `unweighted-<A>-<B>.gr` | `partial_rdf.F:62-74` | per atom/bead-type-pair unweighted `g(r)`: columns `r, g_ij(r), g_ij(r)-intra, g_ij(r)-inter` |
| `unweighted-total.gr` | `partial_rdf.F:63,82-87` | total unweighted `g(r)`: `r, g(r)` |
| `unweighted-<A>-<B>.sq` / `CG-unweighted-<A>-<B>.sq` | `sq.F:102-114` / `sq_cg.F:102-114` | per-pair unweighted `S(Q)`: `Q, S_ij(Q), S_ij(Q)-intra, S_ij(Q)-inter` |
| `unweighted-total.sq` / `CG-unweighted-total.sq` | `sq.F:121-129` (io16/io26) | total unweighted `S(Q)` |
| `<isotopologue>-weighted-<A>-<B>.sq` / `...-CG-weighted-<A>-<B>.sq` | `neutronsq.F:400-410` / `neutronsq_cg.F:675-686` | per-pair neutron-weighted `S(Q)` for that isotopologue |
| `<isotopologue>-weighted-total.sq` / `...-CG-weighted-total.sq` | `neutronsq.F:414-423` / `neutronsq_cg.F:690-699` | **this is `F(Q)`/`F_CG(Q)`**: total weighted `S(Q)`, split into total/bound(intra)/unbound(inter) (+ `self_term` column for the CG case only) |
| `<isotopologue>-weighted-total.gr` / `...-CG-weighted-total.gr` | `neutronsq.F:449-454` / `neutronsq_cg.F:716-727` | **intended** to be the back-Fourier-transformed total weighted `G(r)` — **in the current source this is non-functional, see Discrepancy D1 (critical) below** |

`main.F`'s header comment block (lines 26-41) documents this same file set.

---

## 4. Module / subroutine map

Call graph from `main.F` (atomistic branch first, then CG branch; both run if
`run_type='compare_CG_atomistic'`):

```
scattering_cg (main.F)
 ├─ ofiles                     open out.log, input.dat, model.dat
 ├─ getdata                    parse input.dat -> system.inc state
 ├─ rdmodel                    parse model.dat -> model.inc state
 │
 ├─ [if run_type atomistic|compare_CG_atomistic]
 │   ├─ initialize              size histograms/Q-grid; reads frame 1 to
 │   │                          establish ntypes bookkeeping, exchangeables
 │   ├─ loop per frame:
 │   │    ├─ rdtraj             read one atomistic frame -> rr(type,n,xyz)
 │   │    └─ rdf                histogram binning (self/cross/intramolecular,
 │   │                          OpenMP-parallel pair loops)
 │   ├─ partial_rdf             normalize histograms -> g(r)
 │   │    ├─ form_partial       shell-volume + frame-count normalization
 │   │    └─ form_total         sum partials -> total g(r)
 │   ├─ sq                      FFT g(r) -> S(Q)
 │   │    ├─ sinefFT (x3: total/bound/unbound)
 │   │    └─ form_total         sum partials -> total S(Q)
 │   ├─ neutronsq                neutron-weight S(Q) per isotopologue -> F(Q)
 │   └─ [if compare_CG_atomistic] cg_mapping   build CG_trajectory from
 │                                              model.dat's cg_mapping block
 │                                              + accumulate sigma_rmsd
 │
 └─ [if run_type CG|compare_CG_atomistic]
     ├─ initialize_cg           CG-equivalent of initialize
     ├─ loop per frame:
     │    ├─ rdtraj_cg          read one CG frame -> rr(bead,n,xyz)
     │    └─ rdf_cg             histogram binning over bead types
     ├─ partial_rdf_cg
     │    ├─ form_partial_cg
     │    └─ form_total_cg
     ├─ bead_size                compute/derive bead radii + FF(bead,Q)
     ├─ sq_cg
     │    ├─ sinefFT (shared with atomistic path)
     │    └─ form_total_cg
     └─ neutronsq_cg             neutron-weight + bead-form-factor -> F_CG(Q)
```

### Per-file summary

- **`main.F`** (502 lines) — program entry; orchestrates the two pipelines
  above; reports elapsed CPU time divided by `nproc` (cosmetic, see D3).
- **`ofiles.F`** (63) — opens `out.log`, `input.dat`, `model.dat`;
  sets `istop` on missing files.
- **`getdata.F`** (279) — `input.dat` keyword parser; see §2.
- **`rdmodel.F`** (221) — `model.dat` keyword parser; see §2.
- **`initialize.F`** (316) — computes RDF cutoff (half the smallest box
  dimension, rounded down to a bin-width multiple, `initialize.F:41-49`),
  number of r-bins, Q-grid (`qmin=2π/cutoff` overriding the input value —
  D5), bin-center arrays `binr`/`binw`/`binq`, zeroes histograms, flags
  exchangeable atom types, and does an **extra priming read of trajectory
  frame 1** purely to build `model_type`/`intra_flag`/`deut_flag` lookup
  tables (then rewinds the trajectory file at `initialize.F:217-218`).
- **`initialize_cg.F`** (381) — CG analogue; not fully read line-by-line in
  this pass but confirmed (via grep) to mirror `initialize.F`'s structure
  operating over `bead_types` instead of `ntypes`.
- **`rdtraj.F`** / **`rdtraj_cg.F`** (131 / 122) — read one frame of the
  atomistic/CG trajectory into `rr(type_or_bead, index, xyz)`; recompute
  cutoff/nbins every frame if `ensemble=NPT`.
- **`rdf.F`** / **`rdf_cg.F`** (356 / 457) — core histogram accumulation:
  self-type pairs, cross-type pairs (both OpenMP-parallel, `omp do reduction`),
  and intramolecular ("bound") pairs using chain-unwrapped coordinates
  (`xpbc,ypbc,zpbc`) to avoid double-counting periodic images within a
  molecule. Normalizes by number density at the end of each frame's call
  (`histogram(i,j,k) += hist_local/((nr_i*nr_j)/V)`).
- **`partial_rdf.F`** / **`partial_rdf_cg.F`** (92 / 87) — convert raw
  histograms into normalized `g(r)` via `form_partial`/`form_partial_cg`
  (shell-volume + frame-count normalization) and sum to `totalgr` via
  `form_total`; write `unweighted-*.gr` files.
- **`form_partial.F`** / **`form_partial_cg.F`** (62/63) and
  **`form_total.F`** / **`form_total_cg.F`** (49/48) — shared normalization
  helpers; see §1/§5 for the actual formulas. **Note the `form_total` calling
  convention inconsistency — Discrepancy D7.**
- **`sq.F`** / **`sq_cg.F`** (132/130) — subtract 1 from `g(r)` (so the FT
  acts on `h(r)=g(r)-1`), call `sinefFT` three times (total/bound/unbound),
  sum partials to total `S(Q)`, write `unweighted-*.sq` files.
- **`sinefFt.F`** (139) — the forward sine Fourier transform with optional
  Gaussian broadening and Lorch window; see §5. (No corresponding
  back-transform subroutine exists in the codebase — D1.)
- **`neutronsq.F`** / **`neutronsq_cg.F`** (459/733) — neutron weighting
  per isotopologue; the physics core; see §1 and §5.
- **`cg_mapping.F`** (390) — re-reads the already-processed `trajectory`
  file frame-by-frame, applies the `model.dat` `cg_mapping` topology to
  compute each bead's center-of-geometry (chain-unwrapped, **not**
  mass-weighted — D6), writes `CG_trajectory`, and accumulates
  `sigma_rmsd` (bead "radius" from atomic spread) for later use by
  `bead_size.F`.
- **`bead_size.F`** (135) — determines each bead type's radius `sigma(1,i)`
  (from input, bond distance, heuristic, or RMSD — see §1) and builds the
  `FF(bead,Q)` table (Gaussian / uniform-sphere / none); see §1 and §5.

### `.inc` common-block state (shared "global" state via Fortran COMMON blocks)

- **`system.inc`** — box dims, bin width, Q-grid parameters, physical
  constants (`PI`), array size limits (`maxnatoms=1,000,000`, `maxtyp=15`,
  `maxbins=35,000`, `maxnum=15` — **hard compile-time caps**, not
  runtime-configurable), bin-center arrays (`binr/binw/binq`), isotope/
  exchangeable bookkeeping (`ex`, `deut_flag`, `iso_fraction`, `natural`,
  `isotope`), scattering lengths `bc`/`bcd`-adjacent `c` (concentration).
- **`control.inc`** — `istop`/`ierror`/`ierr` error flags, `itraj`/`icgtraj`
  file-availability flags.
- **`model.inc`** — species/molecule topology (`num`, `nmol`, `nat`,
  `model_type`, `intra_flag`), CG bead topology (`bead_types`, `atmtyp`,
  `bead_pair`, `bonded`, `num_atm_bead`, `noa_bead`, `FF` — the form-factor
  table itself lives here), bead-size/RMSD accumulators (`sigma`,
  `sigma_rmsd`, `std_dev`), and the full `cg_mapping` atom-index lists
  (`atm_list`, `list_size`, `bead_num`, `rep_num`, `atom_step`).
- **`config.inc`** — per-frame coordinate arrays (`x,y,z`, PBC-unwrapped
  `xpbc,ypbc,zpbc`, CG bead coordinates `bead_x,y,z`), type/molecule
  bookkeeping (`itype`, `mol_num`, `nr`, `frame`).
- **`rdf.inc`** — raw histograms (`histogram`, `bound_hist`, `unbound_hist`)
  and normalized partial/total `g(r)` (`partialgr`, `bound_partialgr`,
  `unbound_partialgr`, `totalgr`).
- **`sq.inc`** — normalized partial/total `S(Q)` (`partialsq`,
  `bound_partialsq`, `unbound_partialsq`, `totalsq`, `total_boundsq`,
  `total_unboundsq`).
- **`neutronsq.inc`** — neutron-weighted partial/total `S(Q)`/`g(r)`
  (`weightedsq`/`gr`, `d_*` deuterated/current-isotopologue variants,
  `bound_wsq`/`unbound_wsq`), and the weighting matrices themselves
  (`intra_weight`, `weight`, `weight1`, `intra_norm`).
- **`iochan.h`** — Fortran unit-number constants (`io1`=input.dat,
  `io2`=trajectory, `io3`=CG_trajectory/misc output unit reuse, `io7`=log,
  etc.) — note some unit numbers are **reused for different files at
  different times** (e.g. `io2` is both the atomistic trajectory file and,
  per `main.F:310-316` / `cg_mapping.F:24`, reopened for the same
  `trajectory` file; `io3` is used both as the `CG_trajectory` output unit
  in `main.F` and reused inside `cg_mapping.F`), which is a minor source of
  confusion when tracing I/O but not a functional bug as each path
  closes/reopens appropriately.

---

## 5. Core algorithms — formulas as actually coded

### RDF binning (`rdf.F:92-168`)

Minimum-image convention: `Dx = Dx - boxx*nint(Dx/boxx)` (orthorhombic box
only — no triclinic/non-orthogonal cell support anywhere in the codebase).
Bin index: `bin = ceiling(distance/bin_width)` (`rdf.F:94`), i.e. bins are
right-closed, and a pair at exactly `distance=0` would floor to `bin=0`
(not written, since arrays are 1-indexed and `ceiling(0)=0` is out of range —
only matters for self-pairs at zero separation, which cannot occur for
distinct atoms). Self-type and cross-type sums are OpenMP-parallelized with
`reduction(+:hist_local)` (`rdf.F:63-69,128-134`). Intramolecular ("bound")
pairs are computed from **chain-unwrapped** coordinates built by walking each
molecule's atom list in order and applying the minimum image convention
**relative to the previous atom** (`rdf.F:204-231`) — this assumes atoms
within a molecule are listed in a connectivity-like (chain) order in the
trajectory/model, not an arbitrary order; it is not a true bond-based unwrap.

### Fourier transform (`sinefFt.F`)

A direct (non-FFT) numerical quadrature of the Faber-Ziman sine transform,
done by a `do m=1,n_bins-1` rectangle-type Riemann sum (not Simpson/trapezoid)
over `h(r)=g(r)-1` samples:
```fortran
ft = ft + dsin(oldX(m)*omega)*oldX(m)*oldY(m)*broaden*wind*deltaX   ! Q>0 branch
ft = ft/omega
```
and for `Q==0` the `sin(Qr)/(Qr) -> 1` limit is used directly (no `/omega`,
`sinefFt.F:84-121`). `broaden` is the Q-and-r-dependent Gaussian damping
`exp(-0.5*(r·param·Q)^2)` with `param = FWHM/(2√(2 ln 2))` (converts FWHM to
Gaussian sigma, `sinefFt.F:34,52`), applied only if `broadening=
'OmegaDependentGaussian'` (else `broaden=1`). `wind` is the Lorch0 window
`sin(r·param)/(r·param)` (reusing the *same* `param` derived from `FWHM` —
not a separate Lorch cutoff radius parameter as in some other EPSR-family
codes; this conflation of the broadening lengthscale and the window
lengthscale is notable and should be checked against Soper's reference
implementation during porting) or `wind=1` if `windowfn='none'`
(`sinefFt.F:66-71`). The result is scaled by a `normfactor` passed in
(`4π·natoms/V`, computed in `sq.F:33` / `sq_cg.F:34`) at
`sinefFt.F:124: data2(cnt) = ft*normfactor`.

**There is no back-transform (`S(Q)->G(r)`) subroutine anywhere in the
codebase** — see Discrepancy D1, critical.

### Form factors (`bead_size.F`, §1) and `form_partial`/`form_total`

`form_partial(data1,data2)` (`form_partial.F`) converts a raw pair histogram
into `g(r)`:
```fortran
shell_volume = (4/3)π[(r+Δr)³ - r³]        ! spherical shell volume at bin r
data2(i,j,k) = data1(i,j,k) * (multiplier/shell_volume) / frame_count
```
with `multiplier=2` for `i==j` (self pairs counted once in the `j>i` loop
upstream, doubled here to account for both `(i,j)` orderings) and `1` for
cross pairs; normalized either per-frame bin-population `frame(k)` (NPT, box
volume varies so pair density isn't simply `nr_i*nr_j`) or `nframes` (NVT).
`form_total(data1,data2,n_bins)` sums partials into the total using
`total_factor = (nr_i*nr_j/natoms²) * multiplier` with `multiplier=1` for
`i==j`, `2` for `i≠j` — i.e. **opposite multiplier convention** from
`form_partial`'s self/cross multiplier (this is correct, not a bug: the
`form_partial` multiplier compensates for the "only compute `j≥i`" loop
inside the same `(i,j)` indexing, whereas `form_total`'s multiplier directly
counts how many `(i,j)` orderings contribute to the Faber-Ziman sum — doc
eq.2's `(2-δ_ij)`).

### Neutron weighting

Covered in full in §1; the two load-bearing arrays are `weight(i)`/`weight1(i,j)`
(CG self/cross effective-`b` products) and `intra_weight(i,j)`/`print_weight(i,j)`
(atomistic), all ultimately feeding `d_totalweightedsq`.

### Tunable numerical parameters and where they live

| Parameter | Source | Hardcoded or user-set? |
|---|---|---|
| RDF bin width | `input.dat: bin_width` | user |
| RDF cutoff | derived: `min(boxx,boxy,boxz)/2`, floored to bin-width multiple | **derived, not user-settable** (`initialize.F:41-49`) |
| Q grid: `qdelta`, `qmax` | `input.dat` | user |
| Q grid: `qmin` | `input.dat`, **but overwritten** to `2π/cutoff` | effectively derived — D5 |
| log-binning step `log_width` | `getdata.F:231`: `0.001d0` | **hardcoded**, only reachable via `binning: log_linear` |
| FWHM (broadening/window lengthscale) | `input.dat: FWHM` | user, but conflated between broadening and Lorch window (see above) |
| bead radius `sigma` | `model.dat: bead_radius`, or derived (bond length / `0.2×atoms-per-bead` heuristic / RMSD) | mixed, see §1 |
| array size caps (`maxnatoms`, `maxtyp=15`, `maxbins=35000`, `maxnum=15`) | `system.inc:17-20` | **hardcoded at compile time** — a system with >15 atom types or >15 species cannot be run without editing source and recompiling |

---

## 6. Build system

Plain GNU `make`, no CMake/autotools (`Makefile`). Compiler: `gfortran
-fopenmp` for both compile and link (`Makefile:17-18`); default flags
`-O2` (several alternative flag sets for ifort/debugging are present but
commented out, `Makefile:1-10`). All `src/*.F` are compiled independently
into `build/*.o` (fixed-form Fortran, `.F` extension implies the
preprocessor runs, though no `#define`/`#ifdef` usage was found in the
sources actually read) and linked into the `scattcg` binary
(`Makefile:24-28`). OpenMP is used only for the pairwise-distance reduction
loops in `rdf.F`/`rdf_cg.F` (`c$omp parallel`/`c$omp do reduction`); no
MPI, no GPU path. There is no `make test`/CI configuration in this
repository — the `usability_tests/` directory is a set of manually-run
example cases, each with its own `clean.sh` to remove generated `.gr`/`.sq`/
`out.log` files, not an automated test harness.

---

## 7. Open questions / ambiguities / discrepancies

These are flagged rather than resolved, per instructions — they matter for
the Dissolve port because porting a latent bug faithfully vs. "fixing" it is
itself a decision that should be made deliberately, not accidentally.

- **D1 (critical, affects validation strategy).** The weighted total `G(r)`
  output files (`<iso>-weighted-total.gr`, `...-CG-weighted-total.gr`) are
  **not actually computed**. Both `neutronsq.F:438` and `neutronsq_cg.F:712`
  call a back-transform subroutine `sinebFT` that is **commented out**, and
  no `sinebFT`/`sinebft` subroutine exists anywhere in `src/` (confirmed by
  grep across all 22 `.F` files). The subsequent `data_2(k)` array used to
  fill `d_Gr(k)` (`neutronsq.F:442-446`, `neutronsq_cg.F:716-720`) is
  therefore **never assigned** before being read and written to file — this
  is live, uninitialized-memory-read undefined behavior in the reference
  Fortran, not merely "feature not implemented". **Any reference `*.gr`
  (weighted, total) output from a MuSSIC run must not be trusted/used for
  validation** — only the **weighted total `.sq`** files (`F(Q)`/`F_CG(Q)`)
  are reliable as ground truth for comparing against a Dissolve port. The
  unweighted `.gr`/`.sq` partials (from `partial_rdf.F`/`sq.F` directly) are
  unaffected by this bug and are fine to use.
- **D2.** The "bonded bead radius from average bond length" code path
  (`bead_size.F:34-44`, uses `sigma(1,i)=sigma(1,i)/sigma_cnt(i)/2`) reads
  `sigma`/`sigma_cnt` as if accumulated elsewhere, but no assignment to
  `sigma_cnt(i)` or incremental accumulation into `sigma(1,i)` (prior to this
  division) was found in any of the 22 `.F` files searched. Either this
  accumulation happens in a code path not exercised by any
  `usability_tests/` example (none of the 4 examples have `bonded(i)!=0`
  without also supplying `bead_radius` directly, so this branch may simply
  be dead/unvalidated in practice), or it relies on `sigma`/`sigma_cnt`
  being left at a stale value from a previous, unidentified call site. Not
  resolved — flagged as unclear rather than guessed at.
- **D3.** `nproc` (`input.dat`) is read but only used to **divide the
  reported elapsed wall-clock time** (`main.F:488-492`) for display purposes;
  it does not set `OMP_NUM_THREADS` or call `omp_set_num_threads`. Actual
  thread count is controlled entirely by the `OMP_NUM_THREADS` environment
  variable at runtime, external to `input.dat`. If `nproc` doesn't match the
  real thread count, the reported "per-core" timings in `out.log` will be
  wrong, but the scientific calculation is unaffected.
- **D4.** The `endinput` sentinel in both `getdata.F:261` and
  `rdmodel.F:191` is parsed as a no-op branch with an empty body (no `goto`
  back to the read loop) — meaning that after matching `endinput`, control
  falls through to `100 continue`/`200 continue` and returns normally. This
  works by coincidence because the next `read` (which the fallthrough skips)
  was going to hit EOF anyway in all the example files, since `endinput`
  terminates them. It does mean, however, that text *after* `endinput` in
  either file is silently ignored rather than flagged — and the keyword is
  **not actually required** for correct parsing (EOF alone would terminate
  the loop equally, per the `end=100`/`end=200` clause on the `read`
  statement).
- **D5.** The user-supplied `qmin` in `input.dat` is read by `getdata.F:209-212`
  and stored, but then **unconditionally overwritten** in
  `initialize.F:65`: `qmin = (2.0d0*pi)/cutoff` before being used anywhere
  in the Q-grid construction (`initialize.F:67+`). The only place the
  original user `qmin` value could matter is if `cutoff` happens to make the
  derived `qmin` land below the user's intended minimum — otherwise the
  `qmin` line in `input.dat` is effectively **documentation-only / dead
  input** for all runs. This should be confirmed with the physics
  reasoning in Soper's paper (not available locally) before deciding whether
  to replicate this behavior or treat the user's `qmin` as authoritative in
  the port.
- **D6.** Bead centers in `cg_mapping.F` are **simple arithmetic means**
  (unweighted centroids) of the chain-unwrapped constituent-atom positions
  (`cg_mapping.F:242-249`: `cox = cox/dble(list_size(...))`), not
  mass-weighted centers of mass — despite commented-out code
  (`cg_mapping.F:200-209,288-290`) showing that mass-weighting by element
  (hardcoded C/H/O/N masses) was previously implemented and then disabled.
  This is a meaningful physics choice (geometric-center vs. center-of-mass
  CG mapping) worth confirming against the documentation/Soper paper before
  the port decides which convention to reproduce.
- **D7.** `form_total` is declared with 3 dummy arguments
  (`data1,data2,n_bins`, `form_total.F:1`) but called with **4** actual
  arguments from `sq.F:75-77` (`call form_total(partialsq,totalsq,wbins,
  ntypes)`), while `partial_rdf.F:36` calls it correctly with 3
  (`call form_total(partialgr,totalgr,nbins)`). Because there is no
  `INTERFACE` block or module (classic F77-style implicit interfaces), the
  extra `ntypes` actual argument is simply ignored by the callee without a
  compiler error — functionally harmless since `ntypes` is already visible
  via the `system.inc` COMMON block, but worth noting as sloppy and a thing
  a straightforward "port the Fortran signatures 1:1" approach could trip
  over if re-implemented with strict type checking (e.g. a C++ function
  signature or Fortran 2008 module with explicit interfaces would reject
  this call).
- **Other open questions not resolvable from source+docs alone**: (a) the
  physical justification for the `0.2 Å × atoms-per-bead` unbonded-radius
  heuristic (`bead_size.F:54`) is not documented anywhere found, including
  after the full follow-up review in §8 below; (b) whether the Lorch-window/
  broadening-lengthscale conflation (both driven by the same `FWHM`-derived
  `param` in `sinefFt.F`) matches Soper's original EPSR formulation or is a
  MuSSIC-specific simplification — not resolved; Soper's paper itself is not
  available locally. See §8 for what *was* resolved by reading the remaining
  documentation and the user guide.

---

## 8. Follow-up: remaining documentation review

Completed later (both documents now fully read: `MuSSIC_documentation.pdf`
pages 13-22, and the full `MuSSIC_user_guide_v1.1.pdf`, 11 pages). Findings
against the four open questions from §7:

- **D5 (`qmin` override) — not a bug, confirmed intended.** The user guide's
  own inline comment for the `qmin` keyword reads: `# minimum of Q value
  (usually 2*pi/box_length)`. This matches `initialize.F:65`'s
  `qmin = 2π/cutoff` almost exactly (`cutoff` is derived from box dimensions,
  §1/§5 above). **Reclassified from "possible bug" to "documented, intended
  behaviour"** — the code enforcing this value regardless of what the user
  types in `input.dat` is opinionated (it silently ignores a user-supplied
  value rather than erroring or warning), but it is not silently wrong
  physics; it's the standard Q-grid convention the authors themselves
  document. For the port: safe to either (a) always derive `qmin` this way
  per MuSSIC's own documented convention, or (b) honour a user-specified
  value and only default to this formula when none is given — either is a
  reasonable, documented-consistent choice; MuSSIC's own choice is (a).

- **D2 (bonded bead radius) — confirmed as a documented, user-facing
  feature, which makes the underlying bug more significant, not less.**
  The user guide's "Note 4" explicitly documents `bead_connectivity` as the
  supported alternative to supplying `bead_radius` directly ("If the radii
  of beads not available, one can provide bead connectivity matrix..."),
  with a full worked example. This confirms the `bonded(i)!=0` /
  "radius = half average bond length" code path in `bead_size.F:34-44` is
  **not dead or unexercised code** as speculated in §7 — it's documented,
  user-facing functionality. The fact that its supporting accumulator
  variables (`sigma`/`sigma_cnt`) still could not be found populated
  anywhere in the source (confirmed again in this pass) means this is very
  likely a **real, user-facing bug** in MuSSIC — using `bead_connectivity`
  without an explicit `bead_radius` would silently produce a wrong (zero or
  stale) radius. **Decision for the port: do not replicate this code path's
  behaviour; the port should either compute the bonded-bead radius correctly
  from actual bond-length statistics, or require an explicit radius and
  treat `bead_connectivity`-only input as not-yet-supported, rather than
  silently reproducing MuSSIC's broken derivation.**

- **D6 (bead centering) — confirmed as a genuine documentation/code
  mismatch, not just an undocumented design choice.** The user guide's own
  `cg_mapping` section repeatedly labels the operation as taking "the **CoM**
  [Center of Mass] from N atoms" (e.g. "`HH 13 # bead name, take the CoM
  from 13 atoms`"). But the actual implementation in `cg_mapping.F` computes
  a plain unweighted arithmetic mean of atom positions (confirmed in §1/§7),
  not a mass-weighted center of mass, despite commented-out mass-weighting
  code being present in the source. **The documentation and the code
  disagree with each other** — MuSSIC's own user guide describes behaviour
  the shipped code does not implement. For the port: this is now a clearer
  case for treating "center of mass" as the *intended* physics (matching
  what any reasonable reader of the user guide would expect and what the
  commented-out code shows was once implemented), with MuSSIC's actual
  unweighted-centroid behaviour as the thing to deliberately *not* replicate
  — the opposite conclusion to the tentative one in §7/D6 and
  `GAP_ANALYSIS.md` §5, which had assumed geometric-centroid should be
  replicated since it matched `SpeciesSite`'s existing default. **This
  changes the recommendation — see `GAP_ANALYSIS.md`'s post-review update.**

- **New constraint found, not previously documented in this report**: per
  the user guide "Note 1," MuSSIC only supports **one isotope of one
  constituent atom type per bead** for isotopic substitution purposes (a CG
  bead cannot have two differently-substituted constituent atom types at
  once). Relevant to how the port's `BeadType`/isotope-handling design
  should scope its first version.

- **Validation tolerance — no quantitative figure found anywhere.** The
  documentation's CG-vs-atomistic verification section (`MuSSIC_documentation.pdf`
  pages 13-20, polyamide-66 and C10TAB cases) and the SANS-comparison cases
  (C16TAB, SDS) are entirely qualitative: "good agreement," "increasing
  divergence at higher Q as bead size increases," "underestimates aggregation
  number." No numeric acceptance threshold is stated anywhere in either
  document. **MIGRATION_DESIGN.md's plan to set tolerance empirically from
  Increment 1/2 results (code-vs-code reproduction, not code-vs-experiment)
  remains the right approach** — there is no MuSSIC-authors'-stated figure to
  adopt instead.

- **0.2 Å × atoms-per-bead heuristic**: still no justification found anywhere
  in either document. Remains an open, unresolved question.

- **Lorch-window/broadening conflation**: still not addressed in either
  document. Remains open; would need Soper's original paper (not available
  locally) to resolve.
