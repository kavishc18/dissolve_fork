# Phase 1 sanity check — ground truth, not aspiration

Scope: confirm what actually builds/runs on this machine right now. Not a full audit.

> **Update (2026-10-13):** both blockers originally logged below are now resolved. MuSSIC
> has been run successfully on real + synthetic trajectories (see
> `tests/music-reference/`), and Dissolve now builds and tests cleanly on this machine
> (see "Update" subsections appended to Parts A and B below). The original text is left
> intact above each update as a record of the actual state at the time Phase 1 was done.

## Part A — MuSSIC (`/home/kc1806/projects/MuSSIC`)

**Build: SUCCESS.**

```
$ cd /home/kc1806/projects/MuSSIC && make
gfortran -fopenmp -O2  -c src/bead_size.F -o build/bead_size.o
...  (23 source files compiled)
gfortran -fopenmp -O2   build/*.o -o scattcg
```

No warnings, no errors. Produces `scattcg` executable (107160 bytes, `-rwxr-xr-x`).
Toolchain: `gfortran` with `-fopenmp -O2`, plain `Makefile` (no CMake/autotools).

**Run: NOT POSSIBLE — no trajectory data shipped.**

Checked all four `usability_tests/` examples (`dodecane`, `SDS`, `PA66`, `C16TAB`). Each
directory contains only `input.dat`, `model.dat`, `clean.sh`, `plot.gnu`, and (for SDS/C16TAB)
a reference `*-SANS-2d.dat` file to compare against. **None contain an actual trajectory file**
(no `.xyz`, `.gro`, `.dump`, etc.), and `input.dat`/`model.dat` reference bead/species
definitions but no trajectory filename is present in those example configs as shipped.

Confirmed via source: `src/getdata.F` explicitly guards against this —

```fortran
if(run_type.eq.'CG'.and.icgtraj.eq.0) then
   write(io7,*)'Error: CG trajectory not provided'
...
.and.itraj.eq.0) then
   write(io7,*)'Error: atomistic trajectory not provided'
```

So the code is written to hard-fail without a trajectory. I did **not** fabricate a run or
invent a synthetic trajectory — doing so would not validate anything meaningful about MuSSIC's
real behaviour. To actually exercise `scattcg` end-to-end we need either a real trajectory for
one of these systems (dodecane is simplest: 1600 molecules, 3 atom types, box 84.9147 Å) or to
generate one from a short MD run.

**Conclusion:** MuSSIC compiles cleanly on this machine. A real functional run is blocked purely
on missing input data, not on any build/tooling problem.

### Update (2026-10-13): run blocker resolved

Phase 2 generated 3 real/synthetic trajectory cases (one real trajectory borrowed from
Dissolve's own example data, two synthetic) and ran `scattcg` on each to completion — see
`tests/music-reference/README.md` for full provenance. All produced valid, sanity-checked
output (e.g. the real-trajectory case reproduces the expected water O–O coordination peak at
r≈2.7 Å). The "no trajectory shipped" blocker above was a data gap, not a code or tooling
gap, exactly as concluded at the time.

## Part B — Dissolve (`/home/kc1806/projects/dissolve_fork`)

**No existing build directory.** No `build/`, `cmake-build*/`, or similar found at repo root.

**Build tooling present on this machine: none of the three paths Dissolve supports are usable
as-is.**

- `cmake` 3.28.3 is installed.
- `conan` is **not installed**, and `pip`/`python3 -m pip` is **not available** either
  (`No module named pip`), so it can't be installed in one step.
- `nix` / `nix-shell` are **not installed**, despite `.envrc` (`use flake`) and `flake.nix`
  being present — the Nix-based presets (`CLI-nix`, `GUI-nix`, `MPI-nix`, etc.) assume Nix
  provides dependencies (fmt, TBB, pugixml, antlr4-runtime, etc.) and won't work here.
- `ninja` (the configured generator) is also not installed.
- `pkg-config` is not installed, and `dpkg -l` shows none of fmt/TBB/antlr4/pugixml
  present as system packages, so even a manual non-Conan, non-Nix CMake configure would
  immediately fail on missing dependencies.

Internet access is available (checked `pypi.org`, got HTTP 200), so dependencies *could* be
fetched, but standing up a full toolchain (install pip → install conan → `conan install`
pulling/building ~a dozen+ C++ dependencies from source, possibly including Qt for GUI
presets → CMake configure → full ninja build) is a substantial provisioning task, not a
quick sanity check, and risks running well past a reasonable time box.

**I stopped here rather than silently failing or claiming success.** No build was attempted
beyond environment probing (checking for `conan`, `pip`, `nix`, `ninja`, `pkg-config`,
system packages). No test results are available.

**What's needed to actually build Dissolve:** either (a) Nix installed so `nix develop`/
`direnv allow` can provide the full dependency set per `flake.nix`, or (b) `pip install conan`
plus `ninja`, then `cmake --preset CLI-Debug` (or similar non-GUI preset) followed by
`conan install` and a full build. This should be done as a deliberate, time-boxed step with
its own log entry, not folded into a quick sanity check.

### Update (2026-10-13): build/test blocker resolved

Stood up a full build environment without `sudo`/root access, except for two packages
(`g++`, `pkg-config`) that genuinely require `apt` and were installed by the machine's
owner on request:
- `pip` bootstrapped at user level via the official `get-pip.py` (required
  `--break-system-packages` due to Ubuntu 24.04's PEP 668 protection — a user-site install,
  not a system-wide one).
- `conan` (2.33.0) and `ninja` installed via that user-level `pip` into `~/.local/bin`.
- A portable Eclipse Temurin JRE 17 and the official `antlr-4.13.1-complete.jar` downloaded
  directly into `~/.local/opt/` (Dissolve's CMake needs Java + the ANTLR tool jar at
  configure time to generate C++ parser code from its grammar files — not mentioned in the
  original gap analysis above since it only surfaced once Conan/CMake got further).
- `conan install . --deployer=direct_deploy --build=missing` (the same invocation pattern
  used in Dissolve's own OSX/Windows CI, `.github/workflows/build/osx/action.yml`) — most
  dependencies had prebuilt binaries for a compatible config; GSL was compiled from source.
- `cmake -G Ninja -DBUILD_TESTS=ON -DMULTI_THREADING=ON -DANTLR_EXECUTABLE=... -DJava_JAVA_EXECUTABLE=...`
  configured cleanly; `ninja` built all 705 targets with no errors.
- **`ctest`: 100% tests passed, 0 failed, out of 329** — including `GRModuleTest`,
  `SQModuleTest.WaterMethanol`, and `SiteRDFModuleTest`, the exact existing modules the
  planned CG port (see `MIGRATION_DESIGN.md`) will mirror.

The Dissolve build environment on this machine is now fully working and ready for Phase 3
coding work. This closes risk **R1** in `MIGRATION_DESIGN.md`.

## Bottom line (superseded, kept for the record — see updates above)

- ~~MuSSIC: builds, cannot be run yet for lack of trajectory data.~~ → run blocker resolved.
- ~~Dissolve: cannot be built yet in this environment for lack of Conan/Nix/Ninja tooling.~~ →
  build blocker resolved, full test suite passes.
- Neither blocker was a code problem; both were environment/data provisioning gaps, both now
  closed out.
