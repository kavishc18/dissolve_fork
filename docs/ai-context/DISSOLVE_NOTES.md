# Dissolve Architecture Notes (Phase 1 — AI-assisted MUSIC port)

Scope: read-only study of the working tree at HEAD `ad856e631` on `develop` (the
agreed, pre-port fork point — no other branches, PRs, or git history were consulted).
Every claim below is grounded in an actual file read; `file:line` references are given
so they can be re-verified. Where I'm inferring rather than quoting, it's flagged
explicitly.

No file, module, or class resembling the MUSIC/MuSSIC port (coarse-grained
scattering) was found anywhere in `src/` — the module registry (`src/modules/registry.cpp`)
lists only standard atomistic analysis/evolution modules (see §1).

---

## 1. Module system (`src/module/`, `src/modules/registry.*`)

Dissolve packages every analysis/evolution capability as a **Module**: a subclass of
the abstract base `Module` (`src/module/module.h`).

- `ModuleTypes::ModuleType` (`src/module/types.h:9-54`) is a plain enum of every module
  type (e.g. `GR`, `SQ`, `NeutronSQ`, `XRaySQ`, `EPSR`, `MD`, `AtomShake`, ...).
  `ModuleTypes::moduleType()` converts between the enum and its string keyword via an
  `EnumOptions` table built in `src/module/module.cpp:17-58`.
- `Module` (`src/module/module.h:20`) holds:
  - a `KeywordStore keywords_` (§3) — the module's input-file-exposed options;
  - control state: `frequency_`, `enabled_`, `executeIfTargetsUnchanged_`;
  - the pure-virtual hook each module must implement:
    `virtual ExecutionResult process(ModuleContext &moduleContext) = 0;` (module.h:104);
  - optional overridable hooks: `setTargets()` (binds target `Configuration`s, and,
    importantly, lets a module find *other modules* it depends on — see SQ/NeutronSQ
    below) and `setUp()` (one-time setup, e.g. validating/loading reference data).
  - `executeProcessing()` (module.cpp:277-303) is the non-virtual driver called by the
    layer runner: it checks target `Configuration`s haven't gone stale
    (`checkConfigurationTargets`, using a per-Configuration `contentsVersion()` counter
    to detect "nothing changed, skip"), times the call to `process()`, and returns an
    `ExecutionResult` (`Failed`/`Success`/`NotExecuted`).
- **Registration**: `ModuleRegistry` (`src/modules/registry.cpp`) is a singleton
  (Meyer's singleton, `instance()`, registry.cpp:132-137) whose constructor calls
  `registerProducer<ConcreteModule>(EnumValue, "description", "Category")` once per
  module type (registry.cpp:47-104). `registerProducer` (declared in `registry.h`,
  templated — not read in full, but usage is unambiguous) stores a factory
  (`std::function<Module*()>`) keyed by `ModuleTypes::ModuleType`, plus category/
  description metadata used for the GUI's "add module" menu. `ModuleRegistry::create()`
  (registry.cpp:150-172) looks up the factory, instantiates, assigns a unique name via
  `DissolveSys::uniqueName`, and optionally appends the new instance directly into a
  `ModuleLayer`.
- **Adding a new module type** (inferred from the pattern, not an explicit tutorial):
  1. Add an enum value to `ModuleTypes::ModuleType` (`types.h`) and a matching string
     entry in the `EnumOptions` table (`module.cpp`).
  2. Create `src/modules/<name>/<name>.h` / `.cpp` with a class deriving from `Module`,
     declaring its keywords in the constructor and implementing `process()`.
  3. `#include` the header and call `registerProducer<...>()` in
     `src/modules/registry.cpp`.
  4. Add the new subdirectory to `src/modules/CMakeLists.txt` (not opened, but every
     existing module subdir has its own `CMakeLists.txt`, implying each is added as a
     subdirectory/static-lib target there).
  5. (If it should appear in the GUI) add a widget under `<name>/gui/` and register it
     in `src/modules/widgetProducer.cpp` — every scattering module (gr, sq, neutronSQ)
     has a `gui/` subfolder.

A `ModuleLayer` (`src/module/layer.h`, not fully read) is an ordered list of module
instances executed together each main-loop iteration — this is how, e.g., "evolve with
MD, then compute GR, then SQ, then NeutronSQ" pipelines are expressed in an input file.

---

## 2. Core data model (`src/classes/`)

- **`AtomType`** (`src/classes/atomType.h:15`) — a named, per-force-field *type label*
  (e.g. "OW", "HW"): chemical element (`Z_`), short-range `InteractionPotential`,
  atomic `charge_`, and a global `index_` used to address rows/columns in type-indexed
  matrices (see `PartialSet` below). AtomTypes are shared (via `std::shared_ptr`)
  across Species and Configurations — they are the "columns" against which all
  pairwise partials (g(r), S(Q), neutron weights) are indexed.
- **`Species`** (`src/classes/species.h:28`) — a *molecule template*: a fixed list of
  `SpeciesAtom` (element, position, charge, assigned `AtomType`), plus intramolecular
  topology (`bonds_`, `angles_`, `torsions_`, `impropers_`, species.h:136-142),
  `SpeciesSite` definitions (analysis sites), and `Isotopologue` definitions (isotopic
  substitution patterns used for neutron weighting). `Species::atomTypes()`
  (species.h:119) derives the distinct `AtomTypeMix` used by that species.
- **`Configuration`** (`src/classes/configuration.h:35`) — an actual simulation box: a
  `Generator` (procedure that builds/fills the box, configuration.h:52-53), a
  population table `speciesPopulations_` (vector of `(Species*, count)`,
  configuration.h:79), the realised `Molecule`/`Atom` vectors (configuration.h:85-87),
  a `Box` (periodicity/geometry) and `CellArray` (spatial partitioning for neighbour
  searches), and `atomTypePopulations_` (an `AtomTypeMix` — the per-configuration
  count of each AtomType, used for normalisation/weighting, e.g. density). A
  `VersionCounter contentsVersion_` (configuration.h:83) is bumped on any atom/position
  change; this is what `Module::checkConfigurationTargets` polls to decide whether a
  module needs to re-run.
- Relationship: `Configuration` is built from a recipe that instantiates `Molecule`s
  (realised copies with concrete `Atom` positions) from one or more `Species`
  templates; every `Atom`/`SpeciesAtom` carries a pointer to its shared `AtomType`.
  Scattering modules operate on a `Configuration`'s atom-type-indexed partials, and
  isotope/weighting information comes from the originating `Species`' `Isotopologue`s.

---

## 3. Keyword / input system (`src/keywords/`)

- `KeywordBase` (`src/keywords/base.h:28`) is the abstract root for every keyword type.
  It stores `name_`/`description_`, and declares the parse/serialise contract:
  `deserialise(LineParser&, startArg, CoreData&)` (reads from the text input file) and
  `serialise(LineParser&, keywordName, prefix)` (writes it back out, e.g. for restart
  files). `KeywordType` (base.h:83-89) distinguishes `Standard` keywords from
  `Restartable` (also round-tripped through the restart file), `Target` (identifies a
  dependency, e.g. a source `Configuration` or source `Module` — see below), and
  `Deprecated` (parsed for backward compatibility but hidden/ignored otherwise).
- Concrete keyword types live as one class per file in `src/keywords/`: `bool.h`,
  `double.h`, `integer.h`, `optionalDouble.h`, `optionalInt.h`, `range.h`,
  `rangeVector.h`, `enumOptions.h`, `function1D.h` (a broadening/peak-shape function +
  parameters), `fileAndFormat.h` (filename + format enum, e.g. for reference data),
  `atomTypeVector.h`, `elementVector.h`, `isotopologueSet.h`, `species.h`,
  `configuration.h`/`configurationVector.h` (target Configuration(s) —
  `addTarget<ConfigurationVectorKeyword>`), `module.h`/`moduleVector.h` (a pointer to
  another module of a specific type — this is literally how modules chain, e.g. SQ's
  `SourceGR` keyword, §4), `expression.h`/`nodeValue.h` (for the analysis-procedure/
  generator DSL).
- A module declares its keywords in its constructor via the `KeywordStore` member
  (e.g. `keywords_.add<DoubleKeyword>("BinWidth", "...", binWidth_, 1.0e-3)` —
  GR module, `src/modules/gr/gr.cpp:20`). The call binds the keyword's name/description/
  input-file-parsing behaviour directly to a bound C++ member variable, and the last
  positional args are typically validation bounds (min value, etc.) or, for optional
  types, the sentinel text shown when unset (e.g. `"Off"`, `"No Minimum Limit"`).
  `keywords_.setOrganisation("Options", "Range", ...)` groups keywords into named
  sections/subsections purely for GUI presentation. `keywords_.addTarget<...>()` marks
  a keyword as a *target* dependency (checked by `checkConfigurationTargets`).
  `keywords_.addDeprecated<...>()` keeps old input-file keyword names working while
  routing them to the same backing variable.
- Net effect: a module's full keyword list **is** its input-file syntax — there is no
  separate parser/grammar per module; `KeywordStore` + `LineParser` handle generic
  tokenisation and type conversion.

---

## 4. Existing scattering modules — GR → SQ → NeutronSQ (and XRaySQ)

These three (four, with XRaySQ) modules form an explicit **pipeline**, wired together
via `ModuleKeyword<T>` target keywords (not automatic — the input file must name which
instance of the upstream module to use):

```
GRModule  --(ModuleKeyword<const GRModule> "SourceGR")-->  SQModule
SQModule  --(ModuleKeyword<const SQModule> "SourceSQs")--> NeutronSQModule  (and XRaySQModule, analogous)
```//`src/modules/sq/sq.cpp:15-16`, `src/modules/neutronSQ/neutronSQ.cpp:16-17`

### GR — `src/modules/gr/` (partial & total g(r))
Computes atom-type-pair-resolved radial distribution functions for one or more target
`Configuration`s (`targetConfigurations_`, a `ConfigurationVectorKeyword`,
`gr.cpp:16-17`).
- Keywords (`gr.cpp:14-51`): `BinWidth` (default 0.025 Å), `Range` (optional; defaults
  to half-cell range, i.e. `Box::inscribedSphereRadius()` — see `process.cpp:51`),
  `Averaging`/`AveragingScheme` (combine N historical partial sets), `IntraBroadening`
  (a `Function1DWrapper`, default Gaussian σ=0.18, applied to *intramolecular* (bound)
  g(r) only), `Smoothing`, `Save`/`SaveOriginal`, and an `Advanced` group with
  `InternalTest` and `Method` (`Auto`/`Cells`/`Simple`/`Test` — selects which pair-
  counting algorithm to use: cell-list-accelerated vs. naive double loop, `gr.h:28-35`).
- Result is a `PartialSet` (`src/classes/partialSet.h:17`): for every unique
  `AtomType` pair it stores three histogram-derived `Data1D` curves — `partials_`
  (full), `boundPartials_` (intramolecular/bonded contributions only), and
  `unboundPartials_` (intermolecular) — plus summed totals (`total_`, `boundTotal_`,
  `unboundTotal_`). This bound/unbound split is structural throughout the pipeline:
  SQ and NeutronSQ each separately transform/weight the bound and unbound parts before
  recombining (see below), because bound (intramolecular) correlations need different
  broadening than unbound (intermolecular) ones.
- Core algorithm (not fully quoted — `functions.cpp` is 709 lines): per-pair-of-atoms
  distance binned into `Histogram1D`s at `binWidth_` spacing out to `rdfRange`, with
  `CellsMethod` using the `CellArray` neighbour list for speed and `SimpleMethod`
  doing a full double loop (used as a correctness oracle via `InternalTest`).

### SQ — `src/modules/sq/` (g(r) → unweighted S(Q), via sine Fourier transform)
Takes a `GRModule*` as its sole target (`SourceGR`, `sq.cpp:15-16`) and Fourier-
transforms every unweighted partial g(r) into S(Q).
- Keywords: `QMin`/`QMax`/`QDelta` (default 0.01–30.0 Å⁻¹, step 0.05), `QBroadening`
  (instrument resolution function, a `Function1DWrapper`), `WindowFunction` (for
  damping Fourier truncation ripples), `IncludeBragg`/`BraggQBroadening` (optionally
  fold in Bragg-peak intensities from a `BraggModule`), `Averaging`/`AveragingScheme`,
  `Save`.
- Core transform, `SQModule::calculateUnweightedSQ` (`src/modules/sq/functions.cpp:15-54`):
  for every atom-type pair, in parallel (`dissolve::for_each_pair(ParallelPolicies::par, ...)`),
  - full & unbound partials: subtract 1.0 (converts g(r)→(g(r)-1)=h(r)) then
    `Fourier::sineFT(data, 4·π·ρ, qMin, qDelta, qMax, windowFunction, broadening)`
    (functions.cpp:33-34, 42-43);
  - bound partial: FT'd *without* subtracting 1 (functions.cpp:37-38), since the
    intramolecular partial isn't referenced to the bulk density;
  - `unweightedsq.formTotals(true)` sums partials into the total S(Q) weighted by
    atom-type concentrations (method not opened, but name/usage is unambiguous from
    call sites).
  - `Fourier::sineFT` itself (`src/math/ft.cpp:17ff`) does a direct (non-FFT) discrete
    sine transform: for each output Q value it accumulates
    `Σ_r [r·g(r)·Δr] · sin(r·Q) · window(r,Q) · broadening_FT(r,Q)` (ft.cpp:64-78) —
    i.e. broadening is applied via the convolution theorem by multiplying the
    broadening function's own Fourier transform into the integrand, rather than
    convolving in real space first (explained in the code comment, ft.cpp:20-36).
    This is a brute-force O(N_r × N_Q) sum, parallelised with `dissolve::transform`,
    not an FFT — presumably because r-spacing/Q-range combinations are small and
    irregular windowing/broadening per-point makes an FFT awkward.

### NeutronSQ — `src/modules/neutronSQ/` (unweighted S(Q) → neutron-weighted F(Q))
Takes an `SQModule*` as its target (`SourceSQs`, `neutronSQ.cpp:16-17`) and applies
isotopic neutron-scattering weights.
- Keywords: `Exchangeable` (atom types treated as mutually exchangeable for H/D-type
  isotope averaging), `Isotopologue` (per-species isotopologue population mix),
  `NormaliseTo` (none / average-of-squares / square-of-average — the classic Faber-
  Ziman-style normalisation choice), a `Reference` F(Q) file+format for comparison to
  experiment (with its own independent FT controls: `ReferenceFTQMin/Max`,
  `ReferenceFTDeltaR`, `ReferenceWindowFunction`, `ReferenceNormalisedTo` — these let
  Dissolve FT a reference *experimental* F(Q) back into g(r) space for display/EPSR),
  and `Save*` flags.
- `calculateWeights()` (`functions.cpp:99-120`) pulls species populations from the
  upstream `GRModule`, resolves each species' isotopologue mix from
  `isotopologueSet_` (falling back to `sp->naturalIsotopologue()` if unspecified), and
  builds a `NeutronWeights` object from them plus the `exchangeable_` atom type list.
  `NeutronWeights` itself (`src/classes/neutronWeights.h`, not opened in detail) is
  presumably where per-isotope coherent scattering lengths are looked up and combined
  into the standard Faber-Ziman concentration/scattering-length weight
  `c_i c_j b_i b_j (2-δ_ij)`.
- `calculateWeightedGR`/`calculateWeightedSQ` (`functions.cpp:11-96`) apply
  `weights.weight(i,j)` to the unbound partial and `weights.intramolecularWeight(i,j)`
  to the bound partial separately, sum them into the full partial, call
  `formTotals(false)`, then optionally divide by a normalisation constant
  (`boundCoherentAverageOfSquares()` or `boundCoherentSquareOfAverage()`).

### Comparison to a generic atomistic S(Q) calculation
This matches the standard textbook approach (e.g. as used in EPSR/Gudrun-style
analysis): g(r) → sine FT → S(Q) → isotope/element weighting → F(Q), with explicit
bound/unbound splitting so intramolecular form-factor-like contributions don't need
the bulk-density normalisation that intermolecular correlations do. The direct
(non-FFT) sine transform with analytic broadening via the convolution theorem is
somewhat unusual engineering (most codes either FFT on a regular grid or convolve in
r-space first) but is well suited to irregular/short-range intramolecular broadening
and lets different broadening functions be swapped per Q-range without regridding.
**For a coarse-grained analogue**, the obvious touchpoints are: (a) whatever
replaces per-atom-type pair indexing (CG "bead types" instead of `AtomType`s), (b)
how/whether the bound-vs-unbound split translates to CG topology, and (c) whether CG
form factors (bead shape/size smearing, per the MuSSIC `bead_size.F`/`form_partial*`
modules found in `/home/kc1806/projects/MuSSIC/src`, not inspected in this report)
plug in as an additional `Function1DWrapper`-style broadening term at the SQ stage
rather than requiring a new module from scratch.

---

## 5. Build system

- **CMake**: `cmake_minimum_required(VERSION 3.24)`, `project(Dissolve LANGUAGES CXX C)`
  (`CMakeLists.txt:1,30`), C++ standard 20 generally (`:52`) bumped to 23 for the GUI
  target (`:182`). `enable_testing()` at `:366` (inside what is presumably a
  `BUILD_TESTS` guard). Required packages found via `find_package`: `CLI11`,
  `toml11`, `pugixml`, `GSL`, `antlr4-runtime`/`ANTLR` (the keyword/analysis DSL is
  ANTLR-generated), plus conditionally `MPI`, `TBB`/`ParallelSTL`, and (for the GUI
  build) `Freetype`, `FTGL`, `OpenGL`, `GLUT`.
- **Conan** (`conanfile.py`): dependencies pulled as packages — `cli11/2.5.0`,
  `pugixml/1.15`, `onetbb/2021.10.0`, `onedpl/2022.3.0`, `toml11/3.7.0`,
  `antlr4-cppruntime/4.13.1`, `gsl/2.7.1`, plus `gtest/1.17.0` and `benchmark/1.8.4`
  on Linux (or Windows debug with `msvc_dev`). Tool requirement: `cmake/3.27.9`.
  `layout()` uses Conan's standard `cmake_layout`.
- **CMakePresets.json**: a `base` hidden preset (Ninja generator, builds into
  `build/`, installs to `build/install/`, exports compile commands), a `nix` preset
  (disables Conan, `CONAN=OFF` — implying Nix/`flake.nix` provides dependencies
  directly instead), and a `tests` preset turning on `BUILD_TESTS`/`BUILD_BENCHMARKS`.
  Typical flow (inferred): `conan install . --build=missing` then
  `cmake --preset <preset>` then `cmake --build build/`.
- A `flake.nix`/`flake.lock` alternative build path exists for Nix users, bypassing
  Conan entirely (not inspected in depth).

## 6. Test conventions (`tests/`)

- Directories split roughly by layer: `tests/classes`, `tests/keywords`, `tests/math`,
  `tests/modules` (one file per module, e.g. `gr.cpp`, `sq.cpp`, `neutronSQ.cpp`,
  `xRaySQ.cpp`), `tests/procedure`, `tests/workflows`, `tests/ff`, `tests/io`,
  `tests/intramolecular`, `tests/pairPotentials`, `tests/gui`, plus `tests/data/` for
  fixtures (reference EPSR output files under `tests/data/epsr25/...`, DL_POLY/Moscito
  config files, CIFs, etc.).
- Framework: GoogleTest (`#include <gtest/gtest.h>`). `tests/CMakeLists.txt:8` defines
  a `dissolve_add_test(...)` CMake function that presumably compiles each test file
  into its own binary and calls `add_test(NAME ... COMMAND ...)` (`:57`) to register it
  with CTest — so `ctest` (after building with `BUILD_TESTS=ON`) runs the whole suite.
- **System tests** work by driving a full Dissolve input file end-to-end and comparing
  numeric output to reference data: e.g. `tests/modules/neutronSQ.cpp:16-31`
  (`NeutronSQModuleTest.Water`) calls `systemTest.setUp("dissolve/input/correlations-water.txt")`
  (an input file under `tests/data/dissolve/input/`), runs one iteration
  (`dissolve().iterate(1)`), then asserts
  `systemTest.checkData1D("D2O//WeightedSQ//Total", {referenceFile, format, xCol, yCol}, tolerance)`
  — i.e. it compares a named internal data object (addressed by a `//`-separated path
  resembling `<Species/Isotopologue>//<ProcessingDataKey>//<Component>`) against a
  column from a known-good reference file (here, real EPSR `.u01` output), to a stated
  absolute tolerance (e.g. `3.0e-4`). This is the direct template to follow for
  validating a ported CG module's output against reference MUSIC output.

---

## Honesty / confidence notes

- High confidence (directly quoted/read): Module base class contract, ModuleType enum
  and registry mechanism, Module/Species/Configuration/AtomType field layouts, all
  three scattering modules' keyword lists and constructors, the SQ unweighted
  transform function in full, the NeutronSQ weighting functions in full, the `sineFT`
  core loop, the system-test pattern.
- Inferred, not directly confirmed: exact behaviour of `registerProducer` (template
  not opened — behaviour deduced from call sites and `produce()`/`create()`), the full
  707-line GR pair-counting implementation (only skimmed structurally, not every line),
  `NeutronWeights`' internal scattering-length lookup, `formTotals()`'s exact weighting
  formula, `ModuleLayer`'s execution-order semantics, and the exact Conan/CMake
  invocation sequence (reconstructed from config files, not run end-to-end in this
  pass).
- Did not inspect, by design: anything under `/home/kc1806/projects/MuSSIC` beyond its
  top-level file listing and README (that's the MUSIC side, covered separately); no
  git history, branches, or PRs of this Dissolve fork were examined.
- No file, class, module name, or branch resembling an existing MUSIC/CG-scattering
  port was encountered anywhere in the Dissolve working tree during this research.
