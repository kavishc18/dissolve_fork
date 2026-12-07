# Technical Reference — everything added for the MuSSIC → Dissolve CG port

> Local-only, per the project's standing rule for `docs/ai-context/*.md`. This is the
> "what was built and how it works" reference; `DECISION_LOG.md` is the "why" record
> and `DESIGN_DECISIONS_SUMMARY.md` is the decision-tree synthesis for the Ben
> comparison. File/line counts below are taken directly from
> `git diff --stat ad856e631..HEAD` (the fork point) — not estimated.

## 0. Scope and honesty note

This document aims to be complete, including what *doesn't* work or isn't done.
Where something is a deliberate scope cut, it's labeled as such with the reason.
Where something is a genuine limitation or open item, it's labeled as that instead
of folded into the feature list. Section 8 collects all of these in one place.

## 1. What was built, in one paragraph

A parallel, coarse-grained ("CG" / "bead") scattering pipeline mirroring Dissolve's
own atomistic `GRModule` → `SQModule` → `NeutronSQModule` chain, producing
bead-bead g(r), unweighted bead-bead S(Q), and weighted total F_CG(Q) — validated
against real MuSSIC (the actual program name; "MUSIC" in the original project
brief doesn't match the repo) output at every stage. New: 2 classes supporting a
bead "type" and its physical/scattering properties (`BeadType`, `BeadWeights`),
1 class for isotope-substitution scenarios (`IsotopeSample`), 1 new partial-set
container (`BeadPartialSet`), 2 new input-file keyword types, 3 new modules
(`CGGR`, `CGSQ`, `CGNeutronSQ`), 2 new `Functions1D` forms, 1 new `WindowFunction`
form, and small, targeted additions to 8 pieces of Dissolve's own shared
infrastructure. Net: **42 `src/` files touched, 3,631 lines added** (`git diff
--stat ad856e631..HEAD -- src/`), plus 9 new test files (1,194 lines) and ~280
new MuSSIC reference-data files for validation.

## 2. New classes

### 2.1 `BeadType` (`src/classes/beadType.h/.cpp`, 236+178 lines)

Represents one coarse-grained bead "species" — e.g. all "CE" beads in a system.
Unlike Dissolve's `AtomType`, a bead has no single chemical element.

- **Composition**: a list of `(AtomType, count)` pairs — how many of which real
  atom types notionally make up one bead instance.
- **Effective scattering length** (`effectiveScatteringLength()`): `b = Σ(count_i
  × b_i)`, summed over constituent atom types using a caller-supplied lookup
  function (so it reuses Dissolve's existing isotope-database-backed scattering
  length resolution rather than duplicating it). Requires raw fm values × 0.1
  (Dissolve's internal convention) — documented in the header after this
  unit-convention trap was found and fixed (see `DECISION_LOG.md` #16).
- **Self/single-bead scattering weight** (`selfScatteringWeight()`): `b² −
  Σ(count_i × b_i²)` — the within-bead scattering contribution no bead-bead pair
  partial captures. Has no atomistic-`NeutronSQ` equivalent; derived directly from
  MuSSIC's `neutronsq_cg.F` source, verified to 11 significant figures against
  MuSSIC's own diagnostic output before being used in module code.
- **Radius and form factor**: `radius()`/`formFactor()` (`Functions1D::Form`),
  `formFactorAt(q)` evaluates the form factor (returns 1.0, not 0.0, for `None` —
  a point bead must not attenuate scattering).
- **Radius derivation modes** (`RadiusMode`: `Fixed` / `RMSD` / `Bonded`):
  - `Fixed` — direct value via `setRadius()`, or MuSSIC's undocumented "unbonded"
    heuristic (`setRadiusFromUnbondedHeuristic()`, `0.2Å × atom count`) — added for
    capability parity, explicitly **not** validated as physically justified (no
    documentation anywhere explains it).
  - `RMSD` — per-frame accumulation of each bead instance's constituent atoms'
    RMS deviation from the bead's own centroid (`accumulateRmsdSample()` /
    `finaliseRmsdRadius()`), including MuSSIC's single-atom fallback (`rms =
    √0.5`, not 0). Validated against real MuSSIC output.
  - `Bonded` — per-frame accumulation of bead-centre-to-bead-centre distance for
    molecule-internal bonded bead pairs (`accumulateBondSample()` /
    `finaliseBondedRadius()`). MuSSIC's own implementation of this is a confirmed
    dead/never-populated-accumulator bug — this implements the clearly-intended
    physics instead, with **no real MuSSIC output to validate it against** (a
    hand-derived expected value is used in tests instead).
- **Isotope-mixing helpers**: `findMixedComponent()`, `hasExchangeableComponent()`,
  `isotopeCg()` — resolve which constituent atom type (if any) participates in a
  given `IsotopeSample`, mirroring MuSSIC's `mix_flag`/`ex_cg`/`isotope_cg` logic
  exactly, including its "last matching component wins" behaviour for the
  (MuSSIC-shared) edge case of more than one partially-mixed component.

### 2.2 `BeadWeights` (`src/classes/beadWeights.h/.cpp`, 139+282 lines)

Bead-type-pair neutron scattering weighting matrix — the bead analogue of
`NeutronWeights`, but simpler since effective lengths are precomputed per
`BeadType`.

- `addBeadType(type, fraction)` / `calculateWeights()` → `weight(i,j) = c_i × c_j
  × b_i × b_j × (2 − δ_ij)` (Faber-Ziman-style pair weight).
- `applyIsotopeSample(sample, populations, rawScatteringLengthFn)` — recomputes
  every bead type's effective length/self-weight for a given `IsotopeSample`
  (self-term mixing + exchangeable-atom pooling) and rebuilds the pair-weight
  matrix. **Mutates the `BeadType` objects in place** — a caller needing more
  than one sample's results simultaneously must build fresh `BeadType`/
  `BeadWeights` per sample (matches how every test already does it).
- `applyIntramolecularIsotopeSample(sample, speciesSequences, ...)` — a
  **separate**, programmatic-only weighting path for bonded (intramolecular)
  bead pairs, since MuSSIC treats a partially-labelled Species as a binary
  natural/labelled population mixture rather than independently mixing every
  atom instance. Not wired to any input-file keyword (see §8).

### 2.3 `IsotopeSample` (`src/classes/isotopeSample.h/.cpp`, 76+42 lines)

One named H/D-contrast scenario: a single system-wide alternate scattering
length, plus per-`AtomType` `(natural, isotope)` population-fraction splits
(must sum to 1.0) and an exchangeable-atom flag set. Deliberately **not** built
on Dissolve's own `Isotopologue`/`Isotopologues` machinery — MuSSIC's actual
mechanism (one alternate length for the whole system, not an independent
isotope per atom type per species) is narrower, and representing it directly was
judged a better fit than forcing it into the more general system.

### 2.4 `BeadPartialSet` (`src/classes/beadPartialSet.h/.cpp`, 233+592 lines)

The bead analogue of `PartialSet` — full/bound/unbound g(r)-style partials,
keyed by bead-type name instead of `AtomTypeMix`. The largest and most
structurally distinct new class, because its normalization convention
deliberately **differs from `PartialSet`'s**, to match MuSSIC's own approach:

- **Per-frame density normalization, not once-at-the-end**: `fullHistograms_`/
  `boundHistograms_` hold only the *current* frame's raw bin counts
  (`zeroFrameHistograms()`); `foldFrameIntoAccumulators(boxVolume,
  populations)` folds that frame's counts into persistent
  `fullAccumulated_`/`boundAccumulated_`/`unboundAccumulated_` arrays using
  *that frame's own* volume/populations, before the next frame's histograms are
  zeroed. This is what makes a growing box (NPT) normalize correctly — applying
  one final-frame volume to a cross-frame sum would not. For a fixed-box
  trajectory this is mathematically identical to normalizing once at the end.
- `growRange(requestedRange)` — extends histogram range (via
  `Histogram1D::extend()`, new method) without losing already-accumulated bins,
  for MuSSIC's NPT-equivalent "the cutoff is re-derived from the box every
  frame" behaviour.
- `formPartials(populations)` / `formTotals(fractions)` /
  `formTotalsPreWeighted()` — apply the remaining shell-volume/frame-count
  normalization once accumulation is done (MuSSIC's `form_partial_cg.F`).
- `addPartials(source, weighting)` — combines another `BeadPartialSet`'s
  already-normalized partials/totals/populations into this one by bead-type
  **name** (not index — orderings need not match), density-weighted. Added for
  multi-Configuration summing (§4.1); also sums `beadTypePopulations_`
  explicitly (a real bug was found and fixed here — see `DECISION_LOG.md` #19).
- Full restart-file serialization (`serialise()`/`deserialise()`), including a
  `hasHistograms` flag to correctly handle instances built via `setUpPartials()`
  only (no raw histograms — e.g. `CGSQModule`'s output), which would otherwise
  index into zero-sized arrays.
- `searchData1D(tag)` — supports Dissolve's generic `"Module//Config//Key//
  Pair//Component"` data lookup convention (wired into the generic item
  producer/serialiser/deserialiser/searcher registries, §5.3).

## 3. New input-file keyword types

### 3.1 `BeadTypeVectorKeyword` (`src/keywords/beadTypeVector.h/.cpp`, 107+269 lines)

```
BeadType  '<name>'  <radius|Unbonded|RMSD|Bonded>  <None|Gaussian|UniformSphere>  (<AtomLabel> <ScatteringLength,fm> <Count>)...
```
e.g. `BeadType 'BA' 2.0 Gaussian AT1 5.0 3` or `BeadType 'BB' RMSD None AT1 5.0 2 AT2 3.0 4`.

- `"Gaussian"` maps to `Functions1D::Form::GaussianBeadFormFactor` (MuSSIC's bead
  form factor) — **deliberately not** Dissolve's own pre-existing
  `Functions1D::Form::Gaussian` (a different parameter convention, used for
  broadening). The keyword does its own name mapping rather than reusing
  `Functions1D::forms()` directly, to avoid that collision.
- Atom labels are bead-local bookkeeping only (not Dissolve `CoreData`
  `AtomType`s) — the same label reused across lines resolves to the same cached
  object (needed for isotope-mixing component identity) and must keep a
  consistent scattering length.
- Exposes `atomTypeByLabel()`/`atomTypeScatteringLength()` so other keywords
  (the isotope-mixing ones below) can resolve the *same* cached objects.

### 3.2 `IsotopeFractionVectorKeyword` (`src/keywords/isotopeFractionVector.h/.cpp`, 60+83 lines)

```
IsotopeFraction  <AtomLabel>  <natural>  <isotope>  [Exchangeable]
```
e.g. `IsotopeFraction AT1 0.4 0.6 Exchangeable`. `AtomLabel` must match a label
declared in the source `CGGRModule`'s own `BeadType` keyword lines; resolved at
`process()` time once module linking has happened.

## 4. New modules

All three registered in `src/module/types.h`/`src/modules/registry.cpp` under
category "Correlation Functions", alongside Dissolve's existing `GR`/`SQ`/
`NeutronSQ`.

### 4.1 `CGGRModule` (`src/modules/cgGR/`, ~229+331 lines across 3 files)

Computes bead-bead g(r) (full/bound/unbound) from `SpeciesSite`-derived bead
positions. Keywords: `Configuration` (one or more — see below),
`BeadSites` (`SpeciesSiteVectorKeyword`, reused unmodified — groups sites into
bead types by the defining `SpeciesSite`'s own name), `BeadType`
(`BeadTypeVectorKeyword`, optional — input-file-driven bead definitions
consumed by `CGSQModule`/`CGNeutronSQModule`), `BinWidth`, `Range`.

- **Simple double-loop pairing, no cell-list acceleration** — a deliberate scope
  cut, since post-coarse-graining bead counts are expected to be far smaller
  than atom counts.
- **Multi-Configuration summing**: `Configuration` accepts one or more targets
  (`ConfigurationVectorKeyword`, keyword name kept *singular* for backward
  compatibility with every pre-existing single-Configuration input file — see
  `DECISION_LOG.md` #19). Each target Configuration's own g(r) is still
  published under its existing `{cfg}//OriginalGR` tag; a combined,
  Configuration-name-free `OriginalGR` tag holds the density-weighted average
  across all targets (mirrors `GRModule::sumUnweightedGR()`/`effectiveDensity()`
  exactly, substituting bead density for atomic density). **No MuSSIC analog at
  all** — MuSSIC always processes exactly one trajectory; this exists purely for
  parity with Dissolve's own `GRModule` convention, and was validated only by a
  self-consistency check (two identical Configurations summed must reproduce the
  single-Configuration result exactly), not against real MuSSIC output.
- Auto-wires `BeadType` keyword entries with `RadiusMode::RMSD`/`Bonded` into its
  own accumulator maps and re-finalizes every targeted bead type's radius every
  frame (safe to do every frame — proven to converge to the same exact value a
  single-pass-then-finalize approach would give).

### 4.2 `CGSQModule` (`src/modules/cgSQ/`, ~177+96 lines across 4 files)

Fourier-transforms a source `CGGRModule`'s bead-bead g(r) into **unweighted**
bead-bead S(Q). Keywords: `SourceCGGR` (module-target), `QMin`/`QMax`/`QDelta`,
`QBroadening` (`Function1DKeyword`), `WindowFunction`.

- **Deliberately applies no bead form factor** — MuSSIC itself only applies its
  form factor at the *weighted* (`CGNeutronSQ`-equivalent) stage, never to
  unweighted S(Q); this was corrected from the original task description based
  on prior source research, not treated as an open question.
- `WindowFunction::Form::CGLorch0` — a window function matching MuSSIC's own
  `Lorch0` convention specifically (see §5.1); requires `QBroadening` to be
  `OmegaDependentGaussian` so its coupled FWHM parameter is available.
- Reads the combined `"OriginalGR"` tag and `CGGRModule::effectiveDensity()`
  (post multi-Configuration-summing change) rather than a single Configuration's
  own box volume.

### 4.3 `CGNeutronSQModule` (`src/modules/cgNeutronSQ/`, ~139+178+36+78 lines
across 4 files)

Applies neutron scattering weights to a source `CGSQModule`'s unweighted S(Q),
producing the weighted total **F_CG(Q) — the headline validation target for the
whole port.** Keywords: `SourceCGSQ` (module-target), `IsotopeSampleName`
(`StringKeyword`), `AlternateScatteringLength` (`DoubleKeyword`),
`IsotopeFraction` (`IsotopeFractionVectorKeyword`).

- Uses `BeadWeights` (bead-pair cross term) **plus** each bead type's
  `selfScatteringWeight()` (the within-bead term with no atomistic equivalent —
  §2.1) and `formFactorAt()` (the only place a bead form factor is actually
  applied).
- **Auto-builds `BeadWeights`** from the source `CGGRModule`'s `BeadType`
  keyword definitions and the *actual simulated* bead-type populations if none
  were set programmatically — mirroring how Dissolve's own `NeutronWeights`
  derives concentrations from real `AtomType` populations rather than requiring
  them as separate input.
- **Auto-applies a keyword-driven isotope sample** (self-term mixing +
  exchangeable pooling) once, if `IsotopeSampleName` is set. **Intramolecular
  cross-term mixing (`BeadWeights::applyIntramolecularIsotopeSample()`) is
  NOT wired to any keyword** — remains programmatic-only, an explicitly
  documented, deferred gap (not an oversight).
- `setBeadWeights()` remains available for the fully-programmatic path used by
  this port's own earlier tests.

## 5. Shared Dissolve infrastructure touched

Every change here is small and additive — nothing in this section removes or
changes behaviour for any pre-existing, non-CG module, confirmed by the full
354-test regression suite passing throughout.

### 5.1 `src/math/function1D.h/.cpp` — two new `Functions1D::Form` values

- `UniformSphere` — `3(sin x − x·cos x)/x³`, `x = Q·σ`, MuSSIC's uniform-sphere
  bead form factor (`bead_size.F:102-104`).
- `GaussianBeadFormFactor` — MuSSIC's own Gaussian bead form factor
  (`exp(-0.5·(Q·0.51·σ)²)`, `bead_size.F:88`) — a **distinct** form from
  Dissolve's own pre-existing `Form::Gaussian`/`ScaledGaussian`/
  `OmegaDependentGaussian`, which use different parameter conventions for
  broadening, not bead form factors. Keeping it separate avoids a silent
  parameter-convention mismatch (the exact mistake later also avoided for the
  window function, below).

### 5.2 `src/math/windowFunction.h/.cpp` — `WindowFunction::Form::CGLorch0`

MuSSIC's own "Lorch0" (`sinefFt.F`) is **not the same function** as Dissolve's
pre-existing `Lorch0`, despite the shared name: MuSSIC's uses
`sin(x·σ)/(x·σ)` with `σ` **coupled to the broadening step's own FWHM**
(`σ = FWHM/(2√(2 ln 2))`, the same value `OmegaDependentGaussian` broadening
uses internally) rather than a lengthscale derived from the data's own x-range.
Added as a distinct `Form` (`setSigma()` must be called explicitly — the only
`Form` that isn't self-deriving in `setUp()`) rather than silently changing
Dissolve's own `Lorch0` or overloading it with a second meaning.

### 5.3 `src/math/histogram1D.h/.cpp` — `Histogram1D::extend(newMaximum)`

Extends a histogram's upper bound in place, preserving existing bin counts and
appending zero bins — a no-op if the new maximum doesn't exceed the current one.
Used by `BeadPartialSet::growRange()` for NPT/growing-box support.

### 5.4 Generic item system — `BeadPartialSet` registered as a first-class item type

`src/items/producers.cpp`, `serialisers.cpp`, `deserialisers.cpp`,
`searchers.cpp` each gained one `registerX<BeadPartialSet>(...)` call, giving
`BeadPartialSet` the same generic-item/restart-file/data-lookup support every
existing Dissolve data type (`PartialSet`, `Data1D`, ...) already has. Without
this, CG module results could not be found by Dissolve's generic
`"Module//Key"`-style lookup, persisted to restart files, or located by test
harness helpers like `checkData1D`.

### 5.5 `src/module/module.h/.cpp`, `src/module/layer.cpp` — module linking

- `module.cpp`'s existing target-configuration logic
  (`getCurrentTargetConfigurations()`, `setTargets()`) already dispatched
  correctly between `ConfigurationKeyword` and `ConfigurationVectorKeyword` by
  the keyword's actual type — unmodified, just relied upon.
- `layer.cpp`'s `ModuleLayer::allTargetedConfigurations()` **did not** — it
  hardcoded "a keyword named `'Configuration'` is always a `ConfigurationKeyword`,
  one named `'Configurations'` is always a `ConfigurationVectorKeyword`", a
  name-based guess rather than a type check. This broke the moment `CGGRModule`
  reused the name `"Configuration"` for a vector-typed keyword (multi-Config
  summing, §4.1). **Fixed to dispatch by the keyword's actual `typeIndex()`
  instead** — a genuine, pre-existing latent fragility in Dissolve's own code,
  not specific to this port, now fixed for any future module that reuses a
  keyword name across types. (`DECISION_LOG.md` #19.)

### 5.6 `src/module/types.h`, `src/modules/registry.cpp` — module registration

Three new `ModuleTypes::ModuleType` enum values (`CGGR`, `CGNeutronSQ`, `CGSQ`)
and their `ModuleRegistry` registrations (name, description, "Correlation
Functions" category) — the standard pattern every Dissolve module follows.

## 6. Test coverage

9 new test files, 1,194 lines, plus ~280 new MuSSIC reference-data files under
`tests/music-reference/` (several dedicated synthetic trajectories + MuSSIC
output, generated specifically to isolate one physics question at a time — see
`DECISION_LOG.md` #5/#15/#16/#18).

| Test file | Covers | Validated against |
|---|---|---|
| `tests/classes/beadType.cpp` | `BeadType` construction, effective/self scattering length | Hand-computed dodecane values (MUSIC_NOTES §2) |
| `tests/classes/beadWeights.cpp` | `BeadWeights` pair-weight matrix, clear/reset | Hand-computed |
| `tests/math/function1D.cpp` (additions) | `UniformSphere` point-scatterer limit, sample value, first zero | Hand-computed |
| `tests/modules/cgGR.cpp` | Bead-bead g(r), RMSD/Bonded radius (programmatic + keyword-wired), NPT growing-box, restart round-trip, multi-Configuration summing | Real MuSSIC `CG-unweighted-*.gr` (to ~1e-6–1e-29); multi-Config case is self-consistency only (no MuSSIC analog) |
| `tests/modules/cgSQ.cpp` | Unweighted bead-bead S(Q), no broadening | Real MuSSIC `CG-unweighted-*.sq` (RMSE 2–13e-3, per-partial tolerance) |
| `tests/modules/cgNeutronSQ.cpp` | Weighted F_CG(Q), self-term, keyword-wired auto-build, windowed (`CGLorch0`) | Real MuSSIC `*-CG-weighted-total.sq` (RMSE 2.4–3.3e-3) |
| `tests/modules/cgAtomisticMapping.cpp` | On-the-fly atomistic→CG mapping (multi-atom `SpeciesSite`), RMSD radius keyword-wired | Real MuSSIC `compare_CG_atomistic` output (g(r) ~1e-15, S(Q)/F(Q) few×1e-3) |
| `tests/modules/cgIsotopeMixing.cpp` | Self-term mixing, exchangeable pooling, intramolecular cross-term mixing (programmatic + keyword-wired variants) | Real MuSSIC isotope-mixing reference runs |

Full project regression suite as of the last full run: **354/354 pass**
(`ctest -j8`), including every pre-existing non-CG test unchanged.

## 7. Input-file example (end-to-end)

```
Module  CGGR  'CGGR01'
  Configuration  'Bulk'
  BeadSites  Dimer  'BA'  Dimer  'BB'
  BeadType  'BA'  2.0  Gaussian  AT1  5.0  3
  BeadType  'BB'  RMSD  None     AT1  5.0  2  AT2  3.0  4
  Range  20.0
  BinWidth  0.2
EndModule

Module  CGSQ  'CGSQ01'
  SourceCGGR  'CGGR01'
  QMin  0.1  QMax  10.0  QDelta  0.02
  WindowFunction  None
EndModule

Module  CGNeutronSQ  'CGNeutronSQ01'
  SourceCGSQ  'CGSQ01'
  IsotopeSampleName  'DeuteratedSample'
  AlternateScatteringLength  6.671
  IsotopeFraction  AT1  0.4  0.6  Exchangeable
EndModule
```

## 8. Known limitations, deliberate scope cuts, and open items (complete list)

Nothing here is hidden elsewhere — this is the single place to check "is X done."

- **Intramolecular (bound-pair) isotope cross-term mixing has no input-file
  keyword.** `BeadWeights::applyIntramolecularIsotopeSample()` exists and is
  tested, but only reachable programmatically.
- **Mass-weighted vs. unweighted bead centroids**: a documented decision
  (reversed mid-project after reading MuSSIC's user guide) says the port should
  default to mass-weighted bead centers — this was **never actually
  implemented** in any test fixture, and every CG test species happens to use a
  single element, so the distinction has never been numerically exercised
  either way. Tracked as open (`DECISION_LOG.md` #20), not silently resolved.
- **No compact `cg_mapping`-style repeating-bead-pattern authoring syntax.**
  Beads are authored one `SpeciesSite` at a time; judged low-value syntax sugar,
  not a capability gap.
- **No GUI widgets** for the three new modules, unlike every other scattering
  module in Dissolve — explicitly cut per direct instruction (lowest priority).
- **No `log_linear` Q-axis binning option** (MuSSIC's `bin_type`) — but neither
  does Dissolve's own atomistic `SQModule`; an inherited Dissolve-wide
  limitation, not something the CG port specifically skipped.
- **`0.2Å × atoms-per-bead` radius heuristic and the Lorch-window/broadening
  lengthscale conflation**: implemented/replicated respectively for capability
  parity, but their physical justification (if any) was never found in any
  MuSSIC documentation read.
- **`CGGRModule`'s bonded-average radius derivation has no real MuSSIC output to
  validate against** — MuSSIC's own implementation never populates the
  accumulators it reads from (a confirmed, real, user-facing MuSSIC bug per its
  own user guide). This port implements the clearly-intended physics instead,
  validated only by a hand-derived expected value from the raw trajectory data.
- **Multi-Configuration summing for `CGGRModule` has no MuSSIC analog at all**
  and is validated only by self-consistency (two identical Configurations
  summed reproduce the single-Configuration result exactly), not against real
  MuSSIC output.
- **No cell-list spatial acceleration** for bead-bead pairing — a simple double
  loop, on the stated assumption that post-coarse-graining bead counts are much
  smaller than atom counts. Not benchmarked against a large system; revisit if
  performance ever becomes a real problem.
- **Atomistic MuSSIC capability was never ported** — Dissolve already has its
  own, independently-developed atomistic g(r)/S(Q)/NeutronSQ pipeline; this
  project only targeted MuSSIC's coarse-grained-specific capability.
- Two pre-existing Dissolve test-harness fragilities were found and documented
  but **not fixed** (declared out of scope for a scattering-physics port):
  stale `TestOutput_*`/`.rewrite` scratch files under concurrent test execution,
  and the `iterateRestart` chunk-size-1 framework limitation noted in testing.

See `DECISION_LOG.md` for the full reasoning behind every item above, and
`DESIGN_DECISIONS_SUMMARY.md` for the decision-tree-level synthesis.
