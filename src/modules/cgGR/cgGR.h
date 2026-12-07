// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "classes/beadPartialSet.h"
#include "classes/beadType.h"
#include "module/module.h"
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

// Forward Declarations
class AtomType;
class BeadTypeVectorKeyword;
class Configuration;
class SpeciesSite;

// CGGR Module
//
// Computes bead-bead radial distribution functions (full/bound/unbound) for coarse-grained
// "bead" pseudo-particles, analogous to GRModule but keyed by bead-type name instead of
// AtomType (see docs/ai-context/GAP_ANALYSIS.md and docs/ai-context/MIGRATION_DESIGN.md Increment 2).
//
// Bead positions are obtained from the existing SpeciesSite/SiteSelector machinery (one
// SpeciesSite per bead instance); bead-type identity is simply the defining SpeciesSite's own
// name, so e.g. every site named "CE" across any Species is treated as one instance of bead
// type "CE". This deliberately reuses SpeciesSiteVectorKeyword rather than inventing a new
// keyword type (open decision in MIGRATION_DESIGN.md, resolved this way for Increment 2).
//
// A deliberate scope cut from GRModule (logged in DECISION_LOG.md): this module uses a simple
// double loop only (no cell-list acceleration) since bead counts are expected to be far smaller
// than atom counts after coarse-graining.
//
// Multi-Configuration summing (several target Configurations combined into one result) has no
// MuSSIC analog at all - MuSSIC always processes a single trajectory - but is supported anyway for
// parity with Dissolve's own GRModule, mirroring its exact combination convention
// (GRModule::sumUnweightedGR()/effectiveDensity(): each Configuration's already-normalised g(r) is
// density-weighted-averaged together, not raw histogram counts pooled - see
// docs/ai-context/DECISION_LOG.md multi-config entry). "Configuration" accepts one or more names
// (ConfigurationVectorKeyword), so existing single-Configuration input files are unaffected.
class CGGRModule : public Module
{
    public:
    CGGRModule();
    ~CGGRModule() override = default;

    /*
     * Definition
     */
    private:
    // Target configurations
    std::vector<Configuration *> targetConfigurations_;
    // Bead site definitions (one SpeciesSite per bead instance; grouped into bead types by name)
    std::vector<const SpeciesSite *> beadSites_;
    // Bin width (spacing in r) to use
    double binWidth_{0.025};
    // Maximum r to calculate g(r) out to, unless left unset (then half-cell range is used)
    std::optional<double> requestedRange_;
    // Bead type definitions (composition, scattering length, radius, form factor) - optional
    // input-file-driven alternative to constructing BeadType objects programmatically (see
    // keywords/beadTypeVector.h for the exact syntax and its documented scope cuts relative to the
    // full programmatic API). CGSQModule/CGNeutronSQModule access these via beadTypes(), rather
    // than each needing their own copy or keyword.
    std::vector<std::shared_ptr<BeadType>> beadTypes_;
    // The BeadType keyword instance itself (owned by keywords_, not this pointer) - kept so other
    // modules (CGNeutronSQModule's isotope-sample keywords) can resolve the same bead-local atom
    // type objects/raw scattering lengths this keyword cached, via atomType()/atomTypeScatteringLength()
    BeadTypeVectorKeyword *beadTypeKeyword_{nullptr};
    // Combined effective bead number density over all target Configurations (density-weighted
    // harmonic-mean combination, mirroring GRModule::effectiveDensity() exactly but for BEAD density
    // rather than atomic density) - computed/cached by process(), consumed by CGSQModule for the
    // g(r)->S(Q) Fourier transform normalisation
    std::optional<double> effectiveDensity_;

    public:
    // Return target configurations
    const std::vector<Configuration *> &targetConfigurations() const;
    // Return combined effective bead number density over all target Configurations (see
    // effectiveDensity_ above) - empty until process() has run at least once
    std::optional<double> effectiveDensity() const;
    // Return bead type definitions (empty if not defined via the BeadTypes keyword)
    const std::vector<std::shared_ptr<BeadType>> &beadTypes() const;
    // Return the bead-local atom type object for the given label, if the BeadType keyword defined
    // any bead type using it
    std::shared_ptr<AtomType> atomType(std::string_view label) const;
    // Return the raw (fm, pre-x0.1-conversion) scattering length recorded for the given label, if any
    std::optional<double> atomTypeScatteringLength(std::string_view label) const;

    /*
     * Radius Derivation (Slice 6 - see BeadType's "Radius Derivation" section for context)
     *
     * Accumulation happens incrementally, once per frame processed, alongside the normal g(r)
     * binning, and the radius is automatically re-finalised every frame too (see process()) - so
     * radius()/formFactorAt() always reflect the best estimate available so far, converging
     * monotonically towards the same answer MuSSIC's own single-pass-then-finalise approach would
     * give after the same frames. Targets can be registered two ways: explicitly via
     * setRmsdRadiusTargets()/setBondedRadiusTargets() (the fully-programmatic path used by this
     * port's own tests), or automatically for any BeadType defined via the BeadType keyword with
     * radius RMSD/Bonded (see keywords/beadTypeVector.h) - process() auto-wires the latter once,
     * on first call, merging into the same maps.
     */
    private:
    // Bead types (by name) to accumulate RMSD-derived radius samples into, if set
    std::map<std::string, std::shared_ptr<BeadType>> rmsdRadiusTargets_;
    // Bead types (by name) to accumulate bonded-average-derived radius samples into, if set
    std::map<std::string, std::shared_ptr<BeadType>> bondedRadiusTargets_;
    // Whether beadTypes_ has already been scanned for RMSD/Bonded radius-mode entries and merged
    // into the maps above (see process()) - only needs doing once, since beadTypes_ doesn't change
    // after keyword parsing
    bool radiusTargetsAutoWired_{false};

    public:
    // Set bead types that should accumulate RMSD-derived radius samples each frame processed
    void setRmsdRadiusTargets(std::map<std::string, std::shared_ptr<BeadType>> targets);
    // Set bead types that should accumulate bonded-average-derived radius samples each frame
    // processed
    void setBondedRadiusTargets(std::map<std::string, std::shared_ptr<BeadType>> targets);

    /*
     * Processing
     */
    private:
    // Run main processing
    Module::ExecutionResult process(ModuleContext &moduleContext) override;
};
