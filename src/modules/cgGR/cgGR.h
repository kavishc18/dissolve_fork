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
class Configuration;
class SpeciesSite;

// CGGR Module
//
// Computes bead-bead radial distribution functions (full/bound/unbound) for coarse-grained
// "bead" pseudo-particles, analogous to GRModule but keyed by bead-type name instead of
// AtomType (see docs/ai-port/GAP_ANALYSIS.md and docs/ai-port/MIGRATION_DESIGN.md Increment 2).
//
// Bead positions are obtained from the existing SpeciesSite/SiteSelector machinery (one
// SpeciesSite per bead instance); bead-type identity is simply the defining SpeciesSite's own
// name, so e.g. every site named "CE" across any Species is treated as one instance of bead
// type "CE". This deliberately reuses SpeciesSiteVectorKeyword rather than inventing a new
// keyword type (open decision in MIGRATION_DESIGN.md, resolved this way for Increment 2).
//
// A deliberate scope cut from GRModule (logged in DECISION_LOG.md): this module uses a simple
// double loop only (no cell-list acceleration) since bead counts are expected to be far smaller
// than atom counts after coarse-graining, and supports a single target Configuration.
class CGGRModule : public Module
{
    public:
    CGGRModule();
    ~CGGRModule() override = default;

    /*
     * Definition
     */
    private:
    // Target configuration
    Configuration *targetConfiguration_{nullptr};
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

    public:
    // Return target configuration
    Configuration *targetConfiguration() const;
    // Return bead type definitions (empty if not defined via the BeadTypes keyword)
    const std::vector<std::shared_ptr<BeadType>> &beadTypes() const;

    /*
     * Radius Derivation (Slice 6 - see BeadType's "Radius Derivation" section for context)
     *
     * Both of these are opt-in, programmatic-only setup steps (same scope cut as BeadWeights -
     * no input-file keyword wiring yet, see docs/ai-port/DECISION_LOG.md). Accumulation happens
     * incrementally, once per frame processed, alongside the normal g(r) binning; the supplied
     * BeadType objects' radius_ is only authoritative once finalised by the caller (e.g. after
     * the last iteration) via BeadType::finaliseRmsdRadius()/finaliseBondedRadius() - reading
     * radius()/formFactorAt() mid-run reflects a still-converging estimate, not a wrong one (the
     * accumulator only ever adds samples, so it converges monotonically towards the same answer
     * MuSSIC's own single-pass-then-finalise approach would give after the same frames).
     */
    private:
    // Bead types (by name) to accumulate RMSD-derived radius samples into, if set
    std::map<std::string, std::shared_ptr<BeadType>> rmsdRadiusTargets_;
    // Bead types (by name) to accumulate bonded-average-derived radius samples into, if set
    std::map<std::string, std::shared_ptr<BeadType>> bondedRadiusTargets_;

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
