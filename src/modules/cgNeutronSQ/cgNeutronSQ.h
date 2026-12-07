// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "classes/beadPartialSet.h"
#include "classes/beadWeights.h"
#include "keywords/isotopeFractionVector.h"
#include "module/module.h"
#include <string>
#include <vector>

// Forward Declarations
class CGSQModule;

// CGNeutronSQ Module
//
// Applies neutron scattering weights to a source CGSQModule's unweighted bead-bead S(Q),
// producing the weighted total F_CG(Q) - the headline validation target for the whole
// AI-assisted MUSIC->Dissolve coarse-grained port (docs/ai-context/MIGRATION_DESIGN.md
// Increment 4). Analogous to NeutronSQModule, but:
//
// - Uses BeadWeights (bead-pair cross term, c_i*c_j*b_i*b_j*(2-delta_ij)) instead of
//   NeutronWeights, plus an extra per-bead-type "self/single-bead scattering" term
//   (BeadType::selfScatteringWeight()) that atomistic NeutronSQ has no equivalent of - it
//   accounts for scattering between the real atoms notionally inside a single bead, which
//   isn't captured by any bead-bead pair partial. See docs/ai-context/DECISION_LOG.md Slice 4
//   entry for the full derivation, verified directly against MuSSIC's neutronsq_cg.F source.
// - Applies each bead type's Q-dependent form factor (BeadType::formFactorAt()) to every
//   term - this is where UniformSphere (added in Slice 3) and Gaussian actually get used;
//   CGSQModule deliberately does not apply any form factor, since MuSSIC itself only applies
//   it here, at the weighted stage.
//
// Bead type definitions (composition, scattering lengths, radius, form factor) can be set either
// programmatically via setBeadWeights() (the fully-manual path, still available and used by this
// port's earlier tests), or automatically: if no BeadWeights have been configured when process()
// first runs, BeadWeights are auto-built from the source CGGRModule's BeadType keyword definitions
// and the actual simulated bead-type populations (mirroring how Dissolve's own NeutronWeights
// derives concentrations from real AtomType populations, not separate user input - see
// docs/ai-context/DECISION_LOG.md keyword-wiring entry).
//
// Isotope-mixing self-term/pooling (Slice 8) can also be requested entirely via keyword
// (IsotopeSampleName/AlternateScatteringLength/IsotopeFraction below) - process() applies it
// automatically once, the same way BeadWeights itself is auto-built. The INTRAMOLECULAR cross-term
// mixing (Slice 9, BeadWeights::applyIntramolecularIsotopeSample()) remains programmatic-only - an
// explicitly documented, deferred gap, not an oversight.
class CGNeutronSQModule : public Module
{
    public:
    CGNeutronSQModule();
    ~CGNeutronSQModule() override = default;

    /*
     * Definition
     */
    private:
    // Source module for unweighted bead-bead S(Q)
    const CGSQModule *sourceCGSQ_{nullptr};
    // Bead-type weights (composition, scattering lengths, concentrations) - set programmatically via
    // setBeadWeights(), or auto-built by process() from the source CGGRModule's keyword-defined bead
    // types and the actual simulated populations (see class comment)
    BeadWeights beadWeights_;
    // Isotope sample name (keyword-driven isotope mixing, see class comment) - empty means "no
    // isotope mixing requested via keyword" (the programmatic BeadWeights::applyIsotopeSample() path
    // remains independently available regardless of this)
    std::string isotopeSampleName_;
    // Alternate (isotope-substituted) scattering length for the keyword-driven isotope sample -
    // MuSSIC's single, system-wide bc(ntypes+1), see classes/isotopeSample.h
    double isotopeAlternateScatteringLength_{0.0};
    // Per-AtomType-label (natural, isotope, exchangeable) declarations for the keyword-driven
    // isotope sample
    std::vector<IsotopeFractionEntry> isotopeFractions_;
    // Whether the keyword-driven isotope sample (if any) has already been applied - only needs
    // doing once, since isotopeSampleName_/isotopeAlternateScatteringLength_/isotopeFractions_ don't
    // change after keyword parsing
    bool isotopeSampleApplied_{false};

    public:
    // Return source CGSQ module
    const CGSQModule *sourceCGSQ() const;
    // Set bead-type weights to use for weighting (must be called before first processing)
    void setBeadWeights(BeadWeights weights);

    /*
     * Functions
     */
    public:
    // Calculate weighted bead-bead S(Q) (and the weighted total F_CG(Q)) from unweighted S(Q)
    static bool calculateWeightedSQ(const BeadPartialSet &unweightedsq, BeadPartialSet &weightedsq,
                                    const BeadWeights &beadWeights);

    /*
     * Processing
     */
    private:
    // Run main processing
    Module::ExecutionResult process(ModuleContext &moduleContext) override;

    public:
    // Set target data
    void setTargets(const std::vector<std::unique_ptr<Configuration>> &configurations,
                    const std::map<ModuleTypes::ModuleType, std::vector<const Module *>> &moduleMap) override;
};
