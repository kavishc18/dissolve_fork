// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "classes/atomType.h"
#include "math/function1D.h"
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

// Forward Declarations
class IsotopeSample;

// BeadType Definition
//
// Represents a coarse-grained "bead" pseudo-particle: a scattering centre that stands in for a
// group of real atoms (c.f. MuSSIC's bead model, docs/ai-context/MUSIC_NOTES.md section 1 "CG
// physics"). Unlike an AtomType, a BeadType has no single chemical element - its effective
// scattering length is the isotope-aware sum of its constituent AtomTypes' scattering lengths,
// and its physical extent is represented by an explicit radius + form factor rather than being a
// point scatterer (see docs/ai-context/GAP_ANALYSIS.md, "the core tension").
class BeadType
{
    public:
    explicit BeadType(std::string_view name = "");
    ~BeadType() = default;

    /*
     * Character
     */
    private:
    // Name of this bead type
    std::string name_;

    public:
    // Set name
    void setName(std::string_view name);
    // Return name
    std::string_view name() const;

    /*
     * Composition
     */
    public:
    // Constituent atom type entry: an AtomType and how many such atoms make up one bead
    struct AtomTypeCount
    {
        std::shared_ptr<AtomType> atomType;
        int count{1};
    };

    private:
    // Constituent atom types and their counts within one bead
    std::vector<AtomTypeCount> components_;

    public:
    // Add a constituent atom type and its count within the bead
    void addComponent(std::shared_ptr<AtomType> atomType, int count);
    // Return constituent atom types and counts
    const std::vector<AtomTypeCount> &components() const;

    /*
     * Scattering
     */
    private:
    // Effective (isotope-aware) coherent scattering length of the bead, fm:
    // b = sum_i(count_i * b_i), mirroring MuSSIC's n_s(r) = sum_i[N_i^s b_i]
    // (docs/ai-context/MUSIC_NOTES.md section 1), without the density-profile/form-factor part.
    double effectiveScatteringLength_{0.0};

    public:
    // Calculate, store, and return the effective scattering length from constituent atom types,
    // using the supplied per-atom-type bound coherent scattering length lookup (fm)
    double calculateEffectiveScatteringLength(const std::function<double(const std::shared_ptr<AtomType> &)> &boundCoherentFn);
    // Directly set the effective scattering length (fm), bypassing calculation (e.g. when
    // restoring from a restart file)
    void setEffectiveScatteringLength(double b);
    // Return the current effective scattering length (fm)
    double effectiveScatteringLength() const;
    // Compute (but do not store) the effective scattering length for an arbitrary per-atom-type
    // lookup, without touching effectiveScatteringLength_. Exists so isotope-mixing calculations
    // (see IsotopeSample/BeadWeights::applyIsotopeSample, Slice 8) can evaluate the bead's effective
    // length under several different per-sample scattering-length "flavours" (MuSSIC's temp/temp1/
    // temp2, neutronsq_cg.F:165-192) without permanently overwriting the bead's own baseline value.
    double effectiveScatteringLengthFor(const std::function<double(const std::shared_ptr<AtomType> &)> &boundCoherentFn) const;

    private:
    // Self/single-bead scattering weight: effectiveScatteringLength^2 - sum_i(count_i * b_i^2),
    // i.e. the within-bead (same-bead, cross-atom) scattering contribution that isn't captured by
    // any bead-bead pair partial. Mirrors MuSSIC's "weight(i)" before the concentration factor is
    // applied (neutronsq_cg.F, confirmed against source directly - see docs/ai-context/DECISION_LOG.md
    // Slice 4 entry). Note: inputs must be in the same scattering-length convention Dissolve's own
    // NeutronWeights uses internally (raw fm value x0.1), not raw fm - confirmed empirically by
    // reproducing MuSSIC's own self-scattering output column exactly only after applying that
    // factor; the x0.1 conversion is the caller's responsibility (e.g. applied in the lookup
    // function passed to calculateEffectiveScatteringLength/calculateSelfScatteringWeight), not
    // baked into this class, to match where NeutronWeights itself applies it.
    double selfScatteringWeight_{0.0};

    public:
    // Calculate, store, and return the self/single-bead scattering weight from constituent atom
    // types, using the supplied per-atom-type bound coherent scattering length lookup
    double calculateSelfScatteringWeight(const std::function<double(const std::shared_ptr<AtomType> &)> &boundCoherentFn);
    // Directly set the self/single-bead scattering weight, bypassing calculation
    void setSelfScatteringWeight(double w);
    // Return the current self/single-bead scattering weight
    double selfScatteringWeight() const;
    // Compute (but do not store) the self/single-bead scattering weight for an arbitrary
    // per-atom-type lookup, without touching selfScatteringWeight_ - see
    // effectiveScatteringLengthFor() above for why this exists.
    double selfScatteringWeightFor(const std::function<double(const std::shared_ptr<AtomType> &)> &boundCoherentFn) const;
    // Return the bead's single constituent atom type that has a partial (0,1) isotope-mixing
    // fraction in the supplied sample and is not flagged exchangeable, if any - mirrors MuSSIC's
    // mix_flag/mix_int derivation (neutronsq_cg.F:199-222) exactly, including its "last matching
    // component wins" behaviour if more than one component were to qualify (a bead with two
    // different partially-mixed non-exchangeable atom types is not something MuSSIC itself handles
    // correctly either - see docs/ai-context/DECISION_LOG.md Slice 8 entry).
    std::optional<std::shared_ptr<AtomType>> findMixedComponent(const IsotopeSample &sample) const;
    // Return whether any constituent atom type is flagged exchangeable in the supplied sample
    // (MuSSIC's ex_cg(sample,beadtype), initialize_cg.F:317-325 - a simple OR over components)
    bool hasExchangeableComponent(const IsotopeSample &sample) const;
    // Return the bead-level isotope fraction for the supplied sample (MuSSIC's
    // isotope_cg(sample,beadtype), initialize_cg.F:317-331): the isotope fraction of the last
    // constituent component found with a nonzero isotope fraction, or 0.0 if none. Deliberately
    // replicates MuSSIC's own "last matching component wins" behaviour rather than erroring on a
    // bead with more than one isotope-touched component - see findMixedComponent() above.
    double isotopeCg(const IsotopeSample &sample) const;
    // Return total number of constituent atoms in one bead (sum of component counts)
    int totalAtomCount() const;
    // Return the number of constituent atoms of the given atom type in one bead (0 if absent)
    int countOf(const std::shared_ptr<AtomType> &atomType) const;

    /*
     * Physical Size / Form Factor
     */
    private:
    // Bead radius (Angstroms) - user-specified or otherwise derived; not computed by this class
    double radius_{0.0};
    // Form factor functional form applied to this bead type's scattering (Q-dependent damping)
    Functions1D::Form formFactor_{Functions1D::None};

    public:
    // Set bead radius
    void setRadius(double radius);
    // Return bead radius
    double radius() const;
    // Set form factor functional form
    void setFormFactor(Functions1D::Form form);
    // Return form factor functional form
    Functions1D::Form formFactor() const;
    // Evaluate the bead's form factor at the given Q (Angstroms^-1). Returns 1.0 (point-bead) when
    // formFactor() is Functions1D::None - NOT the same as Function1DWrapper's own y() for None,
    // which returns 0 (that convention is for "no broadening contribution", not "no form factor
    // damping"; a point bead must not attenuate scattering at all, i.e. factor 1, matching
    // MuSSIC's no_FF: FF(i,j)=1, bead_size.F).
    double formFactorAt(double q) const;

    /*
     * Radius Derivation
     *
     * MuSSIC supports four ways to determine a bead's radius (bead_size.F, see
     * docs/ai-context/MUSIC_NOTES.md section 1 and docs/ai-context/DECISION_LOG.md Slice 6 entry):
     * (1) a direct user-specified value (setRadius(), already supported since Slice 1);
     * (2) an "unbonded" heuristic (0.2 Angstroms x atoms-per-bead) with no documented physical
     *     justification found anywhere in MuSSIC's own documentation - implemented here for
     *     capability parity, not because it's known to be physically sound;
     * (3) the RMS deviation of constituent atoms from the bead's own centre, averaged over every
     *     bead instance and trajectory frame (MuSSIC's "compare_CG_atomistic" mode,
     *     cg_mapping.F:252-285) - confirmed correctly implemented in MuSSIC's own source, so this
     *     one is validatable against real MuSSIC output;
     * (4) half the average bonded bead-bead distance, for beads that are bonded to another bead
     *     type - MuSSIC's own implementation of this is a confirmed, never-populated-accumulator
     *     bug (docs/ai-context/MUSIC_NOTES.md discrepancy D2), so there is no working MuSSIC
     *     reference output to validate a ported version against; this implements the clearly
     *     intended physics instead of replicating the bug, and that difference is deliberate, not
     *     an oversight (docs/ai-context/DECISION_LOG.md).
     *
     * (3) and (4) require per-frame sample accumulation (they're trajectory statistics, not a
     * fixed composition-derived property like effectiveScatteringLength()), so unlike (1)/(2) they
     * are not single-call computations - something that processes trajectory frames (e.g.
     * CGGRModule) must call accumulateRmsdSample()/accumulateBondSample() once per instance per
     * frame, then finaliseRmsdRadius()/finaliseBondedRadius() once accumulation is complete.
     */
    public:
    // Set radius via MuSSIC's undocumented "unbonded" heuristic (0.2 Angstroms x atom count)
    void setRadiusFromUnbondedHeuristic();

    // How this bead type's radius should be kept up to date automatically by whatever processes
    // the trajectory (CGGRModule) - lets input-file keyword wiring (see keywords/beadTypeVector.h)
    // request RMSD/bonded-average derivation without the caller needing to separately register the
    // bead type in CGGRModule's rmsdRadiusTargets_/bondedRadiusTargets_ maps itself. Fixed/Unbonded
    // radii are resolved immediately and never need auto-updating, so they are not represented here.
    enum class RadiusMode
    {
        Fixed,  /* setRadius()/setRadiusFromUnbondedHeuristic() already called; nothing more to do */
        RMSD,   /* needs CGGRModule to accumulate+finalise via accumulateRmsdSample()/finaliseRmsdRadius() */
        Bonded  /* needs CGGRModule to accumulate+finalise via accumulateBondSample()/finaliseBondedRadius() */
    };

    private:
    // Requested radius-derivation mode - see RadiusMode above
    RadiusMode radiusMode_{RadiusMode::Fixed};

    public:
    // Set requested radius-derivation mode
    void setRadiusMode(RadiusMode mode);
    // Return requested radius-derivation mode
    RadiusMode radiusMode() const;

    private:
    // Running accumulators for RMSD-derived radius
    double rmsdSum_{0.0};
    int rmsdCount_{0};
    // Running accumulators for bonded-average-derived radius
    double bondDistanceSum_{0.0};
    int bondDistanceCount_{0};

    public:
    // Accumulate one RMS-deviation sample (one bead instance, one frame) towards the RMSD-derived
    // radius
    void accumulateRmsdSample(double rms);
    // Set radius_ from the mean of all accumulated RMSD samples so far
    void finaliseRmsdRadius();
    // Return number of RMSD samples accumulated so far
    int rmsdSampleCount() const;
    // Accumulate one bonded bead-bead distance sample towards the bonded-average-derived radius
    void accumulateBondSample(double distance);
    // Set radius_ to half the mean of all accumulated bond-distance samples so far
    void finaliseBondedRadius();
    // Return number of bond-distance samples accumulated so far
    int bondSampleCount() const;
};
