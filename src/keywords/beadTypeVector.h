// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "classes/beadType.h"
#include "keywords/base.h"
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

// Keyword managing a vector of BeadTypes, defined directly in an input file (Slice "keyword
// wiring" - see docs/ai-context/DECISION_LOG.md). Each keyword line defines one bead type:
//
//   BeadType  '<name>'  <radius|Unbonded|RMSD|Bonded>  <None|Gaussian|UniformSphere>  (<AtomLabel> <ScatteringLength,fm> <Count>)...
//
// e.g. BeadType  'BA'  2.0   Gaussian  AT1  5.0  3
//      BeadType  'BB'  RMSD  None      AT1  5.0  2  AT2  3.0  4
//
// "RMSD"/"Bonded" request the two trajectory-derived radius modes (Slice 6): CGGRModule detects
// any bead type requesting them (BeadType::radiusMode()) and automatically registers it into its
// own rmsdRadiusTargets_/bondedRadiusTargets_ accumulators, re-finalising the radius every frame -
// no separate CGGRModule::setRmsdRadiusTargets()/setBondedRadiusTargets() call needed when driven
// by this keyword (those methods remain available for the fully-programmatic path too).
//
// Isotope-mixing self-term/pooling (Slice 8) can now be wired up too (see CGNeutronSQModule's own
// IsotopeSampleName/AlternateScatteringLength/IsotopeFraction keywords), using
// atomTypeScatteringLength() below to resolve the SAME atom-label objects/raw lengths this keyword
// already cached. The INTRAMOLECULAR cross-term mixing (Slice 9,
// BeadWeights::applyIntramolecularIsotopeSample()) remains programmatic-only - an explicitly
// documented, deferred gap, not an oversight (see docs/ai-context/DECISION_LOG.md).
//
// "Gaussian" here deliberately maps to Functions1D::Form::GaussianBeadFormFactor (MuSSIC's bead
// form factor, added in Slice 3/6), NOT Dissolve's own pre-existing Functions1D::Form::Gaussian
// (a different parameter convention, used for broadening) - seeing the ambiguity, this keyword
// does its own small name mapping rather than reusing Functions1D::forms()'s EnumOptions directly.
//
// Atom labels are bead-local bookkeeping only (NOT Dissolve CoreData AtomTypes - MuSSIC's own
// "atom types" are abstract scattering-length labels, not physical species tied to an element/
// isotope); the same label reused across multiple BeadType lines within this keyword resolves to
// the same underlying object (required for correct isotope-mixing component identity later) and
// must be declared with a consistent scattering length every time it appears.
class BeadTypeVectorKeyword : public KeywordBase
{
    public:
    explicit BeadTypeVectorKeyword(std::vector<std::shared_ptr<BeadType>> &data);
    ~BeadTypeVectorKeyword() override = default;

    /*
     * Data
     */
    private:
    // Reference to data vector
    std::vector<std::shared_ptr<BeadType>> &data_;
    // Cache of bead-local atom-type placeholder objects, keyed by label, shared across every bead
    // type definition parsed by this keyword instance
    std::map<std::string, std::shared_ptr<AtomType>, std::less<>> atomTypeCache_;
    // Raw (fm) scattering length recorded for each cached label, to detect inconsistent
    // re-declaration and to recover the original value for serialise() (internal storage applies
    // the x0.1 fm->Dissolve-internal-units conversion, see BeadType header)
    std::map<std::string, double, std::less<>> scatteringLengthCache_;

    public:
    // Return reference to data vector
    std::vector<std::shared_ptr<BeadType>> &data();
    const std::vector<std::shared_ptr<BeadType>> &data() const;
    // Return the bead-local atom type object for the given label, if any bead type defined via this
    // keyword uses it (for other keywords, e.g. CGNeutronSQModule's isotope-sample ones, that need
    // to reference the SAME object identity rather than creating their own)
    std::shared_ptr<AtomType> atomTypeByLabel(std::string_view label) const;
    // Return the raw (fm, pre-x0.1-conversion) scattering length recorded for the given label, if any
    std::optional<double> atomTypeScatteringLength(std::string_view label) const;

    /*
     * Construction
     */
    private:
    // Build one BeadType from its defining fields (shared by the line-based and TOML
    // deserialisation paths); returns nullptr and sets errorMessage on failure
    std::shared_ptr<BeadType> buildBeadType(std::string_view name, std::string_view radiusToken,
                                            std::string_view formFactorToken,
                                            const std::vector<std::tuple<std::string, double, int>> &components,
                                            std::string &errorMessage);

    /*
     * Arguments
     */
    public:
    // Return minimum number of arguments accepted
    int minArguments() const override;
    // Return maximum number of arguments accepted
    std::optional<int> maxArguments() const override;
    // Deserialise from supplied LineParser, starting at given argument offset
    bool deserialise(LineParser &parser, int startArg, const CoreData &coreData) override;
    // Serialise data to specified LineParser
    bool serialise(LineParser &parser, std::string_view keywordName, std::string_view prefix) const override;

    public:
    // Express as a serialisable value
    SerialisedValue serialise() const override;
    // Read values from a serialisable value
    void deserialise(const SerialisedValue &node, const CoreData &coreData) override;
    // Has not changed from initial value
    bool isDefault() const override;
};
