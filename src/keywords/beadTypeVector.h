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
// wiring" - see docs/ai-port/DECISION_LOG.md). Each keyword line defines one bead type:
//
//   BeadType  '<name>'  <radius|Unbonded>  <None|Gaussian|UniformSphere>  (<AtomLabel> <ScatteringLength,fm> <Count>)...
//
// e.g. BeadType  'BA'  2.0  Gaussian  AT1  5.0  3
//      BeadType  'BB'  2.5  None      AT1  5.0  2  AT2  3.0  4
//
// Deliberately narrower than the full programmatic BeadType/IsotopeSample API this port's test
// suite uses: scope-cut to a direct numeric radius (or the "Unbonded" heuristic, resolvable at
// parse time) - the RMSD-derived and bonded-average-derived radius modes (Slice 6) need per-frame
// trajectory accumulation and so remain programmatic-only (CGGRModule::setRmsdRadiusTargets()/
// setBondedRadiusTargets()), as does isotope-mixing (Slice 8/9, BeadWeights::applyIsotopeSample()/
// applyIntramolecularIsotopeSample()) - both explicitly documented, deferred gaps, not oversights.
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
