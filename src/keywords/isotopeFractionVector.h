// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "keywords/base.h"
#include <string>
#include <vector>

// One AtomType label's (natural, isotope) population-fraction declaration for an isotope sample
// (see CGNeutronSQModule's IsotopeSampleName/AlternateScatteringLength/IsotopeFraction keywords,
// and classes/isotopeSample.h for the physics this feeds into)
struct IsotopeFractionEntry
{
    std::string label;
    double natural{1.0};
    double isotope{0.0};
    bool exchangeable{false};
};

// Keyword managing a vector of IsotopeFractionEntry, one line per AtomType label:
//
//   IsotopeFraction  <AtomLabel>  <natural>  <isotope>  [Exchangeable]
//
// e.g. IsotopeFraction  AT1  0.4  0.6  Exchangeable
//      IsotopeFraction  AT2  1.0  0.0
//
// AtomLabel must match a label used in the source CGGRModule's own BeadType keyword definitions
// (see keywords/beadTypeVector.h) - resolved against the SAME cached object there, not here
// (CGNeutronSQModule does the resolution at process() time, once module linking has happened;
// this keyword only stores the raw (label, natural, isotope, exchangeable) data).
class IsotopeFractionVectorKeyword : public KeywordBase
{
    public:
    explicit IsotopeFractionVectorKeyword(std::vector<IsotopeFractionEntry> &data);
    ~IsotopeFractionVectorKeyword() override = default;

    private:
    // Reference to data vector
    std::vector<IsotopeFractionEntry> &data_;

    public:
    // Return reference to data vector
    std::vector<IsotopeFractionEntry> &data();
    const std::vector<IsotopeFractionEntry> &data() const;

    /*
     * Arguments
     */
    public:
    int minArguments() const override;
    std::optional<int> maxArguments() const override;
    bool deserialise(LineParser &parser, int startArg, const CoreData &coreData) override;
    bool serialise(LineParser &parser, std::string_view keywordName, std::string_view prefix) const override;

    public:
    SerialisedValue serialise() const override;
    void deserialise(const SerialisedValue &node, const CoreData &coreData) override;
    bool isDefault() const override;
};
