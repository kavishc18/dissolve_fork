// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "keywords/isotopeFractionVector.h"
#include "base/lineParser.h"
#include "base/sysFunc.h"
#include <cmath>

IsotopeFractionVectorKeyword::IsotopeFractionVectorKeyword(std::vector<IsotopeFractionEntry> &data)
    : KeywordBase(typeid(this)), data_(data)
{
}

std::vector<IsotopeFractionEntry> &IsotopeFractionVectorKeyword::data() { return data_; }
const std::vector<IsotopeFractionEntry> &IsotopeFractionVectorKeyword::data() const { return data_; }

int IsotopeFractionVectorKeyword::minArguments() const { return 3; }

std::optional<int> IsotopeFractionVectorKeyword::maxArguments() const { return 4; }

bool IsotopeFractionVectorKeyword::deserialise(LineParser &parser, int startArg, const CoreData &coreData)
{
    IsotopeFractionEntry entry;
    entry.label = parser.argsv(startArg);
    entry.natural = parser.argd(startArg + 1);
    entry.isotope = parser.argd(startArg + 2);

    if (parser.nArgs() - startArg > 3)
    {
        if (!DissolveSys::sameString(parser.argsv(startArg + 3), "Exchangeable"))
            return Messenger::error("IsotopeFraction '{}': unrecognised fourth argument '{}' (expected 'Exchangeable' "
                                    "or nothing).\n",
                                    entry.label, parser.argsv(startArg + 3));
        entry.exchangeable = true;
    }

    if (std::abs(entry.natural + entry.isotope - 1.0) > 1.0e-10)
        return Messenger::error("IsotopeFraction '{}': natural ({}) + isotope ({}) must sum to 1.0.\n", entry.label,
                                entry.natural, entry.isotope);

    data_.push_back(std::move(entry));

    return true;
}

bool IsotopeFractionVectorKeyword::serialise(LineParser &parser, std::string_view keywordName,
                                             std::string_view prefix) const
{
    for (auto &entry : data_)
    {
        std::string line = std::format("{}{}  '{}'  {}  {}", prefix, keywordName, entry.label, entry.natural, entry.isotope);
        if (entry.exchangeable)
            line += "  Exchangeable";
        if (!parser.writeLineF("{}\n", line))
            return false;
    }

    return true;
}

SerialisedValue IsotopeFractionVectorKeyword::serialise() const
{
    return fromVector(data_, [](const auto &entry) -> SerialisedValue {
        return {{"label", entry.label}, {"natural", entry.natural}, {"isotope", entry.isotope},
                {"exchangeable", entry.exchangeable}};
    });
}

void IsotopeFractionVectorKeyword::deserialise(const SerialisedValue &node, const CoreData &coreData)
{
    toVector(node,
            [this](const auto &item)
            {
                IsotopeFractionEntry entry;
                entry.label = toml::find<std::string>(item, "label");
                entry.natural = toml::find<double>(item, "natural");
                entry.isotope = toml::find<double>(item, "isotope");
                entry.exchangeable = toml::find<bool>(item, "exchangeable");
                data_.push_back(std::move(entry));
            });
}

bool IsotopeFractionVectorKeyword::isDefault() const { return data_.empty(); }
