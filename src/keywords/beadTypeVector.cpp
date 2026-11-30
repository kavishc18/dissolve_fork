// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "keywords/beadTypeVector.h"
#include "base/lineParser.h"
#include "base/sysFunc.h"
#include "classes/coreData.h"

BeadTypeVectorKeyword::BeadTypeVectorKeyword(std::vector<std::shared_ptr<BeadType>> &data)
    : KeywordBase(typeid(this)), data_(data)
{
}

/*
 * Data
 */

std::vector<std::shared_ptr<BeadType>> &BeadTypeVectorKeyword::data() { return data_; }
const std::vector<std::shared_ptr<BeadType>> &BeadTypeVectorKeyword::data() const { return data_; }

std::shared_ptr<AtomType> BeadTypeVectorKeyword::atomTypeByLabel(std::string_view label) const
{
    auto it = atomTypeCache_.find(label);
    return it == atomTypeCache_.end() ? nullptr : it->second;
}

std::optional<double> BeadTypeVectorKeyword::atomTypeScatteringLength(std::string_view label) const
{
    auto it = scatteringLengthCache_.find(label);
    return it == scatteringLengthCache_.end() ? std::optional<double>() : it->second;
}

/*
 * Construction
 */

namespace
{
// "Gaussian" maps to the bead-specific form factor, not Dissolve's own differently-parameterised
// Functions1D::Form::Gaussian - see class header comment
std::optional<Functions1D::Form> beadFormFactorFromKeyword(std::string_view token)
{
    if (DissolveSys::sameString(token, "None"))
        return Functions1D::Form::None;
    if (DissolveSys::sameString(token, "Gaussian"))
        return Functions1D::Form::GaussianBeadFormFactor;
    if (DissolveSys::sameString(token, "UniformSphere"))
        return Functions1D::Form::UniformSphere;
    return {};
}

std::string_view beadFormFactorToKeyword(Functions1D::Form form)
{
    switch (form)
    {
        case Functions1D::Form::None:
            return "None";
        case Functions1D::Form::GaussianBeadFormFactor:
            return "Gaussian";
        case Functions1D::Form::UniformSphere:
            return "UniformSphere";
        default:
            return "None";
    }
}

// Reconstruct the radius token that would reproduce this bead type's current state: "RMSD"/
// "Bonded" for those modes (the numeric radius() is just a still-converging/placeholder value for
// them, not what a re-read of this line should request), otherwise the plain numeric value. Note:
// the literal "Unbonded" heuristic cannot be distinguished from a plain number after construction
// (BeadType doesn't track that it originated that way, only RMSD/Bonded get a RadiusMode) - so a
// bead defined with "Unbonded" round-trips as its resolved number instead, which is harmless since
// recomputing from the same composition gives the identical value either way.
std::string radiusToken(const BeadType &beadType)
{
    switch (beadType.radiusMode())
    {
        case BeadType::RadiusMode::RMSD:
            return "RMSD";
        case BeadType::RadiusMode::Bonded:
            return "Bonded";
        default:
            return std::format("{}", beadType.radius());
    }
}
} // namespace

std::shared_ptr<BeadType> BeadTypeVectorKeyword::buildBeadType(
    std::string_view name, std::string_view radiusToken, std::string_view formFactorToken,
    const std::vector<std::tuple<std::string, double, int>> &components, std::string &errorMessage)
{
    auto beadType = std::make_shared<BeadType>(name);

    // Radius - a direct numeric value, the "Unbonded" heuristic (0.2 Angstroms x atom count,
    // resolvable immediately since it only depends on composition - see BeadType's "Radius
    // Derivation" section), or "RMSD"/"Bonded" to request per-frame trajectory-derived radius
    // (CGGRModule auto-registers any bead type requesting these modes into its own
    // rmsdRadiusTargets_/bondedRadiusTargets_ maps and keeps the radius up to date every frame - see
    // CGGRModule::process()).
    if (DissolveSys::sameString(radiusToken, "Unbonded"))
        beadType->setRadiusFromUnbondedHeuristic();
    else if (DissolveSys::sameString(radiusToken, "RMSD"))
        beadType->setRadiusMode(BeadType::RadiusMode::RMSD);
    else if (DissolveSys::sameString(radiusToken, "Bonded"))
        beadType->setRadiusMode(BeadType::RadiusMode::Bonded);
    else
    {
        try
        {
            beadType->setRadius(std::stod(std::string(radiusToken)));
        }
        catch (...)
        {
            errorMessage = std::format("BeadType '{}': '{}' is not a valid radius (expected a number, or one of the "
                                       "literals 'Unbonded', 'RMSD', 'Bonded').\n",
                                       name, radiusToken);
            return nullptr;
        }
    }

    // Form factor
    auto formFactor = beadFormFactorFromKeyword(formFactorToken);
    if (!formFactor)
    {
        errorMessage = std::format("BeadType '{}': '{}' is not a recognised bead form factor (expected "
                                   "None, Gaussian, or UniformSphere).\n",
                                   name, formFactorToken);
        return nullptr;
    }
    beadType->setFormFactor(*formFactor);

    // Components - resolve (or create) each atom label against this keyword's own cache, so the
    // same label reused across multiple BeadType lines shares one object identity
    std::map<AtomType *, double> rawScatteringLengths;
    for (auto &[label, scatteringLength, count] : components)
    {
        auto cacheIt = atomTypeCache_.find(label);
        std::shared_ptr<AtomType> atomType;
        if (cacheIt == atomTypeCache_.end())
        {
            atomType = std::make_shared<AtomType>();
            atomType->setName(label);
            atomTypeCache_.emplace(label, atomType);
            scatteringLengthCache_.emplace(label, scatteringLength);
        }
        else
        {
            atomType = cacheIt->second;
            if (std::abs(scatteringLengthCache_[label] - scatteringLength) > 1.0e-10)
            {
                errorMessage = std::format("BeadType '{}': atom label '{}' was previously declared with scattering "
                                           "length {} fm, but is now given as {} fm - must be consistent.\n",
                                           name, label, scatteringLengthCache_[label], scatteringLength);
                return nullptr;
            }
        }

        beadType->addComponent(atomType, count);
        // Dissolve-internal scattering-length convention is raw fm x 0.1, matching NeutronWeights'
        // own convention - see BeadType header comment on calculateSelfScatteringWeight()
        rawScatteringLengths[atomType.get()] = scatteringLength * 0.1;
    }

    auto lookup = [&](const std::shared_ptr<AtomType> &atomType) { return rawScatteringLengths.at(atomType.get()); };
    beadType->calculateEffectiveScatteringLength(lookup);
    beadType->calculateSelfScatteringWeight(lookup);

    return beadType;
}

/*
 * Arguments
 */

int BeadTypeVectorKeyword::minArguments() const { return 6; }

std::optional<int> BeadTypeVectorKeyword::maxArguments() const { return std::nullopt; }

bool BeadTypeVectorKeyword::deserialise(LineParser &parser, int startArg, const CoreData &coreData)
{
    auto name = std::string(parser.argsv(startArg));
    auto radiusToken = parser.argsv(startArg + 1);
    auto formFactorToken = parser.argsv(startArg + 2);

    auto nComponentArgs = parser.nArgs() - startArg - 3;
    if (nComponentArgs % 3 != 0)
        return Messenger::error("BeadType '{}': component list must be given as (AtomLabel ScatteringLength Count) "
                                "triples.\n",
                                name);

    std::vector<std::tuple<std::string, double, int>> components;
    for (auto n = startArg + 3; n < parser.nArgs(); n += 3)
        components.emplace_back(std::string(parser.argsv(n)), parser.argd(n + 1), parser.argi(n + 2));

    std::string errorMessage;
    auto beadType = buildBeadType(name, radiusToken, formFactorToken, components, errorMessage);
    if (!beadType)
        return Messenger::error("{}", errorMessage);

    data_.push_back(std::move(beadType));

    return true;
}

bool BeadTypeVectorKeyword::serialise(LineParser &parser, std::string_view keywordName, std::string_view prefix) const
{
    for (auto &beadType : data_)
    {
        std::string line = std::format("{}{}  '{}'  {}  {}", prefix, keywordName, beadType->name(),
                                       radiusToken(*beadType), beadFormFactorToKeyword(beadType->formFactor()));
        for (auto &component : beadType->components())
        {
            auto it = scatteringLengthCache_.find(std::string(component.atomType->name()));
            auto rawLength = it != scatteringLengthCache_.end() ? it->second : 0.0;
            line += std::format("  '{}'  {}  {}", component.atomType->name(), rawLength, component.count);
        }
        if (!parser.writeLineF("{}\n", line))
            return false;
    }

    return true;
}

SerialisedValue BeadTypeVectorKeyword::serialise() const
{
    return fromVector(data_,
                      [this](const auto &beadType) -> SerialisedValue
                      {
                          std::vector<SerialisedValue> components;
                          for (auto &component : beadType->components())
                          {
                              auto it = scatteringLengthCache_.find(std::string(component.atomType->name()));
                              auto rawLength = it != scatteringLengthCache_.end() ? it->second : 0.0;
                              components.push_back({{"label", std::string(component.atomType->name())},
                                                    {"scatteringLength", rawLength},
                                                    {"count", component.count}});
                          }
                          return {{"name", std::string(beadType->name())},
                                  {"radius", radiusToken(*beadType)},
                                  {"formFactor", std::string(beadFormFactorToKeyword(beadType->formFactor()))},
                                  {"components", components}};
                      });
}

void BeadTypeVectorKeyword::deserialise(const SerialisedValue &node, const CoreData &coreData)
{
    toVector(node,
            [this](const auto &item)
            {
                auto name = toml::find<std::string>(item, "name");
                auto radius = toml::find<std::string>(item, "radius");
                auto formFactor = toml::find<std::string>(item, "formFactor");

                std::vector<std::tuple<std::string, double, int>> components;
                for (auto &componentNode : toml::find<std::vector<toml::value>>(item, "components"))
                    components.emplace_back(toml::find<std::string>(componentNode, "label"),
                                            toml::find<double>(componentNode, "scatteringLength"),
                                            toml::find<int>(componentNode, "count"));

                std::string errorMessage;
                auto beadType = buildBeadType(name, radius, formFactor, components, errorMessage);
                if (!beadType)
                    throw toml::type_error(errorMessage, item.location());

                data_.push_back(std::move(beadType));
            });
}

bool BeadTypeVectorKeyword::isDefault() const { return data_.empty(); }
