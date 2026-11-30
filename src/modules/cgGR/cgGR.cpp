// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "modules/cgGR/cgGR.h"
#include "keywords/beadTypeVector.h"
#include "keywords/configurationVector.h"
#include "keywords/double.h"
#include "keywords/optionalDouble.h"
#include "keywords/speciesSiteVector.h"

CGGRModule::CGGRModule() : Module(ModuleTypes::CGGR)
{
    // Keyword name deliberately kept singular ("Configuration", not "Configurations" as GRModule
    // itself uses) for backward compatibility with every existing single-Configuration input file in
    // this port - ConfigurationVectorKeyword accepts one name just as readily as several, so
    // "Configuration 'Bulk'" continues to parse identically either way.
    keywords_.addTarget<ConfigurationVectorKeyword>(
        "Configuration", "Set target configuration(s) for the module - several can be summed together",
        targetConfigurations_);

    keywords_.setOrganisation("Options", "Bead Sites");
    keywords_.add<SpeciesSiteVectorKeyword>(
        "BeadSites", "Set the site(s) representing coarse-grained bead instances (grouped into bead types by site name)",
        beadSites_);
    beadTypeKeyword_ = dynamic_cast<BeadTypeVectorKeyword *>(keywords_.add<BeadTypeVectorKeyword>(
        "BeadType",
        "Define a coarse-grained bead type's composition, scattering length, radius, and form factor "
        "(input-file alternative to constructing BeadType objects programmatically - see keywords/beadTypeVector.h "
        "for syntax and scope cuts)",
        beadTypes_));

    keywords_.setOrganisation("Options", "Range");
    keywords_.add<DoubleKeyword>("BinWidth", "Bin width (spacing in r) to use", binWidth_, 1.0e-3);
    keywords_.add<OptionalDoubleKeyword>("Range", "Maximum r to calculate g(r) out to", requestedRange_, 0.0, std::nullopt, 1.0,
                                         "Use Half Cell Range");
}

// Return target configurations
const std::vector<Configuration *> &CGGRModule::targetConfigurations() const { return targetConfigurations_; }

// Return combined effective bead number density over all target Configurations
std::optional<double> CGGRModule::effectiveDensity() const { return effectiveDensity_; }

// Return bead type definitions (empty if not defined via the BeadTypes keyword)
const std::vector<std::shared_ptr<BeadType>> &CGGRModule::beadTypes() const { return beadTypes_; }

// Return the bead-local atom type object for the given label, if the BeadType keyword defined any
// bead type using it
std::shared_ptr<AtomType> CGGRModule::atomType(std::string_view label) const
{
    return beadTypeKeyword_ ? beadTypeKeyword_->atomTypeByLabel(label) : nullptr;
}

// Return the raw (fm, pre-x0.1-conversion) scattering length recorded for the given label, if any
std::optional<double> CGGRModule::atomTypeScatteringLength(std::string_view label) const
{
    return beadTypeKeyword_ ? beadTypeKeyword_->atomTypeScatteringLength(label) : std::optional<double>();
}

// Set bead types that should accumulate RMSD-derived radius samples each frame processed
void CGGRModule::setRmsdRadiusTargets(std::map<std::string, std::shared_ptr<BeadType>> targets)
{
    rmsdRadiusTargets_ = std::move(targets);
}

// Set bead types that should accumulate bonded-average-derived radius samples each frame processed
void CGGRModule::setBondedRadiusTargets(std::map<std::string, std::shared_ptr<BeadType>> targets)
{
    bondedRadiusTargets_ = std::move(targets);
}
