// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "modules/cgNeutronSQ/cgNeutronSQ.h"
#include "keywords/double.h"
#include "keywords/module.h"
#include "keywords/stdString.h"
#include "modules/cgSQ/cgSQ.h"

CGNeutronSQModule::CGNeutronSQModule() : Module(ModuleTypes::CGNeutronSQ)
{
    keywords_.addTarget<ModuleKeyword<const CGSQModule>>(
        "SourceCGSQ", "Source unweighted bead-bead S(Q) to apply neutron weights to", sourceCGSQ_, ModuleTypes::CGSQ);

    keywords_.setOrganisation("Options", "Isotope Mixing");
    keywords_.add<StringKeyword>(
        "IsotopeSampleName",
        "Name/label for a keyword-driven isotope sample (self-term mixing + exchangeable pooling, "
        "Slice 8) - leave unset for no isotope mixing. See keywords/isotopeFractionVector.h.",
        isotopeSampleName_);
    keywords_.add<DoubleKeyword>("AlternateScatteringLength",
                                 "Alternate (isotope-substituted) scattering length (fm) for the isotope "
                                 "sample named by IsotopeSampleName - MuSSIC's single, system-wide bc(ntypes+1)",
                                 isotopeAlternateScatteringLength_);
    keywords_.add<IsotopeFractionVectorKeyword>(
        "IsotopeFraction",
        "Declare an AtomType label's (natural, isotope) population fraction for the isotope sample named "
        "by IsotopeSampleName (labels not declared are treated as fully natural)",
        isotopeFractions_);
}

// Return source CGSQ module
const CGSQModule *CGNeutronSQModule::sourceCGSQ() const { return sourceCGSQ_; }

// Set bead-type weights to use for weighting
void CGNeutronSQModule::setBeadWeights(BeadWeights weights) { beadWeights_ = std::move(weights); }
