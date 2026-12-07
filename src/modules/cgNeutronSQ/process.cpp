// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/configuration.h"
#include "classes/isotopeSample.h"
#include "main/dissolve.h"
#include "module/context.h"
#include "modules/cgGR/cgGR.h"
#include "modules/cgNeutronSQ/cgNeutronSQ.h"
#include "modules/cgSQ/cgSQ.h"
#include <algorithm>

// Set target data
void CGNeutronSQModule::setTargets(const std::vector<std::unique_ptr<Configuration>> &configurations,
                                   const std::map<ModuleTypes::ModuleType, std::vector<const Module *>> &moduleMap)
{
    auto it = moduleMap.find(ModuleTypes::CGSQ);
    if (it != moduleMap.end())
        sourceCGSQ_ = dynamic_cast<const CGSQModule *>(it->second.front());
}

// Run main processing
Module::ExecutionResult CGNeutronSQModule::process(ModuleContext &moduleContext)
{
    if (!sourceCGSQ_)
    {
        Messenger::error("CGNeutronSQ: A source CGSQ module must be provided.\n");
        return ExecutionResult::Failed;
    }

    Messenger::print("CGNeutronSQ: Source unweighted bead-bead S(Q) will be taken from module '{}'.\n", sourceCGSQ_->name());

    auto &processingData = moduleContext.dissolve().processingModuleData();

    if (!processingData.contains("UnweightedSQ", sourceCGSQ_->name()))
    {
        Messenger::error("CGNeutronSQ: Couldn't locate source unweighted bead-bead S(Q) from module '{}'.\n",
                         sourceCGSQ_->name());
        return ExecutionResult::Failed;
    }
    const auto &unweightedsq = processingData.value<BeadPartialSet>("UnweightedSQ", sourceCGSQ_->name());

    // Resolve the source CGGRModule and its accumulated bead-bead g(r), needed both for auto-building
    // BeadWeights below and for the keyword-driven isotope sample further down
    const auto *sourceCGGR = sourceCGSQ_->sourceCGGR();
    if (!sourceCGGR || sourceCGGR->targetConfigurations().empty())
    {
        Messenger::error(
            "CGNeutronSQ: The source CGSQ module has no source CGGR module (with a target Configuration).\n");
        return ExecutionResult::Failed;
    }
    // "OriginalGR" (no Configuration-name prefix) is CGGRModule's combined result over all of its
    // target Configurations - see cgGR.h class comment on multi-Configuration summing.
    if (!processingData.contains("OriginalGR", sourceCGGR->name()))
    {
        Messenger::error("CGNeutronSQ: Couldn't locate source CGGR bead-bead g(r).\n");
        return ExecutionResult::Failed;
    }
    const auto &originalGR = processingData.value<BeadPartialSet>("OriginalGR", sourceCGGR->name());

    // If no BeadWeights have been configured programmatically, build them automatically from the
    // source CGGRModule's input-file-defined bead types (BeadType keyword) and the actual simulated
    // bead-type populations - mirrors how Dissolve's own NeutronWeights derives concentrations from
    // real AtomType populations rather than requiring them as separate user input (see
    // docs/ai-context/DECISION_LOG.md keyword-wiring entry).
    if (beadWeights_.nBeadTypes() == 0)
    {
        auto totalPopulation = originalGR.totalBeadPopulation();
        if (totalPopulation <= 0)
        {
            Messenger::error(
                "CGNeutronSQ: No bead weights set, and the source CGGR data has no bead population to derive "
                "concentrations from.\n");
            return ExecutionResult::Failed;
        }

        for (auto n = 0; n < unweightedsq.nBeadTypes(); ++n)
        {
            const auto &beadTypeName = unweightedsq.beadTypeNames()[n];
            auto it = std::find_if(sourceCGGR->beadTypes().begin(), sourceCGGR->beadTypes().end(),
                                   [&](const auto &bt) { return bt->name() == beadTypeName; });
            if (it == sourceCGGR->beadTypes().end())
            {
                Messenger::error(
                    "CGNeutronSQ: No bead weights set, and no BeadType definition found for bead type '{}' (set via "
                    "CGGR's BeadType keyword, or call setBeadWeights() programmatically).\n",
                    beadTypeName);
                return ExecutionResult::Failed;
            }
            // Look up this bead type's population BY NAME (not index n) - CGGR's own bead-type
            // ordering need not match CGSQ's in general, even though it usually will
            auto populationIndex = originalGR.indexOf(beadTypeName);
            if (!populationIndex)
            {
                Messenger::error("CGNeutronSQ: No bead weights set, and bead type '{}' was not found in the source "
                                 "CGGR data.\n",
                                 beadTypeName);
                return ExecutionResult::Failed;
            }
            beadWeights_.addBeadType(*it, double(originalGR.beadTypePopulations()[*populationIndex]) / totalPopulation);
        }
    }

    beadWeights_.calculateWeights();

    // Apply the keyword-driven isotope sample (self-term mixing + exchangeable pooling, Slice 8), if
    // one was requested via IsotopeSampleName - only needs doing once, since the sample definition
    // doesn't change after keyword parsing. The INTRAMOLECULAR cross-term mixing (Slice 9) is not
    // applied here - a documented, deferred gap for the keyword-driven path (see cgNeutronSQ.h).
    if (!isotopeSampleApplied_ && !isotopeSampleName_.empty())
    {
        IsotopeSample sample;
        sample.setName(isotopeSampleName_);
        sample.setAlternateScatteringLength(isotopeAlternateScatteringLength_ * 0.1);

        for (auto &entry : isotopeFractions_)
        {
            auto atomType = sourceCGGR->atomType(entry.label);
            if (!atomType)
            {
                Messenger::error("CGNeutronSQ: IsotopeFraction refers to atom label '{}', but no BeadType "
                                 "definition on the source CGGR module uses it.\n",
                                 entry.label);
                return ExecutionResult::Failed;
            }
            sample.setFraction(atomType, entry.natural, entry.isotope);
            if (entry.exchangeable)
                sample.setExchangeable(atomType, true);
        }

        std::vector<int> beadTypePopulations(beadWeights_.nBeadTypes());
        for (auto i = 0; i < beadWeights_.nBeadTypes(); ++i)
        {
            auto populationIndex = originalGR.indexOf(beadWeights_.beadType(i)->name());
            if (!populationIndex)
            {
                Messenger::error("CGNeutronSQ: Bead type '{}' was not found in the source CGGR data while applying "
                                 "the isotope sample.\n",
                                 beadWeights_.beadType(i)->name());
                return ExecutionResult::Failed;
            }
            beadTypePopulations[i] = originalGR.beadTypePopulations()[*populationIndex];
        }

        auto rawScatteringLength = [sourceCGGR](const std::shared_ptr<AtomType> &atomType)
        { return sourceCGGR->atomTypeScatteringLength(atomType->name()).value() * 0.1; };

        beadWeights_.applyIsotopeSample(sample, beadTypePopulations, rawScatteringLength);

        isotopeSampleApplied_ = true;
    }

    if (unweightedsq.beadTypeNames() != beadWeights_.beadTypeNames())
    {
        Messenger::error(
            "CGNeutronSQ: Bead type names/order in the source S(Q) don't match those in the configured BeadWeights.\n");
        return ExecutionResult::Failed;
    }

    auto [weightedsq, status] =
        processingData.realiseIf<BeadPartialSet>("WeightedSQ", name_, GenericItem::InRestartFileFlag);
    if (status == GenericItem::ItemStatus::Created)
        weightedsq.setUpPartials(unweightedsq.beadTypeNames());

    auto currentFingerprint = std::format("{}", unweightedsq.fingerprint());
    if (weightedsq.fingerprint() == currentFingerprint)
    {
        Messenger::print("CGNeutronSQ: Weighted bead-bead S(Q) is already up-to-date.\n");
        return ExecutionResult::NotExecuted;
    }

    if (!CGNeutronSQModule::calculateWeightedSQ(unweightedsq, weightedsq, beadWeights_))
        return ExecutionResult::Failed;

    weightedsq.setFingerprint(currentFingerprint);

    return ExecutionResult::Success;
}
