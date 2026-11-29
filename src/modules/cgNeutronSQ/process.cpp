// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/configuration.h"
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

    // If no BeadWeights have been configured programmatically, build them automatically from the
    // source CGGRModule's input-file-defined bead types (BeadType keyword) and the actual simulated
    // bead-type populations - mirrors how Dissolve's own NeutronWeights derives concentrations from
    // real AtomType populations rather than requiring them as separate user input (see
    // docs/ai-port/DECISION_LOG.md keyword-wiring entry). Isotope-mixing samples remain
    // programmatic-only (BeadWeights::applyIsotopeSample()), a documented, deferred gap.
    if (beadWeights_.nBeadTypes() == 0)
    {
        const auto *sourceCGGR = sourceCGSQ_->sourceCGGR();
        if (!sourceCGGR || !sourceCGGR->targetConfiguration())
        {
            Messenger::error("CGNeutronSQ: No bead weights set, and the source CGSQ module has no source CGGR module "
                             "(with a target Configuration) to derive bead types and populations from.\n");
            return ExecutionResult::Failed;
        }

        auto originalGRTag = std::format("{}//OriginalGR", sourceCGGR->targetConfiguration()->name());
        if (!processingData.contains(originalGRTag, sourceCGGR->name()))
        {
            Messenger::error("CGNeutronSQ: No bead weights set, and couldn't locate source CGGR bead-bead g(r) to "
                             "derive populations from.\n");
            return ExecutionResult::Failed;
        }
        const auto &originalGR = processingData.value<BeadPartialSet>(originalGRTag, sourceCGGR->name());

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
