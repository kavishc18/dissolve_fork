// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/configuration.h"
#include "main/dissolve.h"
#include "module/context.h"
#include "modules/cgGR/cgGR.h"
#include "modules/cgSQ/cgSQ.h"
#include <cmath>

// Set target data
void CGSQModule::setTargets(const std::vector<std::unique_ptr<Configuration>> &configurations,
                            const std::map<ModuleTypes::ModuleType, std::vector<const Module *>> &moduleMap)
{
    auto it = moduleMap.find(ModuleTypes::CGGR);
    if (it != moduleMap.end())
        sourceCGGR_ = dynamic_cast<const CGGRModule *>(it->second.front());
}

// Run main processing
Module::ExecutionResult CGSQModule::process(ModuleContext &moduleContext)
{
    if (!sourceCGGR_)
    {
        Messenger::error("CGSQ: A source CGGR module must be provided.\n");
        return ExecutionResult::Failed;
    }

    if (sourceCGGR_->targetConfigurations().empty())
    {
        Messenger::error("CGSQ: Source CGGR module '{}' has no target Configuration(s) set.\n", sourceCGGR_->name());
        return ExecutionResult::Failed;
    }

    Messenger::print("CGSQ: Calculating bead-bead S(Q) over {} < Q < {} Angstroms**-1 using step size of {} Angstroms**-1.\n",
                     qMin_, qMax_, qDelta_);
    Messenger::print("CGSQ: Source bead-bead g(r) will be taken from module '{}'.\n", sourceCGGR_->name());

    auto &processingData = moduleContext.dissolve().processingModuleData();

    // "OriginalGR" (no Configuration-name prefix) is CGGRModule's combined result over all of its
    // target Configurations (trivially just that one Configuration's own result in the common
    // single-Configuration case) - see cgGR.h class comment on multi-Configuration summing.
    if (!processingData.contains("OriginalGR", sourceCGGR_->name()))
    {
        Messenger::error("CGSQ: Couldn't locate source bead-bead g(r) from module '{}'.\n", sourceCGGR_->name());
        return ExecutionResult::Failed;
    }
    const auto &unweightedgr = processingData.value<BeadPartialSet>("OriginalGR", sourceCGGR_->name());

    auto rho = sourceCGGR_->effectiveDensity();
    if (!rho)
    {
        Messenger::error("CGSQ: Source CGGR module '{}' has no effective density available.\n", sourceCGGR_->name());
        return ExecutionResult::Failed;
    }

    auto [unweightedsq, status] =
        processingData.realiseIf<BeadPartialSet>("UnweightedSQ", name_, GenericItem::InRestartFileFlag);
    if (status == GenericItem::ItemStatus::Created)
        unweightedsq.setUpPartials(unweightedgr.beadTypeNames());

    auto currentFingerprint = std::format("{}", unweightedgr.fingerprint());
    if (unweightedsq.fingerprint() == currentFingerprint)
    {
        Messenger::print("CGSQ: Unweighted bead-bead S(Q) is already up-to-date.\n");
        return ExecutionResult::NotExecuted;
    }

    WindowFunction windowFunction(windowFunction_);
    if (windowFunction_ == WindowFunction::Form::CGLorch0)
    {
        // MuSSIC's "Lorch0" window shares a coupled parameter with the broadening step (sigma =
        // fwhm/(2*sqrt(2*ln2)), the same value used internally by Functions1D::Form::
        // OmegaDependentGaussian) - see WindowFunction::Form::CGLorch0's own comment
        if (qBroadening_.form() != Functions1D::Form::OmegaDependentGaussian)
        {
            Messenger::error(
                "CGSQ: WindowFunction 'CGLorch0' requires Broadening to be 'OmegaDependentGaussian' (to supply the "
                "coupled FWHM parameter), but it is currently set to '{}'.\n",
                Functions1D::forms().keyword(qBroadening_.form()));
            return ExecutionResult::Failed;
        }

        auto fwhm = qBroadening_.parameters()[0];
        windowFunction.setSigma(fwhm / (2.0 * sqrt(2.0 * log(2.0))));
    }

    if (!CGSQModule::calculateUnweightedSQ(unweightedgr, unweightedsq, qMin_, qDelta_, qMax_, *rho, windowFunction,
                                           qBroadening_))
        return ExecutionResult::Failed;

    unweightedsq.setFingerprint(currentFingerprint);

    return ExecutionResult::Success;
}
