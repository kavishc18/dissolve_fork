// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "analyser/siteSelector.h"
#include "classes/beadPartialSet.h"
#include "classes/box.h"
#include "classes/configuration.h"
#include "classes/molecule.h"
#include "classes/site.h"
#include "classes/speciesSite.h"
#include "main/dissolve.h"
#include "module/context.h"
#include "classes/species.h"
#include "modules/cgGR/cgGR.h"
#include "templates/algorithms.h"
#include <algorithm>
#include <map>

// Run main processing
Module::ExecutionResult CGGRModule::process(ModuleContext &moduleContext)
{
    if (targetConfigurations_.empty())
    {
        Messenger::error("CGGR: No target Configuration(s) set.\n");
        return ExecutionResult::Failed;
    }
    if (beadSites_.empty())
    {
        Messenger::error("CGGR: No bead sites defined.\n");
        return ExecutionResult::Failed;
    }

    // Auto-wire any keyword-defined bead type requesting RMSD/Bonded radius derivation into the
    // accumulator maps (see cgGR.h "Radius Derivation" and keywords/beadTypeVector.h) - done once,
    // since beadTypes_ doesn't change after keyword parsing
    if (!radiusTargetsAutoWired_)
    {
        for (auto &beadType : beadTypes_)
        {
            if (beadType->radiusMode() == BeadType::RadiusMode::RMSD)
                rmsdRadiusTargets_.emplace(beadType->name(), beadType);
            else if (beadType->radiusMode() == BeadType::RadiusMode::Bonded)
                bondedRadiusTargets_.emplace(beadType->name(), beadType);
        }
        radiusTargetsAutoWired_ = true;
    }

    auto &processingData = moduleContext.dissolve().processingModuleData();

    // Accumulate bead-bead g(r) for each target Configuration independently (each stored under its
    // own "{cfg}//OriginalGR" tag, exactly as for the single-Configuration case) - multi-Configuration
    // summing (see cgGR.h class comment) combines these afterwards, mirroring GRModule's own
    // per-Configuration-then-sum structure.
    for (auto *cfg : targetConfigurations_)
    {
        const auto *box = cfg->box();

        // Select realised bead-site instances for this frame
        SiteSelector selector(cfg, beadSites_);
        const auto &sites = selector.sites();
        if (sites.empty())
        {
            Messenger::error("CGGR: No bead site instances found in Configuration '{}'.\n", cfg->name());
            return ExecutionResult::Failed;
        }

        // Group sites by the name of their defining SpeciesSite (= bead-type identity), preserving
        // first-seen order so the bead-type index ordering is stable across frames
        std::vector<std::string> beadTypeNames;
        std::map<std::string, int> typeIndexOf;
        std::vector<int> siteTypeIndex(sites.size());
        std::vector<const Site *> siteObjects(sites.size());
        for (std::size_t n = 0; n < sites.size(); ++n)
        {
            const auto &[site, index] = sites[n];
            siteObjects[n] = site;
            auto name = std::string(site->parent()->name());
            auto it = typeIndexOf.find(name);
            if (it == typeIndexOf.end())
            {
                auto newIndex = static_cast<int>(beadTypeNames.size());
                typeIndexOf.emplace(name, newIndex);
                beadTypeNames.push_back(name);
                siteTypeIndex[n] = newIndex;
            }
            else
                siteTypeIndex[n] = it->second;
        }

        std::vector<int> beadTypePopulations(beadTypeNames.size(), 0);
        for (auto typeIndex : siteTypeIndex)
            ++beadTypePopulations[typeIndex];

        // Determine r range (mirrors GRModule::process - half-cell range unless overridden)
        auto rdfRange = box->inscribedSphereRadius();
        if (requestedRange_)
            rdfRange = std::min(requestedRange_.value(), rdfRange);
        rdfRange = int(rdfRange / binWidth_) * binWidth_;

        // Retrieve or create the persistent BeadPartialSet for this Configuration
        auto [beadPartials, status] = processingData.realiseIf<BeadPartialSet>(std::format("{}//OriginalGR", cfg->name()),
                                                                               name_, GenericItem::InRestartFileFlag);
        auto beadTypesChanged = beadPartials.beadTypeNames() != beadTypeNames;
        if (status == GenericItem::ItemStatus::Created || beadTypesChanged)
            beadPartials.setUp(beadTypeNames, rdfRange, binWidth_);
        else
            // Grow the histogram range if this frame's box is larger than any seen so far (MuSSIC's
            // NPT-equivalent "ensemble: NPT" behaviour, where the bead-bead cutoff is re-derived from
            // the box every frame - rdtraj_cg.F:63-89). A no-op on every frame once the box stops
            // growing, including the common fixed-box case - see BeadPartialSet::growRange().
            beadPartials.growRange(rdfRange);

        // Has this frame already been accumulated? (mirrors GRModule's fingerprint-based up-to-date
        // check, but here the fingerprint marks the last *accumulated* frame, not a reset point - see
        // class comment on BeadPartialSet for why frames accumulate rather than reset-and-recompute).
        // Unlike the single-Configuration case, this only skips THIS Configuration's own accumulation
        // (via continue) - its already-formed partials are still included in the cross-Configuration
        // sum below.
        auto currentFingerprint = std::format("{}", cfg->contentsVersion());
        if (beadPartials.fingerprint() == currentFingerprint)
        {
            Messenger::print("CGGR: Bead partials for Configuration '{}' are already up-to-date for this frame.\n",
                             cfg->name());
            continue;
        }

        // Zero the per-frame scratch histograms ready for this frame's pairs (see BeadPartialSet class
        // comment on why density normalisation now happens per-frame, not once at the end)
        beadPartials.zeroFrameHistograms();

        // Bin all bead-bead pairs for this frame. Deliberate scope cut (see cgGR.h / DECISION_LOG.md):
        // simple double loop only, no cell-list acceleration - bead counts are expected to be far
        // smaller than atom counts.
        const auto nSites = siteObjects.size();
        for (std::size_t i = 0; i < nSites; ++i)
        {
            auto typeI = siteTypeIndex[i];
            const auto &ri = siteObjects[i]->origin();
            for (std::size_t j = i + 1; j < nSites; ++j)
            {
                auto typeJ = siteTypeIndex[j];
                auto distance = box->minimumDistance(ri, siteObjects[j]->origin());

                auto &full =
                    (typeI <= typeJ) ? beadPartials.fullHistogram(typeI, typeJ) : beadPartials.fullHistogram(typeJ, typeI);
                full.bin(distance);

                if (siteObjects[i]->molecule() == siteObjects[j]->molecule())
                {
                    auto &bound = (typeI <= typeJ) ? beadPartials.boundHistogram(typeI, typeJ)
                                                   : beadPartials.boundHistogram(typeJ, typeI);
                    bound.bin(distance);
                }
            }
        }
        // RMSD-derived radius accumulation (opt-in, see cgGR.h / BeadType "Radius Derivation"):
        // for each site whose bead type is a target, measure the RMS deviation of its constituent
        // atoms from the already-computed (unweighted-centroid) site origin, mirroring MuSSIC's
        // cg_mapping.F:252-285 exactly, including its single-atom fallback (rms = 0.5 before the
        // sqrt, i.e. a fixed non-zero floor rather than a trivially-zero self-deviation).
        if (!rmsdRadiusTargets_.empty())
        {
            for (std::size_t i = 0; i < nSites; ++i)
            {
                auto targetIt = rmsdRadiusTargets_.find(beadTypeNames[siteTypeIndex[i]]);
                if (targetIt == rmsdRadiusTargets_.end())
                    continue;

                const auto &originIndices = siteObjects[i]->parent()->staticOriginAtomIndices();
                if (originIndices.size() <= 1)
                {
                    targetIt->second->accumulateRmsdSample(std::sqrt(0.5));
                    continue;
                }

                auto molecule = siteObjects[i]->molecule();
                auto meanSquaredDeviation = 0.0;
                for (auto atomIndex : originIndices)
                {
                    auto *atom = molecule->atom(atomIndex);
                    meanSquaredDeviation += box->minimumVector(siteObjects[i]->origin(), atom->r()).magnitudeSq();
                }
                meanSquaredDeviation /= originIndices.size();
                targetIt->second->accumulateRmsdSample(std::sqrt(meanSquaredDeviation));
            }
        }

        // Bonded-average-derived radius accumulation (opt-in, see cgGR.h / BeadType "Radius
        // Derivation"): for every pair of sites within the same molecule whose defining SpeciesSites
        // share an actual SpeciesBond between any of their constituent atoms, accumulate the
        // bead-centre-to-bead-centre distance into both bead types' accumulators. Unlike the RMSD
        // path above, MuSSIC's own implementation of this feature is a confirmed, never-populated-
        // accumulator bug (MUSIC_NOTES.md D2) - this implements the clearly intended physics instead,
        // so there is no real MuSSIC output to validate this specific path against.
        if (!bondedRadiusTargets_.empty())
        {
            auto sitesAreBonded = [](const SpeciesSite *a, const SpeciesSite *b)
            {
                const auto &aIndices = a->staticOriginAtomIndices();
                const auto &bIndices = b->staticOriginAtomIndices();
                for (const auto &bond : a->parent()->bonds())
                {
                    auto aHasEndpoint = std::find(aIndices.begin(), aIndices.end(), bond.indexI()) != aIndices.end() ||
                                        std::find(aIndices.begin(), aIndices.end(), bond.indexJ()) != aIndices.end();
                    auto bHasEndpoint = std::find(bIndices.begin(), bIndices.end(), bond.indexI()) != bIndices.end() ||
                                        std::find(bIndices.begin(), bIndices.end(), bond.indexJ()) != bIndices.end();
                    if (aHasEndpoint && bHasEndpoint)
                        return true;
                }
                return false;
            };

            // Group site indices by molecule
            std::map<const Molecule *, std::vector<std::size_t>> sitesByMolecule;
            for (std::size_t i = 0; i < nSites; ++i)
                sitesByMolecule[siteObjects[i]->molecule().get()].push_back(i);

            for (auto &[molecule, indices] : sitesByMolecule)
                for (std::size_t a = 0; a < indices.size(); ++a)
                    for (std::size_t b = a + 1; b < indices.size(); ++b)
                    {
                        auto i = indices[a], j = indices[b];
                        if (siteTypeIndex[i] == siteTypeIndex[j])
                            continue;
                        if (!sitesAreBonded(siteObjects[i]->parent(), siteObjects[j]->parent()))
                            continue;

                        auto distance = box->minimumDistance(siteObjects[i]->origin(), siteObjects[j]->origin());
                        auto targetI = bondedRadiusTargets_.find(beadTypeNames[siteTypeIndex[i]]);
                        if (targetI != bondedRadiusTargets_.end())
                            targetI->second->accumulateBondSample(distance);
                        auto targetJ = bondedRadiusTargets_.find(beadTypeNames[siteTypeIndex[j]]);
                        if (targetJ != bondedRadiusTargets_.end())
                            targetJ->second->accumulateBondSample(distance);
                    }
        }

        // Re-finalise every targeted bead type's radius now that this frame's samples have been added
        // - see cgGR.h "Radius Derivation" for why this is safe to do every frame rather than only
        // once at the end
        for (auto &[name, beadType] : rmsdRadiusTargets_)
            beadType->finaliseRmsdRadius();
        for (auto &[name, beadType] : bondedRadiusTargets_)
            beadType->finaliseBondedRadius();

        beadPartials.incrementFrameCount();

        // Fold this frame's raw counts into the persistent density-normalised accumulators, using
        // THIS frame's own box volume/populations (MuSSIC's rdf_cg.F:427-434) - this is what makes a
        // genuinely changing box (NPT) normalise correctly, unlike applying a single final-frame
        // volume to the whole cross-frame sum. Also derives the unbound accumulator as full-bound
        // internally.
        auto nTypes = static_cast<int>(beadTypeNames.size());
        beadPartials.foldFrameIntoAccumulators(box->volume(), beadTypePopulations);

        // Normalise into g(r) using all frames accumulated so far
        beadPartials.formPartials(beadTypePopulations);

        std::vector<double> beadTypeFractions(nTypes);
        auto totalSites = static_cast<double>(nSites);
        for (auto i = 0; i < nTypes; ++i)
            beadTypeFractions[i] = beadTypePopulations[i] / totalSites;
        beadPartials.formTotals(beadTypeFractions);

        beadPartials.setFingerprint(currentFingerprint);

        Messenger::print("CGGR: Accumulated frame {} for Configuration '{}' ({} bead types, {} bead instances).\n",
                         beadPartials.nFramesAccumulated(), cfg->name(), nTypes, nSites);
    }

    // Combine every target Configuration's own (already-normalised) bead-bead g(r) into one combined
    // result, mirroring GRModule::sumUnweightedGR()/effectiveDensity() exactly: a density-weighted
    // average of already-normalised g(r) curves, NOT pooled raw histogram counts (see cgGR.h class
    // comment). For the common single-Configuration case this trivially reduces to a weight-1.0 copy
    // of that Configuration's own result.
    std::vector<std::string> combinedBeadTypeNames;
    std::map<std::string, int> combinedTypeIndexOf;
    for (auto *cfg : targetConfigurations_)
    {
        const auto &cfgPartials = processingData.value<BeadPartialSet>(std::format("{}//OriginalGR", cfg->name()), name_);
        for (auto &beadTypeName : cfgPartials.beadTypeNames())
            if (combinedTypeIndexOf.emplace(beadTypeName, static_cast<int>(combinedBeadTypeNames.size())).second)
                combinedBeadTypeNames.push_back(beadTypeName);
    }

    auto &summedPartials = processingData.realise<BeadPartialSet>("OriginalGR", name_, GenericItem::InRestartFileFlag);
    summedPartials.setUpPartials(combinedBeadTypeNames);

    // Determine per-Configuration weights and the combined effective bead density, mirroring
    // GRModule::effectiveDensity()'s harmonic-mean-of-density-ratios combination exactly, but for BEAD
    // number density (totalBeadPopulation/volume) rather than atomic density - MuSSIC itself has no
    // equivalent (no multi-config concept at all), so there is no real reference output to validate
    // this formula against; it is a direct, documented port of Dissolve's own existing convention.
    std::vector<std::pair<Configuration *, double>> configWeights;
    auto totalWeight = 0.0;
    for (auto *cfg : targetConfigurations_)
    {
        // TODO Assume weight of 1.0 (matches GRModule::sumUnweightedGR()'s own current limitation -
        // no per-Configuration weight keyword exists yet for GRModule either)
        auto weight = 1.0;
        configWeights.emplace_back(cfg, weight);
        totalWeight += weight;
    }

    auto rho0Inverse = 0.0;
    for (auto &[cfg, weight] : configWeights)
    {
        const auto &cfgPartials = processingData.value<BeadPartialSet>(std::format("{}//OriginalGR", cfg->name()), name_);
        auto cfgBeadDensity = cfgPartials.totalBeadPopulation() / cfg->box()->volume();
        rho0Inverse += (weight / totalWeight) / cfgBeadDensity;
    }
    auto rho0 = 1.0 / rho0Inverse;
    effectiveDensity_ = rho0;

    std::string combinedFingerprint;
    for (auto &[cfg, cfgWeight] : configWeights)
    {
        const auto &cfgPartials = processingData.value<BeadPartialSet>(std::format("{}//OriginalGR", cfg->name()), name_);
        auto cfgBeadDensity = cfgPartials.totalBeadPopulation() / cfg->box()->volume();
        auto weight = ((cfgWeight / totalWeight) * cfgBeadDensity) / rho0;

        if (!summedPartials.addPartials(cfgPartials, weight))
            return ExecutionResult::Failed;

        combinedFingerprint += combinedFingerprint.empty() ? std::format("{}", cfg->contentsVersion())
                                                           : std::format("_{}", cfg->contentsVersion());
    }
    summedPartials.setFingerprint(combinedFingerprint);

    return ExecutionResult::Success;
}
