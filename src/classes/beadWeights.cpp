// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/beadWeights.h"
#include "classes/isotopeSample.h"
#include <algorithm>
#include <map>

/*
 * Construction
 */

void BeadWeights::clear()
{
    beadTypes_.clear();
    weights_.clear();
}

void BeadWeights::addBeadType(std::shared_ptr<BeadType> beadType, double fraction)
{
    beadTypes_.emplace_back(std::move(beadType), fraction);
}

int BeadWeights::nBeadTypes() const { return beadTypes_.size(); }

const std::shared_ptr<BeadType> &BeadWeights::beadType(int i) const { return beadTypes_[i].first; }

double BeadWeights::fraction(int i) const { return beadTypes_[i].second; }

std::vector<std::string> BeadWeights::beadTypeNames() const
{
    std::vector<std::string> names;
    names.reserve(beadTypes_.size());
    for (auto &[beadType, fraction] : beadTypes_)
        names.emplace_back(beadType->name());
    return names;
}

double BeadWeights::averageAtomsPerBead() const
{
    auto avg = 0.0;
    for (auto &[beadType, fraction] : beadTypes_)
        avg += fraction * beadType->totalAtomCount();
    return avg;
}

/*
 * Weights
 */

void BeadWeights::calculateWeights()
{
    auto n = static_cast<int>(beadTypes_.size());
    weights_.initialise(n, n, true);

    for (auto i = 0; i < n; ++i)
    {
        auto &[beadI, ci] = beadTypes_[i];
        auto bi = beadI->effectiveScatteringLength();
        for (auto j = i; j < n; ++j)
        {
            auto &[beadJ, cj] = beadTypes_[j];
            auto bj = beadJ->effectiveScatteringLength();
            weights_[{i, j}] = ci * cj * bi * bj * (i == j ? 1.0 : 2.0);
        }
    }

    // Default fallback - see "Intramolecular Isotope Mixing" class comment in the header
    intramolecularWeights_ = weights_;
}

double BeadWeights::weight(int i, int j) const { return weights_[{i, j}]; }

const Array2D<double> &BeadWeights::weights() const { return weights_; }

/*
 * Isotope Mixing (Slice 8)
 */

void BeadWeights::applyIsotopeSample(const IsotopeSample &sample, const std::vector<int> &beadTypePopulations,
                                     const std::function<double(const std::shared_ptr<AtomType> &)> &rawScatteringLength)
{
    auto n = static_cast<int>(beadTypes_.size());

    // Total population of every atom type across the whole system (sum over every bead type's
    // population x its per-instance atom count of that type) - needed for exchangeable-atom
    // pooling below (MuSSIC's "cnt", neutronsq_cg.F:131-148)
    std::map<std::shared_ptr<AtomType>, int> totalPopulation;
    for (auto i = 0; i < n; ++i)
        for (auto &component : beadTypes_[i].first->components())
            totalPopulation[component.atomType] += beadTypePopulations[i] * component.count;

    // Blended ("bcd") scattering length for every atom type, before exchangeable pooling
    // (neutronsq_cg.F:113-121): bcd(m) = natural(m)*b(m) + isotope(m)*bAlt
    std::map<std::shared_ptr<AtomType>, double> blended;
    for (auto &[atomType, population] : totalPopulation)
        blended[atomType] = sample.naturalFraction(atomType) * rawScatteringLength(atomType) +
                            sample.isotopeFraction(atomType) * sample.alternateScatteringLength();

    // Pool every exchangeable atom type onto one shared, population-weighted average
    // (neutronsq_cg.F:131-159)
    auto wtFactor = 0.0, totalNum = 0.0;
    for (auto &[atomType, population] : totalPopulation)
        if (sample.isExchangeable(atomType))
        {
            wtFactor += population * blended[atomType];
            totalNum += population;
        }
    if (totalNum > 0.0)
        for (auto &[atomType, population] : totalPopulation)
            if (sample.isExchangeable(atomType))
                blended[atomType] = wtFactor / totalNum;

    auto bcdLookup = [&](const std::shared_ptr<AtomType> &atomType) { return blended.at(atomType); };

    // Recompute each bead type's effective scattering length (MuSSIC's temp(i), neutronsq_cg.F:174)
    // and self-scattering weight (neutronsq_cg.F:230-366)
    for (auto i = 0; i < n; ++i)
    {
        auto &beadType = beadTypes_[i].first;
        beadType->setEffectiveScatteringLength(beadType->effectiveScatteringLengthFor(bcdLookup));

        auto mixedComponent = beadType->findMixedComponent(sample);
        if (!mixedComponent)
        {
            beadType->setSelfScatteringWeight(beadType->selfScatteringWeightFor(bcdLookup));
            continue;
        }

        // mix_flag==1 branch (neutronsq_cg.F:284-361): split into two discrete sub-populations of
        // the mixed component - one where it keeps its natural (unmixed) scattering length, one
        // where it is fully substituted for the sample's alternate length - weighted by the
        // component's own natural/isotope fractions respectively. Every other component in the
        // bead uses its already-blended/pooled bcd value in both sub-populations.
        auto ratio = sample.naturalFraction(mixedComponent.value());
        auto naturalSubPopulation = [&](const std::shared_ptr<AtomType> &atomType)
        { return atomType == mixedComponent.value() ? rawScatteringLength(atomType) : blended.at(atomType); };
        auto isotopeSubPopulation = [&](const std::shared_ptr<AtomType> &atomType)
        { return atomType == mixedComponent.value() ? sample.alternateScatteringLength() : blended.at(atomType); };

        beadType->setSelfScatteringWeight(ratio * beadType->selfScatteringWeightFor(naturalSubPopulation) +
                                          (1.0 - ratio) * beadType->selfScatteringWeightFor(isotopeSubPopulation));
    }

    // Recalculate the pair-weighting matrix from the newly-recomputed effective lengths (mirrors
    // calculateWeights(), but using the per-sample temp(i) just computed above)
    weights_.initialise(n, n, true);
    for (auto i = 0; i < n; ++i)
    {
        auto &[beadI, ci] = beadTypes_[i];
        auto bi = beadI->effectiveScatteringLength();
        for (auto j = i; j < n; ++j)
        {
            auto &[beadJ, cj] = beadTypes_[j];
            auto bj = beadJ->effectiveScatteringLength();
            weights_[{i, j}] = ci * cj * bi * bj * (i == j ? 1.0 : 2.0);
        }
    }

    // Default fallback - see "Intramolecular Isotope Mixing" class comment in the header
    intramolecularWeights_ = weights_;
}

/*
 * Intramolecular Isotope Mixing (Slice 9)
 */

void BeadWeights::applyIntramolecularIsotopeSample(const IsotopeSample &sample,
                                                    const std::vector<SpeciesBeadSequence> &species,
                                                    const std::function<double(const std::shared_ptr<AtomType> &)> &rawScatteringLength)
{
    auto n = static_cast<int>(beadTypes_.size());

    // "temp1"/"temp2" effective lengths (neutronsq_cg.F:165-192) - unlike "temp" (already held in
    // each bead type's effectiveScatteringLength() by applyIsotopeSample()), these are NOT pooled
    // for exchangeable types: temp1 is always the fully-natural (unsubstituted) length; temp2 is
    // the fully-substituted length for any component touched at all by this sample (isotope
    // fraction > 0, whether partially or fully labelled), else natural.
    std::vector<double> temp1(n), temp2(n);
    for (auto i = 0; i < n; ++i)
    {
        auto &beadType = beadTypes_[i].first;
        temp1[i] = beadType->effectiveScatteringLengthFor(rawScatteringLength);
        temp2[i] = beadType->effectiveScatteringLengthFor(
            [&](const std::shared_ptr<AtomType> &atomType) {
                return sample.isotopeFraction(atomType) > 0.0 ? sample.alternateScatteringLength()
                                                               : rawScatteringLength(atomType);
            });
    }

    Array2D<double> intraSum(n, n, true), intraNorm(n, n, true);
    intraSum = 0.0;
    intraNorm = 0.0;

    for (auto &molecule : species)
    {
        auto nSlots = static_cast<int>(molecule.beadTypeIndices.size());
        auto population = static_cast<double>(molecule.population);

        // Per-species deut_flag/iso_fraction (initialize_cg.F:345-376): scan every bead "slot" in
        // this species' molecule for isotope_cg in (0,1); the LAST slot found wins, replicating
        // MuSSIC's own loop-overwrite behaviour exactly rather than erroring on an ambiguous case.
        auto deutFlag = 0;
        auto isoFraction = 1.0;
        for (auto slot = 0; slot < nSlots; ++slot)
        {
            auto typeIndex = molecule.beadTypeIndices[slot];
            auto slotIsotopeCg = beadTypes_[typeIndex].first->isotopeCg(sample);
            if (slotIsotopeCg == 1.0)
                deutFlag = 1;
            else if (slotIsotopeCg > 0.0 && slotIsotopeCg < 1.0)
            {
                deutFlag = 2;
                isoFraction = slotIsotopeCg;
            }
        }

        if (deutFlag != 2)
        {
            for (auto j = 0; j < nSlots; ++j)
                for (auto k = j; k < nSlots; ++k)
                {
                    auto typeJ = molecule.beadTypeIndices[j];
                    auto typeK = molecule.beadTypeIndices[k];
                    auto lo = std::min(typeJ, typeK), hi = std::max(typeJ, typeK);
                    intraSum[{lo, hi}] += beadTypes_[typeJ].first->effectiveScatteringLength() *
                                          beadTypes_[typeK].first->effectiveScatteringLength() * population;
                    intraNorm[{lo, hi}] += population;
                }
            continue;
        }

        // deutFlag==2: binary population split between "natural" and "labelled" molecules
        // (neutronsq_cg.F:445-530)
        for (auto j = 0; j < nSlots; ++j)
            for (auto k = j; k < nSlots; ++k)
            {
                auto typeJ = molecule.beadTypeIndices[j];
                auto typeK = molecule.beadTypeIndices[k];
                auto lo = std::min(typeJ, typeK), hi = std::max(typeJ, typeK);

                auto &beadJ = beadTypes_[typeJ].first;
                auto &beadK = beadTypes_[typeK].first;

                auto bjNatural = beadJ->hasExchangeableComponent(sample) ? beadJ->effectiveScatteringLength() : temp1[typeJ];
                auto bkNatural = beadK->hasExchangeableComponent(sample) ? beadK->effectiveScatteringLength() : temp1[typeK];
                intraSum[{lo, hi}] += population * (1.0 - isoFraction) * bjNatural * bkNatural;
                intraNorm[{lo, hi}] += population * (1.0 - isoFraction);

                auto bjLabelled = beadJ->hasExchangeableComponent(sample) ? beadJ->effectiveScatteringLength()
                                                                          : (beadJ->isotopeCg(sample) > 0.0 ? temp2[typeJ] : temp1[typeJ]);
                auto bkLabelled = beadK->hasExchangeableComponent(sample) ? beadK->effectiveScatteringLength()
                                                                          : (beadK->isotopeCg(sample) > 0.0 ? temp2[typeK] : temp1[typeK]);
                intraSum[{lo, hi}] += population * isoFraction * bjLabelled * bkLabelled;
                intraNorm[{lo, hi}] += population * isoFraction;
            }
    }

    intramolecularWeights_.initialise(n, n, true);
    for (auto i = 0; i < n; ++i)
    {
        auto &[beadI, ci] = beadTypes_[i];
        for (auto j = i; j < n; ++j)
        {
            auto &[beadJ, cj] = beadTypes_[j];
            if (intraNorm[{i, j}] <= 0.0)
            {
                // No Species in the system actually contains this bead-type pair intramolecularly -
                // fall back to the plain (pooled) product, matching the no-mixing default.
                intramolecularWeights_[{i, j}] =
                    ci * cj * beadI->effectiveScatteringLength() * beadJ->effectiveScatteringLength() * (i == j ? 1.0 : 2.0);
                continue;
            }
            auto averaged = intraSum[{i, j}] / intraNorm[{i, j}];
            intramolecularWeights_[{i, j}] = ci * cj * averaged * (i == j ? 1.0 : 2.0);
        }
    }
}

double BeadWeights::intramolecularWeight(int i, int j) const { return intramolecularWeights_[{i, j}]; }

const Array2D<double> &BeadWeights::intramolecularWeights() const { return intramolecularWeights_; }
