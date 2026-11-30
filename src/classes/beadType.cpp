// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/beadType.h"
#include "classes/isotopeSample.h"

BeadType::BeadType(std::string_view name) : name_(name) {}

/*
 * Character
 */

void BeadType::setName(std::string_view name) { name_ = name; }

std::string_view BeadType::name() const { return name_; }

/*
 * Composition
 */

void BeadType::addComponent(std::shared_ptr<AtomType> atomType, int count)
{
    components_.push_back({std::move(atomType), count});
}

const std::vector<BeadType::AtomTypeCount> &BeadType::components() const { return components_; }

/*
 * Scattering
 */

double
BeadType::calculateEffectiveScatteringLength(const std::function<double(const std::shared_ptr<AtomType> &)> &boundCoherentFn)
{
    effectiveScatteringLength_ = effectiveScatteringLengthFor(boundCoherentFn);
    return effectiveScatteringLength_;
}

void BeadType::setEffectiveScatteringLength(double b) { effectiveScatteringLength_ = b; }

double BeadType::effectiveScatteringLength() const { return effectiveScatteringLength_; }

double
BeadType::effectiveScatteringLengthFor(const std::function<double(const std::shared_ptr<AtomType> &)> &boundCoherentFn) const
{
    auto sumB = 0.0;
    for (auto &component : components_)
        sumB += component.count * boundCoherentFn(component.atomType);
    return sumB;
}

double BeadType::calculateSelfScatteringWeight(const std::function<double(const std::shared_ptr<AtomType> &)> &boundCoherentFn)
{
    selfScatteringWeight_ = selfScatteringWeightFor(boundCoherentFn);
    return selfScatteringWeight_;
}

void BeadType::setSelfScatteringWeight(double w) { selfScatteringWeight_ = w; }

double BeadType::selfScatteringWeight() const { return selfScatteringWeight_; }

double
BeadType::selfScatteringWeightFor(const std::function<double(const std::shared_ptr<AtomType> &)> &boundCoherentFn) const
{
    auto sumB = 0.0, sumBSquared = 0.0;
    for (auto &component : components_)
    {
        auto b = boundCoherentFn(component.atomType);
        sumB += component.count * b;
        sumBSquared += component.count * b * b;
    }
    return sumB * sumB - sumBSquared;
}

std::optional<std::shared_ptr<AtomType>> BeadType::findMixedComponent(const IsotopeSample &sample) const
{
    std::optional<std::shared_ptr<AtomType>> found;
    for (auto &component : components_)
    {
        auto isotope = sample.isotopeFraction(component.atomType);
        if (isotope > 0.0 && isotope < 1.0 && !sample.isExchangeable(component.atomType))
            found = component.atomType;
    }
    return found;
}

bool BeadType::hasExchangeableComponent(const IsotopeSample &sample) const
{
    for (auto &component : components_)
        if (sample.isExchangeable(component.atomType))
            return true;
    return false;
}

double BeadType::isotopeCg(const IsotopeSample &sample) const
{
    auto found = 0.0;
    for (auto &component : components_)
    {
        auto isotope = sample.isotopeFraction(component.atomType);
        if (isotope > 0.0)
            found = isotope;
    }
    return found;
}

int BeadType::totalAtomCount() const
{
    auto total = 0;
    for (auto &component : components_)
        total += component.count;
    return total;
}

int BeadType::countOf(const std::shared_ptr<AtomType> &atomType) const
{
    for (auto &component : components_)
        if (component.atomType == atomType)
            return component.count;
    return 0;
}

/*
 * Physical Size / Form Factor
 */

void BeadType::setRadius(double radius) { radius_ = radius; }

double BeadType::radius() const { return radius_; }

void BeadType::setFormFactor(Functions1D::Form form) { formFactor_ = form; }

Functions1D::Form BeadType::formFactor() const { return formFactor_; }

double BeadType::formFactorAt(double q) const
{
    if (formFactor_ == Functions1D::Form::None)
        return 1.0;
    return Function1DWrapper(formFactor_, {radius_}).y(q);
}

/*
 * Radius Derivation
 */

void BeadType::setRadiusFromUnbondedHeuristic() { radius_ = totalAtomCount() * 0.2; }

void BeadType::setRadiusMode(RadiusMode mode) { radiusMode_ = mode; }

BeadType::RadiusMode BeadType::radiusMode() const { return radiusMode_; }

void BeadType::accumulateRmsdSample(double rms)
{
    rmsdSum_ += rms;
    ++rmsdCount_;
}

void BeadType::finaliseRmsdRadius()
{
    if (rmsdCount_ > 0)
        radius_ = rmsdSum_ / rmsdCount_;
}

int BeadType::rmsdSampleCount() const { return rmsdCount_; }

void BeadType::accumulateBondSample(double distance)
{
    bondDistanceSum_ += distance;
    ++bondDistanceCount_;
}

void BeadType::finaliseBondedRadius()
{
    if (bondDistanceCount_ > 0)
        radius_ = 0.5 * bondDistanceSum_ / bondDistanceCount_;
}

int BeadType::bondSampleCount() const { return bondDistanceCount_; }
