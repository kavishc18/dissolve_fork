// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/isotopeSample.h"

void IsotopeSample::setName(std::string_view name) { name_ = name; }

std::string_view IsotopeSample::name() const { return name_; }

void IsotopeSample::setAlternateScatteringLength(double b) { alternateScatteringLength_ = b; }

double IsotopeSample::alternateScatteringLength() const { return alternateScatteringLength_; }

void IsotopeSample::setFraction(const std::shared_ptr<AtomType> &atomType, double natural, double isotope)
{
    fractions_[atomType.get()] = {natural, isotope};
}

double IsotopeSample::naturalFraction(const std::shared_ptr<AtomType> &atomType) const
{
    auto it = fractions_.find(atomType.get());
    return it == fractions_.end() ? 1.0 : it->second.first;
}

double IsotopeSample::isotopeFraction(const std::shared_ptr<AtomType> &atomType) const
{
    auto it = fractions_.find(atomType.get());
    return it == fractions_.end() ? 0.0 : it->second.second;
}

void IsotopeSample::setExchangeable(const std::shared_ptr<AtomType> &atomType, bool exchangeable)
{
    if (exchangeable)
        exchangeableTypes_.insert(atomType.get());
    else
        exchangeableTypes_.erase(atomType.get());
}

bool IsotopeSample::isExchangeable(const std::shared_ptr<AtomType> &atomType) const
{
    return exchangeableTypes_.contains(atomType.get());
}
