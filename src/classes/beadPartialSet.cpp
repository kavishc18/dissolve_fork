// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/beadPartialSet.h"
#include "base/lineParser.h"
#include "base/sysFunc.h"
#include "classes/partialSet.h"
#include "items/deserialisers.h"
#include "items/serialisers.h"
#include "math/constants.h"
#include "math/interpolator.h"
#include "templates/algorithms.h"
#include <algorithm>
#include <cmath>
#include <format>
#include <numeric>

/*
 * Bead Types
 */

void BeadPartialSet::setUpPartials(std::vector<std::string> beadTypeNames)
{
    beadTypeNames_ = std::move(beadTypeNames);
    auto nTypes = static_cast<int>(beadTypeNames_.size());

    partials_.initialise(nTypes, nTypes, true);
    boundPartials_.initialise(nTypes, nTypes, true);
    unboundPartials_.initialise(nTypes, nTypes, true);

    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            partials_[{i, j}].setTag(std::format("{}-{}//Full", beadTypeNames_[i], beadTypeNames_[j]));
            boundPartials_[{i, j}].setTag(std::format("{}-{}//Bound", beadTypeNames_[i], beadTypeNames_[j]));
            unboundPartials_[{i, j}].setTag(std::format("{}-{}//Unbound", beadTypeNames_[i], beadTypeNames_[j]));
        }

    total_.setTag("Total");
    boundTotal_.setTag("BoundTotal");
    unboundTotal_.setTag("UnboundTotal");
    total_.clear();
    boundTotal_.clear();
    unboundTotal_.clear();

    beadTypePopulations_.assign(nTypes, 0);

    nFramesAccumulated_ = 0;
    fingerprint_ = "NO_FINGERPRINT";
}

void BeadPartialSet::setUp(std::vector<std::string> beadTypeNames, double rdfRange, double binWidth)
{
    auto nTypes = static_cast<int>(beadTypeNames.size());
    setUpPartials(std::move(beadTypeNames));

    fullHistograms_.initialise(nTypes, nTypes, true);
    boundHistograms_.initialise(nTypes, nTypes, true);
    fullAccumulated_.initialise(nTypes, nTypes, true);
    boundAccumulated_.initialise(nTypes, nTypes, true);
    unboundAccumulated_.initialise(nTypes, nTypes, true);
    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            fullHistograms_[{i, j}].initialise(0.0, rdfRange, binWidth);
            boundHistograms_[{i, j}].initialise(0.0, rdfRange, binWidth);
            auto nBins = fullHistograms_[{i, j}].nBins();
            fullAccumulated_[{i, j}].assign(nBins, 0.0);
            boundAccumulated_[{i, j}].assign(nBins, 0.0);
            unboundAccumulated_[{i, j}].assign(nBins, 0.0);
        }

    frameCounts_.clear();
    frameCounts_.resize(nTypes > 0 ? fullHistograms_[{0, 0}].nBins() : 0, 0);

    nFramesAccumulated_ = 0;
    fingerprint_ = "NO_FINGERPRINT";
}

void BeadPartialSet::growRange(double requestedRdfRange)
{
    auto nTypes = nBeadTypes();
    if (nTypes == 0 || requestedRdfRange <= currentRange())
        return;

    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            fullHistograms_[{i, j}].extend(requestedRdfRange);
            boundHistograms_[{i, j}].extend(requestedRdfRange);
            auto nBins = fullHistograms_[{i, j}].nBins();
            fullAccumulated_[{i, j}].resize(nBins, 0.0);
            boundAccumulated_[{i, j}].resize(nBins, 0.0);
            unboundAccumulated_[{i, j}].resize(nBins, 0.0);
        }

    frameCounts_.resize(fullHistograms_[{0, 0}].nBins(), 0);
}

double BeadPartialSet::currentRange() const
{
    return nBeadTypes() > 0 ? fullHistograms_[{0, 0}].maximum() : 0.0;
}

void BeadPartialSet::reset()
{
    auto nTypes = static_cast<int>(beadTypeNames_.size());
    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            fullHistograms_[{i, j}].zeroBins();
            boundHistograms_[{i, j}].zeroBins();
            std::ranges::fill(fullAccumulated_[{i, j}], 0.0);
            std::ranges::fill(boundAccumulated_[{i, j}], 0.0);
            std::ranges::fill(unboundAccumulated_[{i, j}], 0.0);
            std::ranges::fill(partials_[{i, j}].values(), 0.0);
            std::ranges::fill(boundPartials_[{i, j}].values(), 0.0);
            std::ranges::fill(unboundPartials_[{i, j}].values(), 0.0);
        }
    std::ranges::fill(frameCounts_, 0);
    std::ranges::fill(total_.values(), 0.0);
    std::ranges::fill(boundTotal_.values(), 0.0);
    std::ranges::fill(unboundTotal_.values(), 0.0);

    nFramesAccumulated_ = 0;
    fingerprint_ = "NO_FINGERPRINT";
}

int BeadPartialSet::nBeadTypes() const { return static_cast<int>(beadTypeNames_.size()); }

const std::vector<std::string> &BeadPartialSet::beadTypeNames() const { return beadTypeNames_; }

std::optional<int> BeadPartialSet::indexOf(std::string_view beadTypeName) const
{
    auto it = std::find(beadTypeNames_.begin(), beadTypeNames_.end(), beadTypeName);
    if (it == beadTypeNames_.end())
        return {};
    return static_cast<int>(std::distance(beadTypeNames_.begin(), it));
}

void BeadPartialSet::setFingerprint(std::string_view fingerprint) { fingerprint_ = fingerprint; }

std::string_view BeadPartialSet::fingerprint() const { return fingerprint_; }

void BeadPartialSet::incrementFrameCount()
{
    ++nFramesAccumulated_;

    // MuSSIC increments every currently-allocated bin's frame count on every frame processed,
    // regardless of that particular frame's own (possibly smaller) range - rdtraj_cg.F:83-87. This
    // is what makes frameCounts_ reduce exactly to nFramesAccumulated_ for every bin in the common
    // fixed-range case (growRange() never extends frameCounts_ beyond its initial size), while still
    // correctly under-counting bins that were only added to the range partway through the
    // trajectory.
    for (auto &count : frameCounts_)
        ++count;
}

int BeadPartialSet::nFramesAccumulated() const { return nFramesAccumulated_; }

/*
 * Histograms
 */

Histogram1D &BeadPartialSet::fullHistogram(int i, int j) { return fullHistograms_[{i, j}]; }

Histogram1D &BeadPartialSet::boundHistogram(int i, int j) { return boundHistograms_[{i, j}]; }

void BeadPartialSet::zeroFrameHistograms()
{
    auto nTypes = nBeadTypes();
    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            fullHistograms_[{i, j}].zeroBins();
            boundHistograms_[{i, j}].zeroBins();
        }
}

void BeadPartialSet::foldFrameIntoAccumulators(double boxVolume, const std::vector<int> &beadTypePopulations)
{
    auto nTypes = nBeadTypes();
    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            // MuSSIC's "(nr(i)*nr(j))/(boxx*boxy*boxz)" (rdf_cg.F:428) - this frame's own
            // populations/box volume, not a final/fixed value applied across every frame
            auto normFactor = (static_cast<double>(beadTypePopulations[i]) * beadTypePopulations[j]) / boxVolume;

            const auto &fullBins = fullHistograms_[{i, j}].bins();
            const auto &boundBins = boundHistograms_[{i, j}].bins();
            auto &fullAcc = fullAccumulated_[{i, j}];
            auto &boundAcc = boundAccumulated_[{i, j}];
            auto &unboundAcc = unboundAccumulated_[{i, j}];

            for (std::size_t n = 0; n < fullBins.size(); ++n)
            {
                fullAcc[n] += fullBins[n] / normFactor;
                boundAcc[n] += boundBins[n] / normFactor;
                // Derived from the already-folded persistent arrays, matching MuSSIC's own order of
                // operations exactly (rdf_cg.F:434), not from this frame's raw counts directly
                unboundAcc[n] = fullAcc[n] - boundAcc[n];
            }
        }
}

/*
 * Partials
 */

Data1D &BeadPartialSet::partial(int i, int j) { return partials_[{i, j}]; }
const Data1D &BeadPartialSet::partial(int i, int j) const { return partials_[{i, j}]; }

Data1D &BeadPartialSet::unboundPartial(int i, int j) { return unboundPartials_[{i, j}]; }
const Data1D &BeadPartialSet::unboundPartial(int i, int j) const { return unboundPartials_[{i, j}]; }

Data1D &BeadPartialSet::boundPartial(int i, int j) { return boundPartials_[{i, j}]; }
const Data1D &BeadPartialSet::boundPartial(int i, int j) const { return boundPartials_[{i, j}]; }

Data1D &BeadPartialSet::total() { return total_; }
const Data1D &BeadPartialSet::total() const { return total_; }

Data1D &BeadPartialSet::boundTotal() { return boundTotal_; }
const Data1D &BeadPartialSet::boundTotal() const { return boundTotal_; }

Data1D &BeadPartialSet::unboundTotal() { return unboundTotal_; }
const Data1D &BeadPartialSet::unboundTotal() const { return unboundTotal_; }

/*
 * Manipulation
 */

// Apply the remaining (shell-volume / per-bin frame-count) normalisation to an already
// density-normalised, cross-frame-accumulated array (MuSSIC's form_partial_cg.F:38-51)
void BeadPartialSet::calculateRDFFromAccumulated(Data1D &destination, const std::vector<double> &accumulated,
                                                 double binWidth, double selfFactor,
                                                 const std::vector<long int> &frameCounts)
{
    destination.clear();

    double shellVolume, r = 0.5 * binWidth, lowerShellLimit = 0.0;
    for (std::size_t n = 0; n < accumulated.size(); ++n)
    {
        shellVolume = (4.0 / 3.0) * PI * (pow(lowerShellLimit + binWidth, 3.0) - pow(lowerShellLimit, 3.0));

        auto frames = n < frameCounts.size() ? frameCounts[n] : 0;
        auto multiplier = selfFactor / static_cast<double>(std::max<long int>(frames, 1));

        destination.addPoint(r, accumulated[n] * (multiplier / shellVolume));

        r += binWidth;
        lowerShellLimit += binWidth;
    }
}

// Form partials (g(r)) from the persistent density-normalised accumulators
void BeadPartialSet::formPartials(const std::vector<int> &beadTypePopulations)
{
    beadTypePopulations_ = beadTypePopulations;

    auto nTypes = nBeadTypes();
    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            // selfFactor is the standard self/cross (2-delta_ij) factor; the division by how many
            // frames actually contributed to each bin (not a single flat frame count) is applied
            // per-bin inside calculateRDFFromAccumulated() - see its comment and the class-level
            // comment on why density normalisation happens per-frame (foldFrameIntoAccumulators())
            // rather than once here. In the common fixed-range case this reduces exactly to the
            // previous flat-nFramesAccumulated_ behaviour (see incrementFrameCount()).
            auto selfFactor = (i == j ? 2.0 : 1.0);
            auto binWidth = fullHistograms_[{i, j}].binWidth();
            calculateRDFFromAccumulated(partials_[{i, j}], fullAccumulated_[{i, j}], binWidth, selfFactor, frameCounts_);
            calculateRDFFromAccumulated(boundPartials_[{i, j}], boundAccumulated_[{i, j}], binWidth, selfFactor,
                                        frameCounts_);
            calculateRDFFromAccumulated(unboundPartials_[{i, j}], unboundAccumulated_[{i, j}], binWidth, selfFactor,
                                        frameCounts_);
        }
}

// Sum partials into totals, weighted by supplied per-bead-type concentration fractions
void BeadPartialSet::formTotals(const std::vector<double> &beadTypeFractions)
{
    auto nTypes = nBeadTypes();
    if (nTypes == 0)
    {
        total_.clear();
        boundTotal_.clear();
        unboundTotal_.clear();
        return;
    }

    total_.initialise(partials_[{0, 0}]);
    boundTotal_.initialise(partials_[{0, 0}]);
    unboundTotal_.initialise(partials_[{0, 0}]);
    std::ranges::fill(total_.values(), 0.0);
    std::ranges::fill(boundTotal_.values(), 0.0);
    std::ranges::fill(unboundTotal_.values(), 0.0);

    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            auto factor = beadTypeFractions[i] * beadTypeFractions[j] * (i == j ? 1.0 : 2.0);
            auto &full = partials_[{i, j}].values();
            auto &bound = boundPartials_[{i, j}].values();
            auto &unbound = unboundPartials_[{i, j}].values();
            for (auto n = 0; n < total_.nValues(); ++n)
            {
                total_.value(n) += factor * full[n];
                boundTotal_.value(n) += factor * bound[n];
                unboundTotal_.value(n) += factor * unbound[n];
            }
        }
}

// Sum partials into totals directly (factor=1) - see header comment
void BeadPartialSet::formTotalsPreWeighted()
{
    auto nTypes = nBeadTypes();
    if (nTypes == 0)
    {
        total_.clear();
        boundTotal_.clear();
        unboundTotal_.clear();
        return;
    }

    total_.initialise(partials_[{0, 0}]);
    boundTotal_.initialise(partials_[{0, 0}]);
    unboundTotal_.initialise(partials_[{0, 0}]);
    std::ranges::fill(total_.values(), 0.0);
    std::ranges::fill(boundTotal_.values(), 0.0);
    std::ranges::fill(unboundTotal_.values(), 0.0);

    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            auto &full = partials_[{i, j}].values();
            auto &bound = boundPartials_[{i, j}].values();
            auto &unbound = unboundPartials_[{i, j}].values();
            for (auto n = 0; n < total_.nValues(); ++n)
            {
                total_.value(n) += full[n];
                boundTotal_.value(n) += bound[n];
                unboundTotal_.value(n) += unbound[n];
            }
        }
}

const std::vector<int> &BeadPartialSet::beadTypePopulations() const { return beadTypePopulations_; }

int BeadPartialSet::totalBeadPopulation() const
{
    return std::accumulate(beadTypePopulations_.begin(), beadTypePopulations_.end(), 0);
}

bool BeadPartialSet::addPartials(const BeadPartialSet &source, double weighting)
{
    auto sourceNTypes = source.nBeadTypes();
    for (auto sourceI = 0; sourceI < sourceNTypes; ++sourceI)
    {
        auto localI = indexOf(source.beadTypeNames()[sourceI]);
        if (!localI)
            return Messenger::error("BeadPartialSet::addPartials - bead type '{}' not present in this set.\n",
                                    source.beadTypeNames()[sourceI]);

        // Accumulate (unweighted) bead-type populations - these are raw instance counts, not
        // densities, so combining several Configurations' results means summing them directly
        // rather than applying the density-weighted "weighting" factor used for the partials below
        beadTypePopulations_[*localI] += source.beadTypePopulations()[sourceI];

        for (auto sourceJ = sourceI; sourceJ < sourceNTypes; ++sourceJ)
        {
            auto localJ = indexOf(source.beadTypeNames()[sourceJ]);
            if (!localJ)
                return Messenger::error("BeadPartialSet::addPartials - bead type '{}' not present in this set.\n",
                                        source.beadTypeNames()[sourceJ]);

            auto lo = std::min(*localI, *localJ), hi = std::max(*localI, *localJ);
            Interpolator::addInterpolated(source.partial(sourceI, sourceJ), partials_[{lo, hi}], weighting);
            Interpolator::addInterpolated(source.boundPartial(sourceI, sourceJ), boundPartials_[{lo, hi}], weighting);
            Interpolator::addInterpolated(source.unboundPartial(sourceI, sourceJ), unboundPartials_[{lo, hi}], weighting);
        }
    }

    Interpolator::addInterpolated(source.total(), total_, weighting);
    Interpolator::addInterpolated(source.boundTotal(), boundTotal_, weighting);
    Interpolator::addInterpolated(source.unboundTotal(), unboundTotal_, weighting);

    return true;
}

/*
 * Searchers
 */

OptionalReferenceWrapper<const Data1D> BeadPartialSet::searchData1D(std::string_view tag) const
{
    auto fullIt = std::find_if(partials_.begin(), partials_.end(), [tag](const auto &data) { return data.tag() == tag; });
    if (fullIt != partials_.end())
        return *fullIt;
    auto boundIt =
        std::find_if(boundPartials_.begin(), boundPartials_.end(), [tag](const auto &data) { return data.tag() == tag; });
    if (boundIt != boundPartials_.end())
        return *boundIt;
    auto unboundIt =
        std::find_if(unboundPartials_.begin(), unboundPartials_.end(), [tag](const auto &data) { return data.tag() == tag; });
    if (unboundIt != unboundPartials_.end())
        return *unboundIt;
    if (total_.tag() == tag)
        return total_;
    if (boundTotal_.tag() == tag)
        return boundTotal_;
    if (unboundTotal_.tag() == tag)
        return unboundTotal_;
    return {};
}

/*
 * Serialisation
 */

bool BeadPartialSet::serialise(LineParser &parser) const
{
    if (!parser.writeLineF("'{}'\n", fingerprint_))
        return false;

    auto nTypes = nBeadTypes();
    if (!parser.writeLineF("{}\n", nTypes))
        return false;
    for (auto &name : beadTypeNames_)
        if (!parser.writeLineF("'{}'\n", name))
            return false;

    if (!parser.writeLineF("{}\n", nFramesAccumulated_))
        return false;

    if (!parser.writeLineF("{}\n", frameCounts_.size()))
        return false;
    for (auto count : frameCounts_)
        if (!parser.writeLineF("{}\n", count))
            return false;

    // Instances created via setUpPartials() alone (e.g. CGSQModule's "UnweightedSQ",
    // CGNeutronSQModule's "WeightedSQ" - derived partial sets with no raw histogram accumulation
    // of their own, see setUpPartials() class comment) never allocate
    // fullHistograms_/boundHistograms_/the accumulators at all; only instances set up via the full
    // setUp() (CGGRModule's own persistent accumulator) do. Record which case this is so
    // deserialise() doesn't try to index into arrays that were never sized.
    auto hasHistograms = fullHistograms_.nRows() == nTypes;
    if (!parser.writeLineF("{}\n", DissolveSys::btoa(hasHistograms)))
        return false;

    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            if (hasHistograms)
            {
                if (!fullHistograms_[{i, j}].serialise(parser))
                    return false;
                if (!boundHistograms_[{i, j}].serialise(parser))
                    return false;
                if (!GenericItemSerialiser::serialise<std::vector<double>>(fullAccumulated_[{i, j}], parser))
                    return false;
                if (!GenericItemSerialiser::serialise<std::vector<double>>(boundAccumulated_[{i, j}], parser))
                    return false;
                if (!GenericItemSerialiser::serialise<std::vector<double>>(unboundAccumulated_[{i, j}], parser))
                    return false;
            }
            if (!partials_[{i, j}].serialise(parser))
                return false;
            if (!boundPartials_[{i, j}].serialise(parser))
                return false;
            if (!unboundPartials_[{i, j}].serialise(parser))
                return false;
        }

    if (!total_.serialise(parser))
        return false;
    if (!boundTotal_.serialise(parser))
        return false;
    if (!unboundTotal_.serialise(parser))
        return false;

    if (!parser.writeLineF("{}\n", beadTypePopulations_.size()))
        return false;
    for (auto population : beadTypePopulations_)
        if (!parser.writeLineF("{}\n", population))
            return false;

    return true;
}

bool BeadPartialSet::deserialise(LineParser &parser)
{
    if (parser.getArgsDelim(LineParser::Defaults) != LineParser::Success)
        return false;
    fingerprint_ = parser.argsv(0);

    if (parser.getArgsDelim(LineParser::Defaults) != LineParser::Success)
        return false;
    auto nTypes = parser.argi(0);

    beadTypeNames_.clear();
    beadTypeNames_.reserve(nTypes);
    for (auto n = 0; n < nTypes; ++n)
    {
        if (parser.getArgsDelim(LineParser::Defaults) != LineParser::Success)
            return false;
        beadTypeNames_.emplace_back(parser.argsv(0));
    }

    if (parser.getArgsDelim(LineParser::Defaults) != LineParser::Success)
        return false;
    nFramesAccumulated_ = parser.argi(0);

    if (parser.getArgsDelim(LineParser::Defaults) != LineParser::Success)
        return false;
    frameCounts_.clear();
    frameCounts_.resize(parser.argi(0));
    for (auto &count : frameCounts_)
    {
        if (parser.getArgsDelim(LineParser::Defaults) != LineParser::Success)
            return false;
        count = parser.argli(0);
    }

    // setUpPartials() resets fingerprint_/nFramesAccumulated_ to their "empty" defaults - restore
    // the real deserialised values immediately afterwards
    auto realFingerprint = fingerprint_;
    auto realNFramesAccumulated = nFramesAccumulated_;
    setUpPartials(beadTypeNames_);
    fingerprint_ = realFingerprint;
    nFramesAccumulated_ = realNFramesAccumulated;

    if (parser.getArgsDelim(LineParser::Defaults) != LineParser::Success)
        return false;
    auto hasHistograms = parser.argb(0);

    if (hasHistograms)
    {
        fullHistograms_.initialise(nTypes, nTypes, true);
        boundHistograms_.initialise(nTypes, nTypes, true);
        fullAccumulated_.initialise(nTypes, nTypes, true);
        boundAccumulated_.initialise(nTypes, nTypes, true);
        unboundAccumulated_.initialise(nTypes, nTypes, true);
    }

    for (auto i = 0; i < nTypes; ++i)
        for (auto j = i; j < nTypes; ++j)
        {
            if (hasHistograms)
            {
                if (!fullHistograms_[{i, j}].deserialise(parser))
                    return false;
                if (!boundHistograms_[{i, j}].deserialise(parser))
                    return false;
                if (!GenericItemDeserialiser::deserialise<std::vector<double>>(fullAccumulated_[{i, j}], parser))
                    return false;
                if (!GenericItemDeserialiser::deserialise<std::vector<double>>(boundAccumulated_[{i, j}], parser))
                    return false;
                if (!GenericItemDeserialiser::deserialise<std::vector<double>>(unboundAccumulated_[{i, j}], parser))
                    return false;
            }
            if (!partials_[{i, j}].deserialise(parser))
                return false;
            if (!boundPartials_[{i, j}].deserialise(parser))
                return false;
            if (!unboundPartials_[{i, j}].deserialise(parser))
                return false;
        }

    if (!total_.deserialise(parser))
        return false;
    if (!boundTotal_.deserialise(parser))
        return false;
    if (!unboundTotal_.deserialise(parser))
        return false;

    if (parser.getArgsDelim(LineParser::Defaults) != LineParser::Success)
        return false;
    beadTypePopulations_.clear();
    beadTypePopulations_.resize(parser.argi(0));
    for (auto &population : beadTypePopulations_)
    {
        if (parser.getArgsDelim(LineParser::Defaults) != LineParser::Success)
            return false;
        population = parser.argi(0);
    }

    return true;
}
