// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "math/data1D.h"
#include "math/histogram1D.h"
#include "templates/array2D.h"
#include "templates/optionalRef.h"
#include <optional>
#include <string>
#include <vector>

// Forward Declarations
class LineParser;

// Set of bead-bead partials (g(r)-style), analogous to PartialSet but keyed by coarse-grained
// bead-type name instead of AtomTypeMix. See docs/ai-context/GAP_ANALYSIS.md ("the core tension")
// and docs/ai-context/MIGRATION_DESIGN.md (Increment 2) for why this is a parallel class rather than
// a reuse of PartialSet: bead types have no backing AtomType/element, so PartialSet's hard
// dependency on AtomTypeMix doesn't fit.
//
// Unlike PartialSet (which recomputes a fresh single-frame snapshot each time and relies on a
// separate historical-averaging step for multi-frame statistics), BeadPartialSet accumulates
// DENSITY-NORMALISED histogram contributions across every frame it is given before applying the
// remaining (shell-volume/frame-count) normalisation once - this mirrors MuSSIC's own approach
// (rdf_cg.F:427-434 folds each frame's raw counts into a persistent running sum using THAT frame's
// own bead-type populations/box volume, then form_partial_cg.F applies shell-volume and frame-count
// division once at the end) rather than Dissolve's GRModule scheme of averaging N independently-
// normalised snapshots. This is a deliberate, logged difference, not an oversight (DECISION_LOG.md).
//
// Per-frame (not once-at-the-end) density normalisation matters whenever the box volume can change
// between frames (MuSSIC's "ensemble: NPT" - see DECISION_LOG.md NPT entry): fullHistograms_/
// boundHistograms_/unboundHistograms_ hold ONLY the current frame's raw bin counts (zeroed every
// frame by zeroFrameHistograms()), and foldFrameIntoAccumulators() folds that frame's counts into
// the persistent fullAccumulated_/boundAccumulated_/unboundAccumulated_ arrays using that frame's
// own populations/box volume, before the histograms are zeroed again for the next frame. For a
// fixed-box trajectory this is mathematically identical to normalising once at the end (division by
// a constant divisor distributes linearly over a sum), so every pre-NPT test continues to pass
// unchanged.
class BeadPartialSet
{
    public:
    BeadPartialSet() = default;
    ~BeadPartialSet() = default;

    /*
     * Bead Types
     */
    private:
    // Ordered list of distinct bead-type names used to index all matrices below
    std::vector<std::string> beadTypeNames_;
    // Fingerprint for these partials (e.g. reflecting Configuration contentsVersion at last accumulation)
    std::string fingerprint_{"NO_FINGERPRINT"};
    // Number of frames accumulated into the current histogram data
    int nFramesAccumulated_{0};
    // Per-bin count of how many frames have contributed to that bin's accumulated histogram counts
    // (MuSSIC's frame(k), rdtraj_cg.F:83-87) - every bin currently allocated is incremented once per
    // frame processed regardless of that frame's own range, which is what makes this reduce exactly
    // to nFramesAccumulated_ for every bin in the common fixed-range case (see growRange()/
    // incrementFrameCount()). Only meaningfully diverges from nFramesAccumulated_ for bins added
    // partway through a growing-box trajectory.
    std::vector<long int> frameCounts_;

    public:
    // Set up partial/histogram arrays for the supplied (ordered) list of bead-type names
    void setUp(std::vector<std::string> beadTypeNames, double rdfRange, double binWidth);
    // Grow the histogram range if the requested range exceeds the current one, preserving all
    // already-accumulated bin counts (MuSSIC's NPT-equivalent "ensemble: NPT" behaviour, where the
    // bead-bead cutoff is re-derived from the box every frame and max_binr only ever grows,
    // rdtraj_cg.F:63-89 - see docs/ai-context/DECISION_LOG.md NPT entry). Does nothing if
    // requestedRdfRange does not exceed the current range (including the common fixed-box case,
    // where this is a no-op on every frame after the first).
    void growRange(double requestedRdfRange);
    // Return the current histogram range (Angstroms) - 0.0 if not yet set up
    double currentRange() const;
    // Set up partial arrays only (no histograms) - for partial sets derived from another
    // BeadPartialSet by transformation (e.g. g(r) -> S(Q)) rather than by direct binning
    void setUpPartials(std::vector<std::string> beadTypeNames);
    // Reset histograms and accumulated frame count, retaining bead-type list
    void reset();
    // Return number of bead types used to generate matrices
    int nBeadTypes() const;
    // Return bead-type names
    const std::vector<std::string> &beadTypeNames() const;
    // Return index of named bead type, if present
    std::optional<int> indexOf(std::string_view beadTypeName) const;
    // Set new fingerprint
    void setFingerprint(std::string_view fingerprint);
    // Return fingerprint of partials
    std::string_view fingerprint() const;
    // Increment the accumulated frame counter and per-bin frame counts (call once per frame binned,
    // alongside foldFrameIntoAccumulators())
    void incrementFrameCount();
    // Return number of frames accumulated so far
    int nFramesAccumulated() const;

    /*
     * Histograms
     *
     * fullHistograms_/boundHistograms_/unboundHistograms_ hold ONLY the CURRENT frame's raw bin
     * counts - see class comment above. Callers (CGGRModule) must call zeroFrameHistograms() before
     * binning each frame's pairs, bin that frame's pairs as normal, then call
     * foldFrameIntoAccumulators() (and incrementFrameCount()) before the next frame's
     * zeroFrameHistograms() call.
     */
    private:
    // Per-frame scratch histograms for full (all pairs) bead-bead distances
    Array2D<Histogram1D> fullHistograms_;
    // Per-frame scratch histograms for bound (intramolecular, same-molecule) bead-bead distances
    Array2D<Histogram1D> boundHistograms_;
    // Persistent density-normalised running sums - see class comment above. There is no per-frame
    // scratch histogram for unbound: it is always derived as full-bound from the already-folded
    // persistent accumulators (foldFrameIntoAccumulators()), matching MuSSIC's own order of
    // operations exactly (rdf_cg.F:434) rather than being binned into directly.
    Array2D<std::vector<double>> fullAccumulated_, boundAccumulated_, unboundAccumulated_;

    public:
    // Return full (per-frame scratch) histogram specified
    Histogram1D &fullHistogram(int i, int j);
    // Return bound (per-frame scratch) histogram specified
    Histogram1D &boundHistogram(int i, int j);
    // Zero the per-frame scratch histograms ready for a new frame's pairs to be binned - call once
    // per frame, after any growRange() call, before binning
    void zeroFrameHistograms();
    // Fold this frame's raw (per-frame scratch) histogram counts into the persistent, density-
    // normalised accumulators, using this frame's own bead-type populations and box volume
    // (MuSSIC's rdf_cg.F:427-434) - call once per frame, after binning this frame's pairs. Also
    // derives the unbound accumulator as full-bound, using the already-folded persistent arrays
    // (matching MuSSIC's own order of operations exactly, not derived from raw per-frame counts).
    void foldFrameIntoAccumulators(double boxVolume, const std::vector<int> &beadTypePopulations);

    /*
     * Partials
     */
    private:
    // Full bead-bead partial g(r)
    Array2D<Data1D> partials_;
    // Bound (intramolecular) bead-bead partial g(r)
    Array2D<Data1D> boundPartials_;
    // Unbound (intermolecular) bead-bead partial g(r)
    Array2D<Data1D> unboundPartials_;
    // Total functions
    Data1D total_, boundTotal_, unboundTotal_;

    public:
    // Return full bead-bead partial specified
    Data1D &partial(int i, int j);
    const Data1D &partial(int i, int j) const;
    // Return bead-bead partial for unbound (intermolecular) pairs
    Data1D &unboundPartial(int i, int j);
    const Data1D &unboundPartial(int i, int j) const;
    // Return bead-bead partial for bound (intramolecular) pairs
    Data1D &boundPartial(int i, int j);
    const Data1D &boundPartial(int i, int j) const;
    // Return total function
    Data1D &total();
    const Data1D &total() const;
    // Return total bound function
    Data1D &boundTotal();
    const Data1D &boundTotal() const;
    // Return total unbound function
    Data1D &unboundTotal();
    const Data1D &unboundTotal() const;

    /*
     * Manipulation
     */
    private:
    // Apply the remaining (shell-volume / per-bin frame-count) normalisation to an already density-
    // normalised, cross-frame-accumulated array - MuSSIC's form_partial_cg.F:38-51, the step that
    // happens AFTER foldFrameIntoAccumulators() has already applied the per-frame density
    // normalisation (rdf_cg.F:427-434)
    static void calculateRDFFromAccumulated(Data1D &destination, const std::vector<double> &accumulated,
                                            double binWidth, double selfFactor, const std::vector<long int> &frameCounts);

    public:
    // Form partials (g(r)) from the persistent density-normalised accumulators, applying the
    // remaining shell-volume/per-bin-frame-count normalisation (density normalisation itself now
    // happens per-frame in foldFrameIntoAccumulators(), not here - see class comment above).
    // beadTypePopulations is recorded for later use (formTotals()/totalBeadPopulation()).
    void formPartials(const std::vector<int> &beadTypePopulations);
    // Sum partials into totals, weighted by the supplied per-bead-type concentration fractions
    void formTotals(const std::vector<double> &beadTypeFractions);
    // Sum partials into totals directly (factor=1 for every stored i<=j entry), for use when the
    // partials already have concentration/weighting factors baked in (e.g. CGNeutronSQModule,
    // which pre-applies BeadWeights::weight(i,j) - itself already c_i*c_j*(2-delta_ij)-weighted -
    // to each partial before calling this). Mirrors PartialSet::formTotals(false) exactly.
    void formTotalsPreWeighted();
    // Return per-bead-type populations recorded at the last formPartials() call
    const std::vector<int> &beadTypePopulations() const;
    // Return total bead population (sum over all types) recorded at the last formPartials() call
    int totalBeadPopulation() const;
    // Add in (interpolated, weighted) partials/totals from another BeadPartialSet, matched by bead
    // type NAME (not index - the two sets' bead-type orderings need not match) - mirrors
    // PartialSet::addPartials() exactly, for combining several Configurations' already-normalised
    // g(r)/S(Q) into one (multi-config summing, CGGRModule - see docs/ai-context/DECISION_LOG.md).
    // Every bead type present in source must also be present in this set (by name); extra bead
    // types in this set that aren't in source are left untouched.
    bool addPartials(const BeadPartialSet &source, double weighting);

    private:
    // Per-bead-type populations, recorded by the last formPartials() call
    std::vector<int> beadTypePopulations_;

    /*
     * Searchers
     */
    public:
    // Return Data1D with specified tag, if it exists (supports the GenericList "//"-path lookup
    // convention used by DissolveSystemTest::checkData1D - see src/items/searchers.cpp)
    OptionalReferenceWrapper<const Data1D> searchData1D(std::string_view tag) const;

    /*
     * Serialisation
     *
     * Unlike PartialSet (which only needs to persist its derived output - PartialSet recomputes a
     * fresh single-frame snapshot every time, so has no genuine cross-frame state), BeadPartialSet
     * has real cross-frame accumulator state (fullAccumulated_/boundAccumulated_/
     * unboundAccumulated_, frameCounts_, nFramesAccumulated_) that MUST survive a restart file
     * save/load cycle - without it, resuming a simulation from a restart file would silently lose
     * every frame accumulated before the restart was written, producing wrong (under-accumulated)
     * results from that point on rather than erroring. fullHistograms_/boundHistograms_ are also
     * serialised (via Histogram1D's own serialise()/deserialise(), which persists only
     * minimum_/maximum_/binWidth_, not their per-frame-scratch bin counts - exactly what's needed to
     * restore range/binWidth immediately post-restart, see zeroFrameHistograms()/growRange()).
     */
    public:
    // Read data through specified LineParser
    bool deserialise(LineParser &parser);
    // Write data through specified LineParser
    bool serialise(LineParser &parser) const;
};
