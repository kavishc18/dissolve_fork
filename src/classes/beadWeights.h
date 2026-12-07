// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "classes/beadType.h"
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// Forward Declarations
class IsotopeSample;

#include "templates/array2D.h"

// BeadWeights
//
// Bead-type-pair neutron scattering weighting matrix, analogous to NeutronWeights
// (src/classes/neutronWeights.h) but materially simpler: bead effective scattering lengths are
// precomputed per BeadType (see BeadType::calculateEffectiveScatteringLength), so this class only
// needs to combine them with bead-type concentrations into the Faber-Ziman-style pair weight
// c_i*c_j*b_i*b_j*(2-delta_ij) (c.f. MuSSIC's weight1(i,j), docs/ai-context/MUSIC_NOTES.md section 1).
class BeadWeights
{
    public:
    BeadWeights() = default;
    ~BeadWeights() = default;

    /*
     * Construction
     */
    private:
    // Bead types and their fractional concentrations
    std::vector<std::pair<std::shared_ptr<BeadType>, double>> beadTypes_;

    public:
    // Clear contents
    void clear();
    // Add a bead type with its fractional concentration
    void addBeadType(std::shared_ptr<BeadType> beadType, double fraction);
    // Return number of bead types
    int nBeadTypes() const;
    // Return the i-th bead type
    const std::shared_ptr<BeadType> &beadType(int i) const;
    // Return the i-th bead type's fractional concentration
    double fraction(int i) const;
    // Return the names of all bead types, in order
    std::vector<std::string> beadTypeNames() const;
    // Return the concentration-weighted average number of atoms per bead (stands in for Soper's
    // N_A normalisation in MuSSIC's CG cross-section formula - see
    // docs/ai-context/MUSIC_NOTES.md section 1 "CG physics", avg_noa_bead in neutronsq_cg.F)
    double averageAtomsPerBead() const;

    /*
     * Weights
     */
    private:
    // Full pair weighting matrix: weight(i,j) = c_i * c_j * b_i * b_j * (2 - delta_ij)
    Array2D<double> weights_;

    public:
    // (Re)calculate the weighting matrix from current bead type / concentration data
    void calculateWeights();
    // Return full weighting for bead types i and j
    double weight(int i, int j) const;
    // Return full weights matrix
    const Array2D<double> &weights() const;

    /*
     * Isotope Mixing (Slice 8)
     *
     * Recomputes each bead type's effective scattering length and self-scattering weight for the
     * supplied isotope sample (isotope-mixing fractions + exchangeable-atom pooling,
     * neutronsq_cg.F:59-366 - see docs/ai-context/MUSIC_NOTES.md/DECISION_LOG.md Slice 8 entry), then
     * recalculates the pair-weighting matrix from the newly-recomputed effective lengths. Mutates
     * the constituent BeadType objects' effectiveScatteringLength_/selfScatteringWeight_ directly
     * (overwriting whatever calculateEffectiveScatteringLength()/calculateSelfScatteringWeight()
     * previously computed) rather than keeping a separate per-sample snapshot - callers that need
     * more than one sample's results simultaneously should reconstruct fresh BeadType/BeadWeights
     * per sample, matching how every other slice's tests already set bead types up from scratch.
     *
     * This does NOT compute the intramolecular (bound-pair) weighting adjustment MuSSIC's
     * intra_weight/deut_flag/iso_fraction system applies (neutronsq_cg.F:406-533) - that requires
     * per-Species population/composition context this class doesn't have, and is handled
     * separately (see BeadIntramolecularWeights, Slice 9).
     */
    public:
    // Recalculate effective scattering lengths, self-scattering weights, and pair weights for the
    // given isotope sample. beadTypePopulations must be aligned with the order bead types were
    // added via addBeadType() (same convention as CGGRModule's/BeadPartialSet's population
    // vectors). rawScatteringLength must return each AtomType's un-substituted bound coherent
    // scattering length, in the same units/convention used to originally construct the bead types.
    void applyIsotopeSample(const IsotopeSample &sample, const std::vector<int> &beadTypePopulations,
                            const std::function<double(const std::shared_ptr<AtomType> &)> &rawScatteringLength);

    /*
     * Intramolecular Isotope Mixing (Slice 9)
     *
     * MuSSIC weights intramolecular (bound-pair) bead-bead terms completely separately from
     * unbound/total pair terms whenever a Species carries a partially (not fully) isotope-labelled
     * bead: rather than independently mixing every atom instance, it treats the Species population
     * as a binary mixture of wholly-"natural" and wholly-"labelled" molecules
     * (iso_fraction/deut_flag, initialize_cg.F:308-379, neutronsq_cg.F:406-533) - see
     * docs/ai-context/DECISION_LOG.md Slice 9 entry. When no Species in the system has such a
     * partially-labelled bead, this reduces exactly to the same temp(i)*temp(j) product already
     * used for unbound pairs (confirmed directly from source) - which is why
     * intramolecularWeights_ defaults to a copy of weights_ in calculateWeights()/
     * applyIsotopeSample() and every pre-Slice-9 test continues to pass unchanged without calling
     * anything below.
     */
    public:
    // One Species' bead composition, for intramolecular-weighting purposes: the sequence of bead
    // types (by index into this BeadWeights' own bead-type list, in the same order as
    // addBeadType()) making up one molecule of this species, and how many molecules of it are
    // present (MuSSIC's model_type(i,.) and nmol(i), respectively)
    struct SpeciesBeadSequence
    {
        std::vector<int> beadTypeIndices;
        int population{0};
    };

    // Recalculate the intramolecular (bound-pair) weighting matrix for the given isotope sample.
    // Must be called AFTER applyIsotopeSample() for the SAME sample - uses each bead type's
    // already-recomputed effectiveScatteringLength() as MuSSIC's blended/pooled temp(i).
    void applyIntramolecularIsotopeSample(const IsotopeSample &sample, const std::vector<SpeciesBeadSequence> &species,
                                          const std::function<double(const std::shared_ptr<AtomType> &)> &rawScatteringLength);
    // Return intramolecular (bound-pair) weighting for bead types i and j (ci*cj*(2-dij) already
    // baked in, same convention as weight())
    double intramolecularWeight(int i, int j) const;
    // Return full intramolecular weights matrix
    const Array2D<double> &intramolecularWeights() const;

    private:
    // Intramolecular (bound-pair) weighting matrix - defaults to a copy of weights_ (see class
    // comment above) until applyIntramolecularIsotopeSample() overrides it
    Array2D<double> intramolecularWeights_;
};
