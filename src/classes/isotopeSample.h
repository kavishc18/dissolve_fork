// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "classes/atomType.h"
#include <map>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <utility>

// IsotopeSample
//
// One MuSSIC "isotopologue sample" (the deu_step loop in neutronsq_cg.F/neutronsq.F, defined by
// the input file's "isotopologues:" block, getdata.F:176-192) - a named H/D-contrast-variation
// scenario in which zero or more AtomTypes have part of their population substituted for a single,
// system-wide alternate scattering length.
//
// Deliberately narrower than, and NOT built on, Dissolve's own Isotopologue/Isotopologues system
// (which assigns an independent, fully-specified isotope to every AtomType per Species): MuSSIC
// supports exactly ONE alternate scattering length for the whole system (bc(ntypes+1)), with each
// AtomType independently assigned a (natural, isotope) population-fraction split of it that must
// sum to 1.0 (neutronsq_cg.F:113-121). Forcing this into Dissolve's more general per-Species
// Isotopologue machinery would be a worse fit than representing MuSSIC's actual (narrower)
// mechanism directly - see docs/ai-context/DECISION_LOG.md Slice 8 entry.
class IsotopeSample
{
    public:
    IsotopeSample() = default;

    /*
     * Definition
     */
    private:
    // Sample/label name (MuSSIC's text2(deu_step) - used only for identification/output naming,
    // not for any calculation)
    std::string name_;
    // Alternate (isotope-substituted) scattering length shared by every mixed AtomType (MuSSIC's
    // bc(ntypes+1), read once for the whole system in getdata.F:153-154). Same units/convention as
    // every other bead/atom scattering length in this port (raw fm; the x0.1 Dissolve-internal
    // conversion is the caller's responsibility, as with BeadType's other scattering length inputs).
    double alternateScatteringLength_{0.0};
    // Per-AtomType (natural, isotope) population fractions; natural+isotope must equal 1.0 for
    // every entry that is set (mirrors MuSSIC's hard validation, neutronsq_cg.F:115-121). AtomTypes
    // absent from this map are treated as fully natural (natural=1, isotope=0), i.e. untouched by
    // this sample.
    std::map<AtomType *, std::pair<double, double>> fractions_;
    // AtomTypes whose scattering length should be pooled to one shared system-wide average rather
    // than treated as two discrete sub-populations (MuSSIC's ex(i) flag, set from the
    // "exchangeable_atoms:" input block and applied in neutronsq_cg.F:131-159)
    std::set<AtomType *> exchangeableTypes_;

    public:
    // Set sample/label name
    void setName(std::string_view name);
    // Return sample/label name
    std::string_view name() const;
    // Set alternate (isotope-substituted) scattering length
    void setAlternateScatteringLength(double b);
    // Return alternate (isotope-substituted) scattering length
    double alternateScatteringLength() const;
    // Set the (natural, isotope) population fraction for an AtomType (must sum to 1.0)
    void setFraction(const std::shared_ptr<AtomType> &atomType, double natural, double isotope);
    // Return the natural-population fraction for an AtomType (1.0 if not set, i.e. untouched by
    // this sample)
    double naturalFraction(const std::shared_ptr<AtomType> &atomType) const;
    // Return the isotope-population fraction for an AtomType (0.0 if not set, i.e. untouched by
    // this sample)
    double isotopeFraction(const std::shared_ptr<AtomType> &atomType) const;
    // Flag an AtomType as exchangeable (pooled rather than split into sub-populations)
    void setExchangeable(const std::shared_ptr<AtomType> &atomType, bool exchangeable);
    // Return whether an AtomType is flagged exchangeable
    bool isExchangeable(const std::shared_ptr<AtomType> &atomType) const;
};
