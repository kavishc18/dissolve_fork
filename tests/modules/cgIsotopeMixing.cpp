// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/atomType.h"
#include "classes/beadWeights.h"
#include "classes/isotopeSample.h"
#include "modules/cgNeutronSQ/cgNeutronSQ.h"
#include "tests/testData.h"
#include <gtest/gtest.h>
#include <map>
#include <memory>

namespace UnitTest
{
class CGIsotopeMixingTest : public ::testing::Test
{
    protected:
    DissolveSystemTest systemTest;
};

// Slice 8 - isotope-mixed bead self-scattering + exchangeable-atom pooling (MuSSIC's "isotopologue
// sample" / deu_step mechanism, neutronsq_cg.F:59-366 - see docs/ai-context/MUSIC_NOTES.md/
// DECISION_LOG.md Slice 8 entry).
//
// Validates against a dedicated MuSSIC reference run on a "monomer gas" system (every molecule is
// a single bead BA = 3xAT1, no second bead type and no intramolecular bonds at all -
// tests/music-reference/cg_isotope_mix_monomer/) - deliberately isolates isotope-mixing's effect on
// the self/single-bead scattering term and the (trivial, single-type) unbound pair term from the
// SEPARATE intramolecular cross-term mixing mechanism (iso_fraction/deut_flag, Slice 9): with only
// one bead per molecule, MuSSIC's own "weighted S(Q)-intra" column is identically zero (confirmed in
// tests/music-reference/cg_isotope_mix_monomer/H-CG-weighted-total.sq), so this case cannot
// accidentally validate the wrong mechanism.
//
// Two isotopologue samples are checked against MuSSIC's own per-sample output files (MuSSIC never
// averages samples together - each is a fully independent weighted total):
// - "H": AT1 fully natural (no mixing) - should reduce to exactly the same plain (non-mixed) formula
//   already validated in Slices 4-6.
// - "HD": AT1 70% substituted for a global alternate ("deuterium-like") scattering length - exercises
//   the mix_flag==1 two-sub-population self-scattering split (neutronsq_cg.F:284-361).
//
// Architectural note: BeadWeights::applyIsotopeSample() recomputes weights in place from an already-
// accumulated unweighted S(Q) (same two-pass pattern as Slice 6's RMSD radius: process the
// trajectory once, then re-weight per sample) rather than via CGNeutronSQModule's automatic
// in-loop processing, since changing bead weights alone does not change CGSQ01's fingerprint and so
// would not trigger a recompute through iterate() a second time.
TEST_F(CGIsotopeMixingTest, MonomerGasSelfScatteringMixing)
{
    ASSERT_NO_THROW_VERBOSE(systemTest.setUp("dissolve/input/cgGR-isotopeMixMonomer.txt"));

    // BA = 3xAT1, b(AT1) = 5.0 fm (0.5 in Dissolve's internal x0.1 convention) - see
    // tests/music-reference/cg_isotope_mix_monomer/input.dat
    auto at1 = std::make_shared<AtomType>();
    at1->setName("AT1");
    const std::map<AtomType *, double> boundCoherent = {{at1.get(), 0.5}};
    auto lookup = [&](const std::shared_ptr<AtomType> &atomType) { return boundCoherent.at(atomType.get()); };

    auto ba = std::make_shared<BeadType>("BA");
    ba->addComponent(at1, 3);
    ba->calculateEffectiveScatteringLength(lookup);
    ba->calculateSelfScatteringWeight(lookup);

    BeadWeights weights;
    weights.addBeadType(ba, 1.0);
    weights.calculateWeights();

    auto *cgNeutronSQModule = systemTest.getModule<CGNeutronSQModule>("CGNeutronSQ01");
    cgNeutronSQModule->setBeadWeights(weights);

    ASSERT_TRUE(systemTest.dissolve().iterate(3));

    auto &processingData = systemTest.dissolve().processingModuleData();
    const auto &unweightedsq = processingData.value<BeadPartialSet>("UnweightedSQ", "CGSQ01");

    // Alternate ("deuterium-like") scattering length, b = 6.671 fm (0.6671 internal) - MuSSIC's
    // single, global bc(ntypes+1), same value for every sample that uses it.
    const auto alternateB = 0.6671;

    // Sample "H": AT1 fully natural - no setFraction() call needed, IsotopeSample defaults every
    // AtomType to natural=1.0/isotope=0.0 (untouched) unless explicitly told otherwise.
    IsotopeSample sampleH;
    sampleH.setName("H");
    sampleH.setAlternateScatteringLength(alternateB);

    weights.applyIsotopeSample(sampleH, {200}, lookup);
    BeadPartialSet weightedH;
    weightedH.setUpPartials(unweightedsq.beadTypeNames());
    ASSERT_TRUE(CGNeutronSQModule::calculateWeightedSQ(unweightedsq, weightedH, weights));

    Data1D referenceH;
    Data1DImportFileFormat referenceHFormat("cg-port/isotope_mix_monomer/H-CG-weighted-total.sq",
                                            Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2);
    ASSERT_TRUE(referenceHFormat.fileExists());
    ASSERT_TRUE(referenceHFormat.importData(referenceH));

    EXPECT_TRUE(DissolveSystemTest::checkData1D(weightedH.total(), "CGNeutronSQ (sample H)//Total", referenceH,
                                                referenceHFormat.filename(), 5.0e-3, Error::ErrorType::RMSEError));

    // Sample "HD": AT1 70% substituted for the alternate length (mix_flag==1 branch, ratio=0.3)
    IsotopeSample sampleHD;
    sampleHD.setName("HD");
    sampleHD.setAlternateScatteringLength(alternateB);
    sampleHD.setFraction(at1, 0.3, 0.7);

    weights.applyIsotopeSample(sampleHD, {200}, lookup);
    BeadPartialSet weightedHD;
    weightedHD.setUpPartials(unweightedsq.beadTypeNames());
    ASSERT_TRUE(CGNeutronSQModule::calculateWeightedSQ(unweightedsq, weightedHD, weights));

    Data1D referenceHD;
    Data1DImportFileFormat referenceHDFormat("cg-port/isotope_mix_monomer/HD-CG-weighted-total.sq",
                                             Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2);
    ASSERT_TRUE(referenceHDFormat.fileExists());
    ASSERT_TRUE(referenceHDFormat.importData(referenceHD));

    EXPECT_TRUE(DissolveSystemTest::checkData1D(weightedHD.total(), "CGNeutronSQ (sample HD)//Total", referenceHD,
                                                referenceHDFormat.filename(), 5.0e-3, Error::ErrorType::RMSEError));
}

// Slice 8 - exchangeable-atom pooling (neutronsq_cg.F:131-159): every AtomType flagged
// exchangeable has its (already isotope-blended) scattering length overwritten with ONE shared,
// system-wide population-weighted average - a genuinely separate mechanism from the self-term
// mixing validated above, applied UNCONDITIONALLY for every isotopologue sample (even one with no
// isotope substitution at all, since pooling just averages together whatever raw/blended lengths
// the exchangeable types already have).
//
// Validates against tests/music-reference/cg_isotope_exchangeable_monomer/: the same single-bead-
// per-molecule isolation design as above (BA, but now composed of 2xAT1 + 4xAT2... actually 2xAT1 +
// 1xAT2, both AtomTypes flagged exchangeable). Checked against both of MuSSIC's own output samples:
// "H" (no isotope substitution at all - pooling alone still changes the result, since AT1 and AT2
// have different raw scattering lengths being averaged together) and "HD" (AT1 50% substituted on
// top of pooling).
TEST_F(CGIsotopeMixingTest, MonomerGasExchangeablePooling)
{
    ASSERT_NO_THROW_VERBOSE(systemTest.setUp("dissolve/input/cgGR-isotopeExchangeableMonomer.txt"));

    // BA = 2xAT1 + 1xAT2, b(AT1) = 5.0 fm, b(AT2) = 3.0 fm (0.5/0.3 internal) - see
    // tests/music-reference/cg_isotope_exchangeable_monomer/input.dat
    auto at1 = std::make_shared<AtomType>();
    at1->setName("AT1");
    auto at2 = std::make_shared<AtomType>();
    at2->setName("AT2");
    const std::map<AtomType *, double> boundCoherent = {{at1.get(), 0.5}, {at2.get(), 0.3}};
    auto lookup = [&](const std::shared_ptr<AtomType> &atomType) { return boundCoherent.at(atomType.get()); };

    auto ba = std::make_shared<BeadType>("BA");
    ba->addComponent(at1, 2);
    ba->addComponent(at2, 1);
    ba->calculateEffectiveScatteringLength(lookup);
    ba->calculateSelfScatteringWeight(lookup);

    BeadWeights weights;
    weights.addBeadType(ba, 1.0);
    weights.calculateWeights();

    auto *cgNeutronSQModule = systemTest.getModule<CGNeutronSQModule>("CGNeutronSQ01");
    cgNeutronSQModule->setBeadWeights(weights);

    ASSERT_TRUE(systemTest.dissolve().iterate(3));

    auto &processingData = systemTest.dissolve().processingModuleData();
    const auto &unweightedsq = processingData.value<BeadPartialSet>("UnweightedSQ", "CGSQ01");

    const auto alternateB = 0.6671;

    // Sample "H": no isotope substitution, but AT1/AT2 are both exchangeable, so pooling still
    // applies - bcd(AT1)=bcd(AT2)=0.43333... (hand-verified against MuSSIC's own diagnostic output,
    // see tests/music-reference/cg_isotope_exchangeable_monomer/out.log)
    IsotopeSample sampleH;
    sampleH.setName("H");
    sampleH.setAlternateScatteringLength(alternateB);
    sampleH.setExchangeable(at1, true);
    sampleH.setExchangeable(at2, true);

    weights.applyIsotopeSample(sampleH, {200}, lookup);
    EXPECT_NEAR(ba->effectiveScatteringLength(), 3 * 0.43333333333333335, 1.0e-9);

    BeadPartialSet weightedH;
    weightedH.setUpPartials(unweightedsq.beadTypeNames());
    ASSERT_TRUE(CGNeutronSQModule::calculateWeightedSQ(unweightedsq, weightedH, weights));

    Data1D referenceH;
    Data1DImportFileFormat referenceHFormat("cg-port/isotope_exchangeable_monomer/H-CG-weighted-total.sq",
                                            Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2);
    ASSERT_TRUE(referenceHFormat.fileExists());
    ASSERT_TRUE(referenceHFormat.importData(referenceH));

    EXPECT_TRUE(DissolveSystemTest::checkData1D(weightedH.total(), "CGNeutronSQ (exchangeable, sample H)//Total",
                                                referenceH, referenceHFormat.filename(), 5.0e-3,
                                                Error::ErrorType::RMSEError));

    // Sample "HD": AT1 50% substituted on top of pooling - bcd(AT1)=bcd(AT2)=0.48903333... after
    // pooling (hand-verified against MuSSIC's diagnostic output)
    IsotopeSample sampleHD;
    sampleHD.setName("HD");
    sampleHD.setAlternateScatteringLength(alternateB);
    sampleHD.setExchangeable(at1, true);
    sampleHD.setExchangeable(at2, true);
    sampleHD.setFraction(at1, 0.5, 0.5);

    weights.applyIsotopeSample(sampleHD, {200}, lookup);
    EXPECT_NEAR(ba->effectiveScatteringLength(), 3 * 0.48903333333333338, 1.0e-9);

    BeadPartialSet weightedHD;
    weightedHD.setUpPartials(unweightedsq.beadTypeNames());
    ASSERT_TRUE(CGNeutronSQModule::calculateWeightedSQ(unweightedsq, weightedHD, weights));

    Data1D referenceHD;
    Data1DImportFileFormat referenceHDFormat("cg-port/isotope_exchangeable_monomer/HD-CG-weighted-total.sq",
                                             Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2);
    ASSERT_TRUE(referenceHDFormat.fileExists());
    ASSERT_TRUE(referenceHDFormat.importData(referenceHD));

    EXPECT_TRUE(DissolveSystemTest::checkData1D(weightedHD.total(), "CGNeutronSQ (exchangeable, sample HD)//Total",
                                                referenceHD, referenceHDFormat.filename(), 5.0e-3,
                                                Error::ErrorType::RMSEError));
}

// Slice 9 - intramolecular cross-term isotope mixing (MuSSIC's iso_fraction/deut_flag
// population-split mechanism, initialize_cg.F:308-379, neutronsq_cg.F:406-533): when a Species
// carries a partially-labelled bead, MuSSIC weights intramolecular (bound) bead-bead pairs using a
// DIFFERENT formula than unbound pairs - treating the Species population as a binary mixture of
// wholly-natural and wholly-labelled molecules, rather than independently mixing every atom
// instance. Validates against a dedicated MuSSIC reference run on the same BA/BB dimer-gas system
// used throughout Slices 2-7 (reuses tests/music-reference/cg_dimer_gas/'s own trajectory - every
// molecule has exactly one bonded BA-BB intramolecular pair, so bound_partialsq is genuinely
// nonzero here, unlike the self-term-only monomer-gas cases above), with AT1 (present in both BA
// and BB) 60% substituted - see tests/music-reference/cg_dimer_gas_isotope_mix/.
//
// MuSSIC's own diagnostic output for this exact case (out.log) was hand-verified against the port's
// formula before this test was written: for sample "HD", INTRA_WEIGHT(BA,BA)=0.82578025350000006
// vs INTER_WEIGHT(BA,BA)=0.81070215210000007 - a genuine, non-trivial divergence between the bound
// and unbound weighting that this test must reproduce (for sample "H", with no mixing, the two
// matrices are identical, confirming the no-mixing fallback case is unaffected).
TEST_F(CGIsotopeMixingTest, DimerGasIntramolecularMixing)
{
    ASSERT_NO_THROW_VERBOSE(systemTest.setUp("dissolve/input/cgNeutronSQ-dimerGas.txt"));

    // BA = 3xAT1, BB = 2xAT1 + 4xAT2 - same composition as every other dimer-gas test (Slices 2-7)
    auto at1 = std::make_shared<AtomType>();
    at1->setName("AT1");
    auto at2 = std::make_shared<AtomType>();
    at2->setName("AT2");
    const std::map<AtomType *, double> boundCoherent = {{at1.get(), 0.5}, {at2.get(), 0.3}};
    auto lookup = [&](const std::shared_ptr<AtomType> &atomType) { return boundCoherent.at(atomType.get()); };

    auto ba = std::make_shared<BeadType>("BA");
    ba->addComponent(at1, 3);
    ba->calculateEffectiveScatteringLength(lookup);
    ba->calculateSelfScatteringWeight(lookup);

    auto bb = std::make_shared<BeadType>("BB");
    bb->addComponent(at1, 2);
    bb->addComponent(at2, 4);
    bb->calculateEffectiveScatteringLength(lookup);
    bb->calculateSelfScatteringWeight(lookup);

    BeadWeights weights;
    weights.addBeadType(ba, 0.5);
    weights.addBeadType(bb, 0.5);
    weights.calculateWeights();

    auto *cgNeutronSQModule = systemTest.getModule<CGNeutronSQModule>("CGNeutronSQ01");
    cgNeutronSQModule->setBeadWeights(weights);

    ASSERT_TRUE(systemTest.dissolve().iterate(3));

    auto &processingData = systemTest.dissolve().processingModuleData();
    const auto &unweightedsq = processingData.value<BeadPartialSet>("UnweightedSQ", "CGSQ01");

    // One Dimer molecule = one BA bead (index 0) followed by one BB bead (index 1), 200 molecules
    // (tests/music-reference/cg_dimer_gas_isotope_mix/model.dat)
    std::vector<BeadWeights::SpeciesBeadSequence> species = {{{0, 1}, 200}};

    const auto alternateB = 0.6671;

    // Sample "H": no mixing - intra/inter weights must be identical (the pre-Slice-9 default)
    IsotopeSample sampleH;
    sampleH.setName("H");
    sampleH.setAlternateScatteringLength(alternateB);

    weights.applyIsotopeSample(sampleH, {200, 200}, lookup);
    weights.applyIntramolecularIsotopeSample(sampleH, species, lookup);
    EXPECT_NEAR(weights.intramolecularWeight(0, 0), weights.weight(0, 0), 1.0e-10);
    EXPECT_NEAR(weights.intramolecularWeight(0, 1), weights.weight(0, 1), 1.0e-10);
    EXPECT_NEAR(weights.intramolecularWeight(1, 1), weights.weight(1, 1), 1.0e-10);

    BeadPartialSet weightedH;
    weightedH.setUpPartials(unweightedsq.beadTypeNames());
    ASSERT_TRUE(CGNeutronSQModule::calculateWeightedSQ(unweightedsq, weightedH, weights));

    Data1D referenceH;
    Data1DImportFileFormat referenceHFormat("cg-port/dimer_gas_isotope_mix/H-CG-weighted-total.sq",
                                            Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2);
    ASSERT_TRUE(referenceHFormat.fileExists());
    ASSERT_TRUE(referenceHFormat.importData(referenceH));
    EXPECT_TRUE(DissolveSystemTest::checkData1D(weightedH.total(), "CGNeutronSQ (intramolecular, sample H)//Total",
                                                referenceH, referenceHFormat.filename(), 5.0e-3,
                                                Error::ErrorType::RMSEError));

    // Sample "HD": AT1 60% substituted (present in both BA and BB) - triggers deut_flag==2 for the
    // Dimer species, giving INTRA_WEIGHT != INTER_WEIGHT (hand-verified against MuSSIC's out.log,
    // see class comment above)
    IsotopeSample sampleHD;
    sampleHD.setName("HD");
    sampleHD.setAlternateScatteringLength(alternateB);
    sampleHD.setFraction(at1, 0.4, 0.6);

    weights.applyIsotopeSample(sampleHD, {200, 200}, lookup);
    weights.applyIntramolecularIsotopeSample(sampleHD, species, lookup);

    // Hand-verified against tests/music-reference/cg_dimer_gas_isotope_mix/out.log: printed
    // INTRA/INTER_WEIGHT already have ci*cj*(2-dij) baked in, matching this class's own convention.
    EXPECT_NEAR(weights.intramolecularWeight(0, 0), 0.82578025350000006, 1.0e-8);
    EXPECT_NEAR(weights.weight(0, 0), 0.81070215210000007, 1.0e-8);
    EXPECT_NEAR(weights.intramolecularWeight(0, 1), 2.1815083380000000, 1.0e-8);
    EXPECT_NEAR(weights.weight(0, 1), 2.1614042028000005, 1.0e-8);
    EXPECT_NEAR(weights.intramolecularWeight(1, 1), 1.4473254460000005, 1.0e-8);
    EXPECT_NEAR(weights.weight(1, 1), 1.4406240676000002, 1.0e-8);

    BeadPartialSet weightedHD;
    weightedHD.setUpPartials(unweightedsq.beadTypeNames());
    ASSERT_TRUE(CGNeutronSQModule::calculateWeightedSQ(unweightedsq, weightedHD, weights));

    Data1D referenceHD;
    Data1DImportFileFormat referenceHDFormat("cg-port/dimer_gas_isotope_mix/HD-CG-weighted-total.sq",
                                             Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2);
    ASSERT_TRUE(referenceHDFormat.fileExists());
    ASSERT_TRUE(referenceHDFormat.importData(referenceHD));
    EXPECT_TRUE(DissolveSystemTest::checkData1D(weightedHD.total(), "CGNeutronSQ (intramolecular, sample HD)//Total",
                                                referenceHD, referenceHDFormat.filename(), 5.0e-3,
                                                Error::ErrorType::RMSEError));
}

// Same self-term isotope-mixing validation as MonomerGasSelfScatteringMixing above, but requested
// entirely via keyword (IsotopeSampleName/AlternateScatteringLength/IsotopeFraction on
// CGNeutronSQModule, BeadType on CGGRModule - see keywords/isotopeFractionVector.h and
// keywords/beadTypeVector.h) instead of constructing BeadType/BeadWeights/IsotopeSample objects by
// hand and calling applyIsotopeSample() programmatically. Only the "HD" (partially-mixed) sample is
// checked here, since that's the case that actually exercises the mix_flag==1 self-term split - the
// unmixed "H" case is already covered by the keyword-wiring test for plain bead definitions
// (CGNeutronSQModuleTest.DimerGasKeywordWired).
TEST_F(CGIsotopeMixingTest, MonomerGasSelfScatteringMixingKeywordWired)
{
    ASSERT_NO_THROW_VERBOSE(systemTest.setUp("dissolve/input/cgNeutronSQ-isotopeMixMonomerKeywordWired.txt"));

    ASSERT_TRUE(systemTest.dissolve().iterate(3));

    EXPECT_TRUE(systemTest.checkData1D(
        "CGNeutronSQ01//WeightedSQ//Total",
        {"cg-port/isotope_mix_monomer/HD-CG-weighted-total.sq", Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2},
        5.0e-3, Error::ErrorType::RMSEError));
}

// Same exchangeable-atom pooling validation as MonomerGasExchangeablePooling above, but requested
// entirely via keyword (IsotopeFraction's trailing "Exchangeable" token) instead of
// IsotopeSample::setExchangeable() calls.
TEST_F(CGIsotopeMixingTest, MonomerGasExchangeablePoolingKeywordWired)
{
    ASSERT_NO_THROW_VERBOSE(systemTest.setUp("dissolve/input/cgNeutronSQ-isotopeExchangeableMonomerKeywordWired.txt"));

    ASSERT_TRUE(systemTest.dissolve().iterate(3));

    EXPECT_TRUE(systemTest.checkData1D(
        "CGNeutronSQ01//WeightedSQ//Total",
        {"cg-port/isotope_exchangeable_monomer/HD-CG-weighted-total.sq", Data1DImportFileFormat::Data1DImportFormat::XY, 1,
         2},
        5.0e-3, Error::ErrorType::RMSEError));
}

} // namespace UnitTest
