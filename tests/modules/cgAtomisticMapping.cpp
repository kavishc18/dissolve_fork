// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/atomType.h"
#include "classes/beadWeights.h"
#include "modules/cgGR/cgGR.h"
#include "modules/cgNeutronSQ/cgNeutronSQ.h"
#include "tests/testData.h"
#include <algorithm>
#include <gtest/gtest.h>
#include <map>
#include <memory>

namespace UnitTest
{
class CGAtomisticMappingTest : public ::testing::Test
{
    protected:
    DissolveSystemTest systemTest;
};

// Slice 5 (stretch) - on-the-fly atomistic->CG mapping, MuSSIC's
// "compare_CG_atomistic" run type. Validates against a dedicated MuSSIC
// reference run (tests/music-reference/cg_atomistic_mapping/) on a genuine
// multi-atom-per-bead synthetic atomistic trajectory (200 molecules x 9 real
// atoms, mapped into 2 beads of 3 and 6 atoms respectively).
//
// The headline finding of this slice: CGGRModule, CGSQModule and
// CGNeutronSQModule required ZERO code changes to support this case. They
// were already built on top of Dissolve's existing SpeciesSite mechanism
// (see docs/ai-context/GAP_ANALYSIS.md Option C), which natively computes the
// (unweighted) average position of an arbitrary number of constituent atoms
// every frame - exactly what "on-the-fly CG mapping" means. The only new
// thing needed for this slice was a multi-atom Site definition and a real
// atomistic trajectory to feed it (see
// tests/data/dissolve/input/cgAtomisticMapping.txt) - not new module code.
// See docs/ai-context/DECISION_LOG.md Slice 5 entry for the full writeup.
TEST_F(CGAtomisticMappingTest, DimerGasFromAtoms)
{
    ASSERT_NO_THROW_VERBOSE(systemTest.setUp("dissolve/input/cgAtomisticMapping.txt"));

    // Same bead composition/scattering lengths as Slice 4's dimer-gas test
    // (BA = 3xAT1, BB = 2xAT1 + 4xAT2, b=0.5/0.3 in Dissolve's internal
    // scattering-length convention) - see tests/music-reference/
    // cg_atomistic_mapping/input.dat.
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

    // Bead-bead g(r) (Slice 2 level) - on-the-fly mapped bead positions vs
    // MuSSIC's own compare_CG_atomistic-derived CG trajectory. Matches to
    // ~1e-15 (floating-point noise floor) - the same precision as the
    // pre-made single-atom-per-bead case in Slice 2, confirming the on-the-fly
    // multi-atom averaging is exact, not an approximation.
    EXPECT_TRUE(systemTest.checkData1D(
        "CGGR01//Bulk//OriginalGR//BA-BA//Full",
        {"cg-port/atomistic_mapping/CG-unweighted-BA-BA.gr", Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2}, 1.0e-9,
        Error::ErrorType::RMSEError));
    EXPECT_TRUE(systemTest.checkData1D(
        "CGGR01//Bulk//OriginalGR//BA-BB//Full",
        {"cg-port/atomistic_mapping/CG-unweighted-BA-BB.gr", Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2}, 1.0e-9,
        Error::ErrorType::RMSEError));
    EXPECT_TRUE(systemTest.checkData1D(
        "CGGR01//Bulk//OriginalGR//BB-BB//Full",
        {"cg-port/atomistic_mapping/CG-unweighted-BB-BB.gr", Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2}, 1.0e-9,
        Error::ErrorType::RMSEError));

    // Bead-bead unweighted S(Q) (Slice 3 level)
    EXPECT_TRUE(systemTest.checkData1D(
        "CGSQ01//UnweightedSQ//Total",
        {"cg-port/atomistic_mapping/CG-unweighted-total.sq", Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2}, 5.0e-3,
        Error::ErrorType::RMSEError));

    // Weighted total F_CG(Q) (Slice 4 level - the headline quantity)
    EXPECT_TRUE(systemTest.checkData1D(
        "CGNeutronSQ01//WeightedSQ//Total",
        {"cg-port/atomistic_mapping/H-CG-weighted-total.sq", Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2}, 4.0e-3,
        Error::ErrorType::RMSEError));
}

// Slice 6 - bead physical model completeness: Gaussian form factor + RMSD-derived bead radius
// (MuSSIC's "compare_CG_atomistic" radius-override behaviour - see BeadType's "Radius
// Derivation" section and cg_mapping.F:252-285). Reuses the same trajectory/Species/Site setup
// as DimerGasFromAtoms above, but against a dedicated MuSSIC reference run with
// form_factor: Gaussian (tests/music-reference/cg_atomistic_mapping_gaussian/), where
// run_type: compare_CG_atomistic means MuSSIC derives BA/BB's radii from the trajectory itself
// rather than using the bead_radius values given in model.dat.
//
// Architectural note: CGGRModule accumulates RMSD samples incrementally, once per frame, as a
// side effect of its normal g(r) binning; the radius is only authoritative once finalised
// (BeadType::finaliseRmsdRadius()) after the full trajectory has been processed. CGNeutronSQ01's
// own automatic in-loop processing above necessarily sees a still-converging (on the first
// iteration, default/zero) radius, since nothing in the module chain itself knows to call
// finalise*Radius() mid-run. This mirrors MuSSIC's own two-pass architecture (process the whole
// trajectory, derive bead sizes, *then* weight) - so after iterate() completes, finalise the
// radii by hand and re-run the weighting step once more directly, rather than relying on the
// (necessarily stale) WeightedSQ already stored under CGNeutronSQ01.
TEST_F(CGAtomisticMappingTest, GaussianFormFactorWithRmsdRadius)
{
    ASSERT_NO_THROW_VERBOSE(systemTest.setUp("dissolve/input/cgAtomisticMapping.txt"));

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
    ba->setFormFactor(Functions1D::Form::GaussianBeadFormFactor);

    auto bb = std::make_shared<BeadType>("BB");
    bb->addComponent(at1, 2);
    bb->addComponent(at2, 4);
    bb->calculateEffectiveScatteringLength(lookup);
    bb->calculateSelfScatteringWeight(lookup);
    bb->setFormFactor(Functions1D::Form::GaussianBeadFormFactor);

    BeadWeights weights;
    weights.addBeadType(ba, 0.5);
    weights.addBeadType(bb, 0.5);
    weights.calculateWeights();

    auto *cggrModule = systemTest.getModule<CGGRModule>("CGGR01");
    cggrModule->setRmsdRadiusTargets({{"BA", ba}, {"BB", bb}});

    auto *cgNeutronSQModule = systemTest.getModule<CGNeutronSQModule>("CGNeutronSQ01");
    cgNeutronSQModule->setBeadWeights(weights);

    ASSERT_TRUE(systemTest.dissolve().iterate(3));

    // All 3 frames should have contributed an RMSD sample to each bead type
    EXPECT_EQ(ba->rmsdSampleCount(), 600);
    EXPECT_EQ(bb->rmsdSampleCount(), 600);
    ba->finaliseRmsdRadius();
    bb->finaliseRmsdRadius();

    // Cross-check against the real MuSSIC-derived RMSD radii for this exact trajectory (see
    // tests/music-reference/cg_atomistic_mapping_gaussian/out.log).
    EXPECT_TRUE(DissolveSystemTest::checkDouble("BA RMSD radius", ba->radius(), 0.23690901094873121, 1.0e-6));
    EXPECT_TRUE(DissolveSystemTest::checkDouble("BB RMSD radius", bb->radius(), 0.27404582633945135, 1.0e-6));

    // Re-run the weighting step by hand now that both bead types have their final radii, reusing
    // the already-converged unweighted S(Q) accumulated by CGSQ01 over all 3 frames.
    auto &processingData = systemTest.dissolve().processingModuleData();
    const auto &unweightedsq = processingData.value<BeadPartialSet>("UnweightedSQ", "CGSQ01");

    BeadPartialSet weightedsq;
    weightedsq.setUpPartials(unweightedsq.beadTypeNames());
    ASSERT_TRUE(CGNeutronSQModule::calculateWeightedSQ(unweightedsq, weightedsq, weights));

    Data1D reference;
    Data1DImportFileFormat referenceFormat("cg-port/atomistic_mapping_gaussian/H-CG-weighted-total.sq",
                                           Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2);
    ASSERT_TRUE(referenceFormat.fileExists());
    ASSERT_TRUE(referenceFormat.importData(reference));

    EXPECT_TRUE(DissolveSystemTest::checkData1D(weightedsq.total(), "CGNeutronSQ (manual re-weight)//Total", reference,
                                                referenceFormat.filename(), 4.0e-3, Error::ErrorType::RMSEError));
}

// Same RMSD-derived-radius validation as above, but requested entirely via the BeadType keyword
// (radius "RMSD" - see keywords/beadTypeVector.h) instead of CGGRModule::setRmsdRadiusTargets().
// CGGRModule now auto-finalises the radius every frame (not just once at the end), so unlike the
// test above, no manual finalise()-then-re-weight workaround is needed here: by the time
// CGNeutronSQ01 processes frame 3 (within the same iteration as CGGR01's frame-3 finalisation),
// its own internally-computed "WeightedSQ" already reflects the fully-converged 3-frame radius.
TEST_F(CGAtomisticMappingTest, RmsdRadiusKeywordWired)
{
    ASSERT_NO_THROW_VERBOSE(systemTest.setUp("dissolve/input/cgAtomisticMappingRmsdKeywordWired.txt"));

    ASSERT_TRUE(systemTest.dissolve().iterate(3));

    auto *cggrModule = systemTest.getModule<CGGRModule>("CGGR01");
    auto baIt = std::find_if(cggrModule->beadTypes().begin(), cggrModule->beadTypes().end(),
                             [](const auto &bt) { return bt->name() == "BA"; });
    auto bbIt = std::find_if(cggrModule->beadTypes().begin(), cggrModule->beadTypes().end(),
                             [](const auto &bt) { return bt->name() == "BB"; });
    ASSERT_NE(baIt, cggrModule->beadTypes().end());
    ASSERT_NE(bbIt, cggrModule->beadTypes().end());

    EXPECT_EQ((*baIt)->rmsdSampleCount(), 600);
    EXPECT_EQ((*bbIt)->rmsdSampleCount(), 600);
    EXPECT_TRUE(DissolveSystemTest::checkDouble("BA RMSD radius", (*baIt)->radius(), 0.23690901094873121, 1.0e-6));
    EXPECT_TRUE(DissolveSystemTest::checkDouble("BB RMSD radius", (*bbIt)->radius(), 0.27404582633945135, 1.0e-6));

    EXPECT_TRUE(systemTest.checkData1D(
        "CGNeutronSQ01//WeightedSQ//Total",
        {"cg-port/atomistic_mapping_gaussian/H-CG-weighted-total.sq", Data1DImportFileFormat::Data1DImportFormat::XY, 1, 2},
        4.0e-3, Error::ErrorType::RMSEError));
}

} // namespace UnitTest
