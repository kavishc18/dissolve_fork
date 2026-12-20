// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "tests/testData.h"
#include <gtest/gtest.h>
#include <string>

namespace UnitTest
{
// Real-trajectory check for the CG port. Unlike the synthetic dimer-gas cases, this uses a genuine
// coarse-grained MD trajectory: CG dodecane built on MuSSIC's own usability_tests/dodecane bead
// model (CE-C3-C3-CE, 1600 molecules, box 84.9147 A), 11 frames 20 ps apart from a LAMMPS NVT run
// at 300 K with a generic CG force field (inputs and log in tests/music-reference/
// cg_dodecane_real_lammps/). The same trajectory was run through MuSSIC (commit d9c14d0) to make
// the reference files in tests/data/cg-port/dodecane_real/. Every case is driven only by input-file
// keywords - no C++ set-up of bead types or weights.
class CGRealDodecaneTest : public ::testing::Test
{
    protected:
    DissolveSystemTest systemTest;

    void checkCase(const std::string &input, const std::string &ref)
    {
        ASSERT_NO_THROW_VERBOSE(systemTest.setUp(input));
        ASSERT_TRUE(systemTest.dissolve().iterate(11));

        using F = Data1DImportFileFormat::Data1DImportFormat;
        // Bead-bead g(r), full and intramolecular (bound) parts - expected to match to floating-point noise
        for (auto pair : {"CE-CE", "CE-C3", "C3-C3"})
        {
            EXPECT_TRUE(systemTest.checkData1D(std::format("CGGR01//Bulk//OriginalGR//{}//Full", pair),
                                               {std::format("{}/CG-unweighted-{}.gr", ref, pair), F::XY, 1, 2}, 1.0e-6));
            EXPECT_TRUE(systemTest.checkData1D(std::format("CGGR01//Bulk//OriginalGR//{}//Bound", pair),
                                               {std::format("{}/CG-unweighted-{}.gr", ref, pair), F::XY, 1, 3}, 1.0e-6));
        }
        EXPECT_TRUE(systemTest.checkData1D("CGGR01//Bulk//OriginalGR//Total",
                                           {std::format("{}/CG-unweighted-total.gr", ref), F::XY, 1, 2}, 1.0e-6));

        // Unweighted S(Q) and weighted F_CG(Q) - observed RMSE ~1e-15 and ~1e-17 respectively
        EXPECT_TRUE(systemTest.checkData1D("CGSQ01//UnweightedSQ//Total",
                                           {std::format("{}/CG-unweighted-total.sq", ref), F::XY, 1, 2}, 1.0e-8,
                                           Error::ErrorType::RMSEError));
        EXPECT_TRUE(systemTest.checkData1D("CGNeutronSQ01//WeightedSQ//Total",
                                           {std::format("{}/H-CG-weighted-total.sq", ref), F::XY, 1, 2}, 1.0e-8,
                                           Error::ErrorType::RMSEError));
    }
};

TEST_F(CGRealDodecaneTest, NoBroadening)
{
    checkCase("dissolve/input/cgRealDodecane-noBroadening.txt", "cg-port/dodecane_real/no_broadening");
}

// Broadening FWHM 0.02 and MuSSIC's Lorch0 window (CGLorch0), as in MuSSIC's own dodecane example
TEST_F(CGRealDodecaneTest, BroadenedAndWindowed)
{
    checkCase("dissolve/input/cgRealDodecane-broadened.txt", "cg-port/dodecane_real/broadening_0.02");
}

// Same, with FWHM 0.1 so the broadening visibly changes F_CG(Q) (max change ~3e-4 vs. no broadening)
TEST_F(CGRealDodecaneTest, StrongBroadeningAndWindowed)
{
    checkCase("dissolve/input/cgRealDodecane-strongBroadening.txt", "cg-port/dodecane_real/broadening_0.1");
}

} // namespace UnitTest
