// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "math/function1D.h"
#include "math/data1D.h"
#include "templates/algorithms.h"
#include <gtest/gtest.h>
#include <vector>

namespace UnitTest
{
constexpr double binWidth = 0.01;

class Function1DTest : public ::testing::Test
{
    public:
    Function1DTest() = default;

    Data1D generate(Function1DWrapper f, double omega = 0.0, double xBegin = -5.0, double xEnd = 5.0, double xDelta = binWidth)
    {
        Data1D d;
        auto x = xBegin;
        while (x <= xEnd)
        {
            d.addPoint(x, f.y(x, omega));
            x += xDelta;
        }
        return d;
    }
};

TEST_F(Function1DTest, Basic)
{
    // Basic Gaussian, testing class behaviour
    auto basicGaussian = generate(Function1DWrapper(Functions1D::Form::Gaussian, {0.2}));
    auto c = 0.2 / (2.0 * sqrt(2.0 * log(2.0)));
    for (auto &&[x, y] : zip(basicGaussian.xAxis(), basicGaussian.values()))
        EXPECT_NEAR(y, exp(-(x * x) / (2 * c * c)), 1.0e-10);
}

TEST_F(Function1DTest, UnitIntegral)
{
    // Some random omega values for Q-dependency testing
    std::vector<double> omegas = {0.189, 0.78, 1.102, 3.22, 4.8};

    Function1DWrapper f;
    Data1D xy;

    // Gaussian
    f.setFormAndParameters(Functions1D::Form::Gaussian, {0.2});
    xy = generate(f);
    EXPECT_NEAR(1.0 / binWidth, f.normalisation() * std::accumulate(xy.values().begin(), xy.values().end(), 0.0), 1.0e-10);

    // Scaled Gaussian
    f.setFormAndParameters(Functions1D::Form::ScaledGaussian, {4.325215, 0.38});
    xy = generate(f);
    EXPECT_NEAR(1.0 / binWidth, f.normalisation() * std::accumulate(xy.values().begin(), xy.values().end(), 0.0), 1.0e-10);

    // Omega-Dependent Gaussian
    f.setFormAndParameters(Functions1D::Form::OmegaDependentGaussian, {0.189});
    for (auto omega : omegas)
    {
        xy = generate(f, omega);
        EXPECT_NEAR(1.0 / binWidth, f.normalisation(omega) * std::accumulate(xy.values().begin(), xy.values().end(), 0.0),
                    1.0e-10);
    }
    f.setParameters({0.254});
    for (auto omega : omegas)
    {
        xy = generate(f, omega);
        EXPECT_NEAR(1.0 / binWidth, f.normalisation(omega) * std::accumulate(xy.values().begin(), xy.values().end(), 0.0),
                    1.0e-10);
    }

    // Scaled Gaussian
    f.setFormAndParameters(Functions1D::Form::GaussianC2, {0.1, 0.3});
    for (auto omega : omegas)
    {
        xy = generate(f, omega);
        EXPECT_NEAR(1.0 / binWidth, f.normalisation(omega) * std::accumulate(xy.values().begin(), xy.values().end(), 0.0),
                    1.0e-10);
    }
}

// Hand-computed against the standard uniform-sphere form factor 3(sin(x)-x*cos(x))/x**3, used
// for coarse-grained bead form factors (docs/ai-context/MIGRATION_DESIGN.md Increment 3).
TEST_F(Function1DTest, UniformSphere)
{
    Function1DWrapper f(Functions1D::Form::UniformSphere, {2.5});

    // x*sigma -> 0 limit should evaluate to 1 (point-scatterer limit)
    EXPECT_NEAR(f.y(0.0), 1.0, 1.0e-10);

    // Hand-computed at Q = 0.3, sigma = 2.5 -> arg = 0.75
    const auto arg = 0.3 * 2.5;
    const auto expected = 3.0 * (sin(arg) - arg * cos(arg)) / (arg * arg * arg);
    EXPECT_NEAR(f.y(0.3), expected, 1.0e-10);

    // First zero of the sphere form factor is at x*sigma = tan(x*sigma), i.e. arg ~ 4.4934
    const auto qZero = 4.493409457909064 / 2.5;
    EXPECT_NEAR(f.y(qZero), 0.0, 1.0e-6);
}

// Hand-computed against MuSSIC's exact Gaussian bead form factor formula
// (bead_size.F: FF = exp(-0.5*(Q*0.51*sigma)**2)), confirmed by reading the
// source directly (docs/ai-context/DECISION_LOG.md Slice 6 entry) - deliberately
// a separate Form from Functions1D::Gaussian, which uses an incompatible
// FWHM-based parameterisation (see function1D.cpp comment).
TEST_F(Function1DTest, GaussianBeadFormFactor)
{
    Function1DWrapper f(Functions1D::Form::GaussianBeadFormFactor, {2.5});

    EXPECT_NEAR(f.y(0.0), 1.0, 1.0e-10);

    // Hand-computed at Q = 0.3, sigma = 2.5
    const auto arg = 0.3 * 0.51 * 2.5;
    const auto expected = exp(-0.5 * arg * arg);
    EXPECT_NEAR(f.y(0.3), expected, 1.0e-10);
}

} // namespace UnitTest
