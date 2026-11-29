// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "base/enumOptions.h"

// Forward Declarations
class LineParser;
class Data1D;

// Window Function
class WindowFunction
{
    public:
    // Window Function Forms
    enum class Form
    {
        None,     /* No window */
        Bartlett, /* Bartlett (triangular) window */
        Hann,     /* von Hann (Hanning) window */
        Lanczos,  /* Lanczos window */
        Nuttall,  /* Nuttall window (continuous first derivatives over range) */
        Sine,     /* Sine Window */
        Lorch0,   /* Original Lorch function */
        // MuSSIC's own "Lorch0" (sinefFt.F) is NOT the same function as the one above despite the
        // shared name: it uses sin(x*sigma)/(x*sigma) with sigma COUPLED to the broadening step's
        // own FWHM (sigma = fwhm/(2*sqrt(2*ln2)), the same value used by
        // Functions1D::Form::OmegaDependentGaussian's broadening), not a length scale derived from
        // the data's own x-range. Added as its own dedicated Form - deliberately not reusing Lorch0
        // under a different parameter convention (the exact mistake flagged and avoided earlier in
        // this port, see Functions1D::Form::GaussianBeadFormFactor's own header comment). Requires
        // setSigma() to be called explicitly (see CGSQModule, the only current caller) rather than
        // being derived automatically in setUp() like every other Form.
        CGLorch0
    };
    // Return EnumOptions for FunctionType
    static EnumOptions<WindowFunction::Form> forms();
    WindowFunction(WindowFunction::Form function = Form::None);
    ~WindowFunction() = default;

    /*
     * Function Data
     */
    private:
    // Functional Form
    Form form_;
    // Maximal x value for current data target
    double xMax_{0.0};
    // Sigma (length scale) for Form::CGLorch0 - must be set explicitly via setSigma(), not derived
    // from data like every other Form (see CGLorch0's own comment)
    double sigma_{0.0};

    public:
    // Set functional form
    void set(WindowFunction::Form form);
    // Set function data from LineParser source
    bool set(LineParser &parser, int startArg);
    // Return function type
    WindowFunction::Form form() const;
    // Set sigma (length scale) for Form::CGLorch0
    void setSigma(double sigma);
    // Set-up function for specified data
    bool setUp(const Data1D &data);
    // Return value of function given parameters x (current abscissa value) and omega (target abscissa value)
    double y(double x, double omega) const;
};
