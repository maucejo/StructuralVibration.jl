# StructuralVibration.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://maucejo.github.io/StructuralVibration.jl/)
[![Generic badge](https://img.shields.io/badge/Version-2.8.0-cornflowerblue.svg)]()
[![MIT License](https://img.shields.io/badge/License-MIT-forestgreen)](https://github.com/maucejo/elsearticle/blob/main/LICENSE)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![DispatchDoctor](https://img.shields.io/badge/%F0%9F%A9%BA_tested_with-DispatchDoctor.jl-blue?labelColor=white)](https://github.com/MilesCranmer/DispatchDoctor.jl)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25277136.svg)](https://doi.org/10.5281/zenodo.25277136)

`StructuralVibration.jl` is a Julia package designed to generate vibration data for mechanical systems. This package can be used for educational and research purposes. As a teacher, you can use it to illustrate vibration theory and its practical implementation. As a researcher, you can use it to test new methods on synthetic data.

> [!WARNING]
>The package is under active development and is developed as part of my research activities on source identification in structural dynamics and acoustics.

## Features

The package provides the following features:

### Mechanical models

- **Discrete models**
    - Spring-mass-damper SDOF system
    - Spring-mass-damper MDOF system
    - FE models of bar, rod, strings and beams
- **Continuous models**
    - Longitudinal bars
    - Torsional bars
    - Strings
    - Beams
    - Rectangular plates
    - Rectangular membranes
- **State space model**
    - Continuous state-space representation
    - Discrete state-space representation
        - Zero-order hold (ZOH)
        - First-order hold (FOH)
        - Band-limited hold (BLH)
        - RK4

### Vibration data generation

- **Excitation signals**
    - Rectangular wave
    - Triangular wave
    - Hammer impact
    - Smoothed rectangular wave
    - Sine wave
    - Half-sine pulse
    - Harversine pulse
    - Swept sine wave
    - Gaussian pulse
    - Colored noise
    - Burst random, periodic random and pseudorandom

- **Solution for SDOF systems**
    - Free response
    - Forced response due to a harmonic force or a base motion
    - Forced response due to any external force or base motion (Duhamel's integral)

- **Time-domain integration schemes for linear second order systems**
    - Central difference scheme
    - RK4
    - Newmark-beta method
    - Linear acceleration method
    - Fox-Goodwin method
    - HHT
    - WBZ
    - Generalized-alpha
    - Mid-Point rule

- **Frequency-domain calculations for linear systems**
    - Frequency spectrum
        - Modal summation
        - Direct method
    - Frequency response function (FRF)
        - Modal summation
        - Direct method

- **State-space solvers**
    - Time domain
        - RK4 for continuous systems
        - ZOH, FOH, BLH, RK4 for discrete models
    - Frequency spectrum
        - Modal summation
        - Direct method
    - Frequency response function (FRF)
        - Modal summation
        - Direct method

- **Measurement noise**
    - Additive Gaussian white noise (agwn) with a prescribed SNR
    - Additive Colored noise (acn)
    - Multiplicative noise
    - Mixed - agwn + multiplicative noise

- **Measurement chain**
    - Sensors: calibration error, bandwidth, saturation, noise
    - Acquisition system: anti-aliasing filter, synchronization errors, saturation, quantization

### Signal processing

- **Measurement noise variance estimation algorithms from noisy data**
    - Regularization-based estimation
    - D'Errico's method  - [Link to the Matlab version](https://fr.mathworks.com/matlabcentral/fileexchange/16683-estimatenoise)
    - SNR estimation from estimated measurement noise variance

- **Denoising algorithms**
    - Regularization
    - Kalman filtering

- **Signal preprocessing**
    - Detrending data using polynomial fit
    - Gradient calculation using interpolation

- **Signal estimation**
    - SISO and MIMO transfer functions estimation (H1, H2, H3, Hv, Hs)
    - Variance of the transfer functions, and covariance between the inputs (H1)
    - Credible intervals and random samples of the transfer functions
    - Welch method (PSD, ESD, Autopower, Autopower linear)
    - Signal spectrum estimation
    - Octave and fractional-octave band spectra

### Modal analysis

- **Experimental Modal Analysis - SDOF methods**
    - Peak picking method
    - Circle fit method
    - Least-squares fit method

- **Experimental Modal Analysis - MDOF methods**
    - Least-squares complex exponential (LSCE)
    - Least-squares complex frequency (LSCF)
    - Polyreference least-squares complex frequency (pLSCF)
    - Maximum likelihood estimation based on the modal model (MLMM)
    - Stabilization diagram and automatic selection of the poles

- **Experimental Modal Analysis - Uncertainty**
    - Variances of the natural frequencies and damping ratios (SDOF methods, LSCE, LSCF, pLSCF, MLMM)
    - Variances of the mode residues and mode shapes (LSCE, LSCF, pLSCF)

- **Operational Modal Analysis - EMA-based methods**
    - EMA-based approaches (LSCE, LSCF, pLSCF)
    - Frequency-spatial Domain Decomposition (FSDD)
    - Stochastic Subspace Identification (SSI)
        - Covariance-driven SSI (CovSSI)
        - Data-driven SSI (DataSSI)

- **Operational Modal Analysis - ODS-based methods**
    - Extraction of Operational Deflection Shapes (ODS) from response spectra
    - Extraction of Operational Deflection Shapes (ODS) from cross-spectral density matrices

- **Analysis indicators**
    - Modal Overlap Factor (MOF)
    - Mode overcomplexity value (MOV)
    - Mode Phase Collinearity (MPC)
    - Mode Complexity Factor (MCF)
    - Mean Phase Deviation (MPD)
    - Modal Assurance Criterion (MAC) and mode matching
    - Coordinate Modal Assurance Criterion (COMAC)
    - Enhanced Coordinate Modal Assurance Criterion (ECOMAC)
    - Frequency Response Assurance Criterion (FRAC)
    - Complex Mode Indicator Function (CMIF)
    - Power Spectrum indicator function (PSIF)

- **Modal synthesis**
    - Estimation of the FRF/Half-spectrum residuals
    - Reconstruct FRF/Half-spectrum from modal parameters

- **Modal density estimation**
  - Finite difference method
  - Global polynomial fitting
  - LOWESS
  - Cubic spline interpolation

### Visualization

- Bode plot
- 2D and 3D Nyquist plot
- Waterfall plot
- General 2D plot
- Mesh visualization
- Mesh animation

### Data exchange

- Reading and writing of UFF files (extension loaded with UFFFiles.jl)

### Interactive apps

Extension loaded with GLMakie.jl

- Free and forced responses of 1-DOF and 2-DOF systems, Newmark methods
- Measurement chain and signal processing
- Experimental and operational modal analysis

## License

MIT licensed

Copyright (C) 2026 Mathieu AUCEJO (maucejo)

