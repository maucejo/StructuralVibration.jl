abstract type MdofProblem end

# Experimental Modal Analysis (EMA) - Sdof
abstract type SdofEMA end

"""
    PeakPicking

Peak picking method for Sdof modal extraction

**Fields**
* `nothing`

**References**

[1] D.J. Ewins, "Modal Testing: Theory, Practice and Application", 2nd Edition, Research Studies Press, 2000.

[2] D. J. Inman, "Engineering Vibration", 4th Edition, Pearson, 2013.
"""
struct PeakPicking <: SdofEMA end

"""
    PeakPicking

Circle fitting method for Sdof modal extraction

**Fields**
* `nothing`

**References**

[1] D.J. Ewins, "Modal Testing: Theory, Practice and Application", 2nd Edition, Research Studies Press, 2000.

[2] D. J. Inman, "Engineering Vibration", 4th Edition, Pearson, 2013.
"""
struct CircleFit <: SdofEMA end

"""
    LSFit

Least squares fitting method for Sdof modal extraction

**Fields**
* `nothing`

**Reference**

[1] A. Brandt, "Noise and Vibration Analysis: Signal Analysis and Experimental Procedures", Wiley, 2011.
"""
struct LSFit <: SdofEMA end

# Experimental Modal Analysis (EMA) - Mdof
abstract type MdofEMA end

"""
    LSCE

Least Squares Complex Exponential method for Mdof modal extraction

**Fields**
* `nothing`

**Reference**

[1] D. L. Brown, R. J. Allemang, Ray Zimmerman and M. Mergeay. "Parameter Estimation Techniques for Modal Analysis". SAE Transactions, vol. 88, pp. 828-846, 1979.
"""
struct LSCE <: MdofEMA end

"""
    LSCF

Least Squares Complex Frequency method for Mdof modal extraction

**Fields**
* `nothing`

**References**

[1] P. Guillaume, P. Verboven, S. Vanlanduit, H. Van der Auweraer, and B. Peeters, "A poly-reference implementation of the least-squares complex frequency-domain estimator". In Proceedings of IMAC XXI. Kissimmee, FL, 2003.

[2] El-Kafafy M., Guillaume P., Peeters B., Marra F., Coppotelli G. (2012).Advanced Frequency-Domain Modal Analysis for Dealing with Measurement Noise and Parameter Uncertainty. In: Allemang R., De Clerck J., Niezrecki C., Blough J. (eds) Topics in Modal Analysis I, Volume 5. Conference Proceedings of the Society for Experimental Mechanics Series. Springer, New York, NY
"""
struct LSCF <: MdofEMA end

"""
    pLSCF

Polyreference Least Squares Complex Frequency method for Mdof modal extraction

**Fields**
* `nothing`

**References**

[1] P. Guillaume, P. Verboven, S. Vanlanduit, H. Van der Auweraer, and B. Peeters, "A poly-reference implementation of the least-squares complex frequency-domain estimator". In Proceedings of IMAC XXI. Kissimmee, FL, 2003.

[2] El-Kafafy M., Guillaume P., Peeters B., Marra F., Coppotelli G. (2012).Advanced Frequency-Domain Modal Analysis for Dealing with Measurement Noise and Parameter Uncertainty. In: Allemang R., De Clerck J., Niezrecki C., Blough J. (eds) Topics in Modal Analysis I, Volume 5. Conference Proceedings of the Society for Experimental Mechanics Series. Springer, New York, NY
"""
struct pLSCF <: MdofEMA end

# Operational Modal Analysis (OMA) - Sdof
abstract type SdofOMA end

"""
    FSDD

Frequency-Spatial Domain Decomposition method for OMA modal extraction

**Fields**
* `nothing`

**Reference**

[1] L. Zhang, T. Wang and Y. Tamura. "A frequency–spatial domain decomposition (FSDD) method for operational modal analysis". Mechanical Systems and Signal Processing, 24: 1227-1239, 2010.
"""
struct FSDD <: SdofOMA end

# Operational Modal Analysis (OMA) - Mdof
abstract type MdofOMA end

"""
    CovSSI

Covariance-driven Stochastic Subspace Identification method for OMA modal extraction

**Fields**
* `nothing`

**References**

[1] C. Rainieri and G. Fabbrocino. "Operational Modal Analysis of Civil Engineering Structures: An Introduction and Guide for Applications". Springer, 2014.

[2] P. Peeters and G. De Roeck. "Reference-based stochastic subspace identification for output-only modal analysis". Mechanical Systems and Signal Processing, 13(6):855-878, 1999.

[3] L. Hermans and H. Van der Auweraer. "Modal testing and analysis of structures under operational conditions: Industrial applications". Mechanical Systems and Signal Processing, 13(2):193-216, 1999.
"""
struct CovSSI <: MdofOMA end

"""
    DataSSI

Data-driven Stochastic Subspace Identification method for OMA modal extraction

**Fields**
* `nothing`

**References**

[1] C. Rainieri and G. Fabbrocino. "Operational Modal Analysis of Civil Engineering Structures: An Introduction and Guide for Applications". Springer, 2014.

[2] P. Peeters and G. De Roeck. "Reference-based stochastic subspace identification for output-only modal analysis". Mechanical Systems and Signal Processing, 13(6):855-878, 1999.

[3] L. Hermans and H. Van der Auweraer. "Modal testing and analysis of structures under operational conditions: Industrial applications". Mechanical Systems and Signal Processing, 13(2):193-216, 1999.
"""
struct DataSSI <: MdofOMA end

## Common structures for EMA
"""
    EMAProblem(frf, freq; frange, quantity, varfrf, covfrf)

Data structure defining the inputs for EMA modal extraction methods.

**Constructor parameters**
- `frf::Array{Complex, 3}`: 3D FRF matrix (array nm x ne x nf)
- `freq::AbstractArray{Real}`: Vector of frequency values (Hz)
- `frange::Vector{Real}`: Frequency range for analysis (default: [freq[1], freq[end]])
- `quantity::ResponseQuantity`: Response quantity of the measured FRF
    * `Displacement()`: Admittance (default)
    * `Velocity()`: Mobility
    * `Acceleration()`: Accelerance
- `varfrf::Array{Real, 3}`: Variance of `frf`, of the same size, see `frf_variance` (optional, used by `poles_variance`, `mode_residues` and `compute_residuals`)
- `covfrf::Array{Complex, 4}`: Covariance of `frf` between the inputs (array nm x ne x ne x nf), see `frf_covariance` (optional, used by `poles_variance`). It replaces `varfrf`, which is deduced from it.

**Fields**
- `frf::Array{Complex, 3}`: 3D admittance matrix (array nm x ne x nf)
- `freq::AbstractArray{Real}`: Vector of frequency values (Hz)
- `quantity::ResponseQuantity`: Response quantity of the measured FRF
- `varfrf::Array{Real, 3}`: Variance of the admittance (empty if not provided)
- `covfrf::Array{Complex, 4}`: Covariance of the admittance between the inputs (empty if not provided)

**Note**
The FRF, its variance and its covariance are internally converted to admittance if needed.
"""
@show_data struct EMAProblem{C <: Complex, R <: Real} <: MdofProblem
    frf::Array{C, 3}
    freq::Vector{R}
    quantity::ResponseQuantity
    varfrf::Array{R, 3}
    covfrf::Array{C, 4}

    function EMAProblem(frf::Array{C, 3}, freq::AbstractArray{R}; frange = [freq[1], freq[end]], quantity::ResponseQuantity = Displacement(), varfrf::AbstractArray{<:Real, 3} = zeros(R, 0, 0, 0), covfrf::AbstractArray{<:Number, 4} = zeros(C, 0, 0, 0, 0)) where {C <: Complex, R <: Real}

        if !isempty(varfrf) && size(varfrf) != size(frf)
            throw(DimensionMismatch("The FRF and its variance must have the same size"))
        end

        if !isempty(covfrf)
            nm, ne, nf = size(frf)
            isempty(varfrf) || throw(ArgumentError("varfrf and covfrf cannot be given together, since the variance is deduced from the covariance"))
            size(covfrf) == (nm, ne, ne, nf) || throw(DimensionMismatch("The covariance of the FRF must be of size (nm, ne, ne, nf) = ($nm, $ne, $ne, $nf)"))

            varfrf = [real(covfrf[m, e, e, f]) for m in 1:nm, e in 1:ne, f in 1:nf]
        end

        # Correct frange to avoid division by zero, without modifying the input
        fmin = iszero(frange[1]) ? 1. : frange[1]

        # FRF post-processing - Frequency range reduction
        fidx = @. fmin ≤ freq ≤ frange[2]
        ω = 2π*freq[fidx]
        frf_red = frf[:, :, fidx]

        # Conversion to admittance
        for (f, ωf) in enumerate(ω)
            frf_red[:, :, f] ./= quantity_factor(quantity, ωf)
        end

        varfrf_red = isempty(varfrf) ? zeros(R, 0, 0, 0) : varfrf[:, :, fidx]./reshape(psd_factor.(quantity, ω), 1, 1, :)

        covfrf_red = isempty(covfrf) ? zeros(C, 0, 0, 0, 0) : covfrf[:, :, :, fidx]./reshape(psd_factor.(quantity, ω), 1, 1, 1, :)

        return new{C, R}(frf_red, freq[fidx], quantity, varfrf_red, covfrf_red)
    end
end

"""
    EMASolution(poles, ms, ci, res, lr, ur)

Structure containing the solution of the automatic experimental modal analysis using Mdof methods

**Fields**
* `poles::Vector{Complex}`: Extracted poles
* `ms::AbstractArray{Real}`: Mode shapes
* `ci::Vector{Complex}`: Scaling constants for each mode
* `res::AbstractArray{Complex}`: Residues for each mode
* `lr::Matrix{Complex}`: Lower residual
* `ur::Matrix{Complex}`: Upper residual
"""
@show_data struct EMASolution{Tp <: Complex, Tm <: Real}
    poles::Vector{Tp}
    ms::AbstractArray{Tm}
    ci::Vector{Tp}
    res::AbstractArray{Tp}
    lr::Matrix{Tp}
    ur::Matrix{Tp}
end

## Structures for EMA-SDOF modal extraction
# """
#     AutoEMASdofProblem(prob, alg; dpi, idx_m, idx_e, width, min_prom, max_prom, pks_indices)

# Structure containing the input data for automatic experimental modal analysis using Sdof methods

# **Fields**
# * `prob::EMASdofProblem`: EMA-SDOF problem containing FRF data and frequency vector
# * `alg::SdofModalExtraction`: Method to extract the poles
#     * `PeakPicking`: Peak picking method (default)
#     * `CircleFit`: Circle fitting method
#     * `LSFit`: Least squares fitting method
# * `dpi::Vector{Int}`: Driving point indices - default = [1, 1]
#     * `dpi[1]`: Driving point index on the measurement mesh
#     * `dpi[2]`: Driving point index on the excitation mesh
# * `idx_m::AbstractArray{Int}`: Indices of measurement DOFs used for residues computation (default: all measurement DOFs)
# * `idx_e::AbstractArray{Int}`: Indices of excitation DOFs used for residues computation (default: all excitation DOFs)
# * `width::Int`: Half-width of the peaks (default: 1)
# * `min_prom::Real`: Minimum peak prominence (default: 0.)
# * `max_prom::Real`: Maximum peak prominence (default: Inf)
# * `pks_indices::Vector{Int}`: Predefined peak indices (default: empty vector)
# """
# @show_data struct AutoEMASdofProblem{R <: Real}
#     prob::EMAProblem
#     alg::SdofEMA
#     dpi:: Vector{Int}
#     idx_m::AbstractArray{Int}
#     idx_e::AbstractArray{Int}
#     width::Int
#     min_prom::R
#     max_prom::R
#     pks_indices::Vector{Int}

#     AutoEMASdofProblem(prob::EMAProblem, alg::SdofEMA = PeakPicking(); dpi::Vector{Int} = [1, 1], idx_m::AbstractArray{Int} = 1:size(prob.frf, 1), idx_e::AbstractArray{Int} = 1:size(prob.frf, 2), width::Int = 1, min_prom::R = 0., max_prom::R = Inf, pks_indices::Vector{Int} = Int[]) where {R <: Real} = new{R}(prob, alg, dpi, idx_m, idx_e, width, min_prom, max_prom, pks_indices)
# end

## Structures for EMA-MDOF modal extraction
# """
#     AutoEMAMdofProblem(prob, dpi, method; modetype)

# Structure containing the input data for automatic experimental modal analysis using Mdof methods

# **Fields**
# * `prob::EMAProblem`: EMA problem containing FRF data and frequency vector
# * `order::Int`: Model order (number of poles to extract)
# * `dpi::Vector{Int}`: Driving point indices - default = [1, 1]
#     * `dpi[1]`: Driving point index on the measurement mesh
#     * `dpi[2]`: Driving point index on the excitation mesh
# * `alg::MdofEMA`: Method to extract the poles
#     * `LSCE`: Least Squares Complex Exponential method
#     * `LSCF``: Least Squares Complex Frequency method (default)
#     * `pLSCF`: Polyreference Least Squares Complex Frequency method
# * `modetype::ModeType`: Type of mode shapes to extract
#     * `:real`: Real mode shapes (default)
#     * `:complex`: Complex mode shapes
# """
# @show_data struct AutoEMAMdofProblem
#     prob::EMAProblem
#     order::Int
#     alg::MdofEMA
#     dpi:: Vector{Int}

#     AutoEMAMdofProblem(prob::EMAProblem, order::Int, alg::MdofEMA = LSCF(); dpi::Vector{Int} = [1, 1]) = new(prob, order, alg, dpi)
# end

"""
    StabilizationAnalysis(prob, poles, modefn, mode_stabfn, mode_stabdr, mode_stabms, modeshapes)

Data structure summarizing the results of the stabilization analysis.

**Fields**
- `prob::MdofProblem`: EMA-MDOF problem containing FRF data and frequency vector
- `poles::Vector{Vector{Complex}}`: Vector of vectors containing extracted poles at each model order
- `modefn::Matrix{Real}`: Matrix containing the natural frequencies (useful for plotting)
- `mode_stabfn::Matrix{Bool}`: Matrix indicating the stability of natural frequencies
- `mode_stabdr::Matrix{Bool}`: Matrix indicating the stability of damping ratios
- `mode_stabms::Matrix{Bool}`: Matrix indicating the stability of mode shapes (MAC)
- `modeshapes::Vector{Matrix{Complex}}`: Unscaled mode shapes at each model order (one column per pole)

**Note**

This structure is returned by the `stabilization` function after performing a stabilization diagram analysis and used by `stabilization_plot` for visualization.
"""
@show_data struct StabilizationAnalysis{Tc <: Complex, Tf <: Real}
    prob::MdofProblem           # EMA-MDOF problem containing FRF data and frequency vector
    poles::Vector{Vector{Tc}}   # Extracted poles at each model order
    modefn::Matrix{Tf}          # Natural frequencies (used for plotting)
    mode_stabfn::BitMatrix      # Stability of natural frequencies
    mode_stabdr::BitMatrix      # Stability of damping ratios
    mode_stabms::BitMatrix      # Stability of mode shapes
    modeshapes::Vector{Matrix{Tc}}  # Unscaled mode shapes at each model order
end

"""
    PolesSelection(poles, noccur, stdfn, stdξn)

Data structure containing the poles selected automatically from a stabilization diagram.

**Fields**
- `poles::Vector{Complex}`: Selected poles, sorted by increasing natural frequency
- `noccur::Vector{Int}`: Number of model orders at which each pole is stable
- `stdfn::Vector{Real}`: Standard deviations of the natural frequencies over the model orders (Hz)
- `stdξn::Vector{Real}`: Standard deviations of the damping ratios over the model orders

**Note**

This structure is returned by `poles_selection`.
"""
@show_data struct PolesSelection{Tc <: Complex, Tf <: Real}
    poles::Vector{Tc}
    noccur::Vector{Int}
    stdfn::Vector{Tf}
    stdξn::Vector{Tf}
end

"""
    ModeMatching(idx_exp, idx_ref, mac, dfn, unmatched_exp, unmatched_ref)

Data structure containing the result of the matching of two sets of modes.

**Fields**
- `idx_exp::Vector{Int}`: Indices of the matched experimental modes
- `idx_ref::Vector{Int}`: Indices of the corresponding reference modes
- `mac::Vector{Real}`: MAC of each pair
- `dfn::Vector{Real}`: Relative difference between the natural frequencies of each pair, (fn_exp - fn_ref)/fn_ref (`NaN` if the natural frequencies are not given)
- `unmatched_exp::Vector{Int}`: Indices of the experimental modes without corresponding reference mode
- `unmatched_ref::Vector{Int}`: Indices of the reference modes without corresponding experimental mode

**Note**

This structure is returned by `mode_matching`.
"""
@show_data struct ModeMatching{Tm <: Real, Tf <: Real}
    idx_exp::Vector{Int}
    idx_ref::Vector{Int}
    mac::Vector{Tm}
    dfn::Vector{Tf}
    unmatched_exp::Vector{Int}
    unmatched_ref::Vector{Int}
end

## Structures for OMA
"""
    OMAProblem(Gyy, freq; frange, type_data)
    OMAProblem(y, yref, t, fs, bs; frange, type_data, win, overlap)
    OMAProblem(y, t, fs, bs; frange, type_data, win, overlap)

Data structure defining the inputs for Operational Modal Analysis (OMA) methods.

**Constructor parameters**
- `Gyy::Array{Complex, 3}`: Cross-spectral density matrix of size (no, nref, nf),
- `freq::AbstractArray{Real}`: Frequency vector corresponding to the CSD matrix
- `frange::AbstractVector{Real}`: Frequency range to consider for analysis (default: full range)

**Alternative constructor parameters**
- `y::AbstractMatrix{Real}`: Matrix of measured outputs (no x nt)
- `yref::AbstractMatrix{Real}`: Matrix of reference outputs (nref x nt)
- `t::AbstractArray{Real}`: Time vector corresponding to the measurements
- `fs::Int`: Sampling frequency (Hz)
- `bs::Int`: Block size for CSD estimation
- `frange::AbstractVector{Real}`: Frequency range to consider for analysis (default: [0., fs/2.56])
- `win::Function`: Window function for CSD estimation (default: hanning)
- `overlap::Real`: Overlap ratio for CSD estimation (default: 0.)

**Fields**
- `y::AbstractMatrix{Real}`: Matrix of measured outputs (no x nt)
- `yref::AbstractMatrix{Real}`: Matrix of reference outputs (nref x nt)
- `t::AbstractArray{Real}`: Time vector corresponding to the measurements
- `fullspec::Array{Complex, 3}`: Full cross-spectral density matrix
- `halfspec::Array{Complex, 3}`: Half spectral density matrix
- `freq::AbstractArray{Real}`: Frequency vector corresponding to the half-spectrum

**Note**
- `OMAProblem(y, t, ...) = OMAProblem(y, y, t, ...)`
"""
@show_data struct OMAProblem{C <: Complex, R <: Real} <: MdofProblem
    y::Matrix{R}
    yref::Matrix{R}
    t::Vector{R}
    fullspec::Array{C, 3}
    halfspec::Array{C, 3}
    freq::Vector{R}

    function OMAProblem(Gyy::Array{C, 3}, freq::AbstractArray{R}; frange = [freq[1], freq[end]]) where {C <: Complex, R <: Real}

        # Correct frange to avoid division by zero, without modifying the input
        fmin = iszero(frange[1]) ? 1. : frange[1]

        # FRF post-processing - Frequency range reduction
        fidx = @. fmin ≤ freq ≤ frange[2]
        freq_red = freq[fidx]

        ω = 2π*freq_red
        Gyy_red = Gyy[:, :, fidx]

        # Compute half spectrum
        halfspec = half_csd(Gyy_red, freq_red)

        return new{C, R}(Matrix{eltype(freq)}(undef, 0, 0), Matrix{eltype(freq)}(undef, 0, 0), similar(freq_red, 0), Gyy_red, halfspec, freq_red)
    end

    function OMAProblem(y::Matrix{R}, yref::Matrix{R}, t::AbstractArray{R}, fs, bs; frange = [0., fs/2.56], win = hanning, overlap = 0.) where {R <: Real}

        # Compute half power spectral density matrix
        # Gyy[i, j, :] = E[Y_i Yref_j*] - size (no, nref, nf)
        Gyy, freq = csd(y, yref, bs, win, fs = fs, overlap = overlap)

        # Correct frange to avoid division by zero, without modifying the input
        fmin = iszero(frange[1]) ? 1. : frange[1]

        # FRF post-processing - Frequency range reduction
        fidx = @. fmin ≤ freq ≤ frange[2]
        freq_red = freq[fidx]
        Gyy_red = Gyy[:, :, fidx]

        # Compute half spectrum
        halfspec = half_csd(y, yref, freq_red, fs, bs)

        return new{Complex{R}, R}(y, yref, collect(t), Gyy_red, halfspec, freq_red)
    end

    OMAProblem(y::Matrix{R}, t::AbstractArray{R}, fs, bs; frange = [0., fs/2.56], win = hanning, overlap = 0.) where {R <: Real} = OMAProblem(y, y, t, fs, bs; frange = frange, win = win, overlap = overlap)
end

"""
    OMASolution(poles, ms, res, lr, ur)

Structure containing the modal model obtained from an operational modal analysis

**Fields**
* `poles::Vector{Complex}`: Extracted poles
* `ms::Matrix{Complex}`: Mode shapes, whose largest component is equal to 1. They are not mass-normalized, since the excitation is unknown.
* `res::Array{Complex, 3}`: Residues of the half-spectrum for each mode (empty for `FSDD`)
* `lr::Matrix{Complex}`: Lower residual of the half-spectrum
* `ur::Matrix{Complex}`: Upper residual of the half-spectrum

**Note**

This structure is returned by `oma_app`. The half-spectrum is reconstructed with `half_csd_reconstruction(res, poles, freq; lr, ur)`.
"""
@show_data struct OMASolution{T <: Complex}
    poles::Vector{T}
    ms::Matrix{T}
    res::Array{T, 3}
    lr::Matrix{T}
    ur::Matrix{T}
end

"""
    ModalIndicators(mpc, mcf, mpd, mov, mof, mac, frac)

Structure containing the indicators of a modal model, computed by `ema_app` and `oma_app`

**Fields**
* `mpc::Vector{Real}`: Mode phase collinearity of each mode (see `mpc`)
* `mcf::Vector{Real}`: Mode complexity factor of each mode (see `mcf`)
* `mpd::Vector{Real}`: Mode phase deviation of each mode, in radians (see `mpd`)
* `mov::Vector{Real}`: Mode overcomplexity value of each mode (see `mov`). Empty in OMA, since the scaling of the mode shapes is unknown.
* `mof::Vector{Real}`: Modal overlap factor of each mode (see `mof`). It is equal to `NaN` if there is only one mode.
* `mac::Matrix{Real}`: MAC matrix of the mode shapes (see `mac`)
* `frac::Matrix{Real}`: FRAC between the measured and reconstructed FRFs or half-spectra, for each output (row) and input or reference (column) (see `frac`). Empty for `FSDD`, which does not give any residue.

**Note**

The indicators `mpc`, `mcf` and `mpd` are computed from complex mode shapes. They must not be computed from the mode shapes of an `EMASolution`, which are real.
"""
@show_data struct ModalIndicators{T <: Real}
    mpc::Vector{T}
    mcf::Vector{T}
    mpd::Vector{T}
    mov::Vector{T}
    mof::Vector{T}
    mac::Matrix{T}
    frac::Matrix{T}
end

"""
    spectral_data(prob::MdofProblem)

Return the spectral data used by the Mdof modal extraction methods
* `EMAProblem`: FRF matrix `frf`
* `OMAProblem`: half-spectrum matrix `halfspec`
"""
spectral_data(prob::EMAProblem) = prob.frf
spectral_data(prob::OMAProblem) = prob.halfspec

## Mode shape types (see `modeshape_extraction`)
"""
    ModeType

Abstract type of the mode shapes extracted from the residues (see `modeshape_extraction`)
"""
abstract type ModeType end

"""
    ComplexModes()

EMA - Complex mode shapes, obtained by scaling the residues by the square root of the driving point residue (default)
"""
struct ComplexModes <: ModeType end

"""
    RealModes()

EMA - Mode shapes of `ComplexModes()` scaled to unit modal mass, to be converted into real mode shapes
"""
struct RealModes <: ModeType end

"""
    OMAModes()

OMA - Mode shapes given by the first left singular vectors of the residue matrices
"""
struct OMAModes <: ModeType end

## Maximum likelihood estimation based on the modal model
"""
    MLMM(; maxiter = 50, tol = 1e-10, modetype = ComplexModes(), reciprocity = false, reject = false)

Maximum Likelihood estimation based on the Modal Model, which refines the poles and the residues identified by another method (see `solve(prob::EMAProblem, poles, alg::MLMM)`)

**Fields**
* `maxiter::Int`: Maximum number of iterations (default: 50)
* `tol::Real`: The algorithm stops when the relative decrease of the cost is lower than `tol` (default: 1e-10)
* `modetype::ModeType`: Constraint on the residues
    * `ComplexModes()`: No constraint (default)
    * `RealModes()`: Purely imaginary residues, i.e. real mode shapes (proportional damping)
* `reciprocity::Bool`: Imposes the symmetry of the residues and of the residuals between the driving points (default: false)
* `reject::Bool`: Removes, during the iterations, the modes whose mass sensitivity is positive at one of the driving points, which are not physical (default: false)

**Notes**

* `MLMM` has no model order, and is thus not a method to extract the poles (`MdofEMA`).
* `modetype` only applies to the residues. Whatever its value, the mode shapes `ms` of the `EMASolution` are real and mass-normalized, as for the other methods. With `ComplexModes()`, the complex mode shapes are obtained from the residues: `modeshape_extraction(sol.res, sol.poles, LSCF(); dpi)[1]`, where `sol` is the `EMASolution`.

**References**

[1] M. El-Kafafy, B. Peeters, P. Guillaume and T. De Troyer. "Constrained maximum likelihood modal parameter identification applied to structural dynamics". Mechanical Systems and Signal Processing, 72-73, pp. 567-589, 2016.

[2] M. El-Kafafy, B. Peeters, T. Geluk and P. Guillaume. "The MLMM modal parameter estimation method: A new feature to maximize modal model robustness". Mechanical Systems and Signal Processing, 120, pp. 465-485, 2019.
"""
@show_data struct MLMM{T <: Real, M <: ModeType}
    maxiter::Int
    tol::T
    modetype::M
    reciprocity::Bool
    reject::Bool

    function MLMM(; maxiter::Int = 50, tol::T = 1e-10, modetype::M = ComplexModes(), reciprocity::Bool = false, reject::Bool = false) where {T <: Real, M <: ModeType}
        maxiter > 0 || throw(ArgumentError("The maximum number of iterations must be positive"))
        tol > 0 || throw(ArgumentError("The tolerance must be positive"))
        modetype isa OMAModes && throw(ArgumentError("The type of mode shapes must be ComplexModes() or RealModes()"))

        return new{T, M}(maxiter, tol, modetype, reciprocity, reject)
    end
end

"""
    MLMMSolution(sol, varfn, varξn, cost0, cost, niter, converged, kept)

Structure containing the modal parameters refined by the MLMM method

**Fields**
* `sol::EMASolution`: Poles, mode shapes, scaling constants, residues and residuals
* `varfn::Vector{Real}`: Variances of the natural frequencies (Hz²). Empty if the variance of the FRFs is not given.
* `varξn::Vector{Real}`: Variances of the damping ratios. Empty if the variance of the FRFs is not given.
* `cost0::Real`: Value of the cost function for the initial poles
* `cost::Real`: Final value of the cost function
* `niter::Int`: Number of iterations
* `converged::Bool`: Indicates whether the algorithm has converged
* `kept::Vector{Int}`: Indices of the initial poles that are kept, `NaN` included in the numbering. All the valid ones, unless `reject = true`.

**Note**

If the variance of the FRFs is given and if the model is exact, the expected value of the final cost is close to twice the number of measured values (number of FRFs times number of frequency lines), minus the number of real parameters. A much higher value reveals a model error, e.g. a missing mode or leakage.
"""
@show_data struct MLMMSolution{S <: EMASolution, T <: Real}
    sol::S
    varfn::Vector{T}
    varξn::Vector{T}
    cost0::T
    cost::T
    niter::Int
    converged::Bool
    kept::Vector{Int}
end

## Averaging methods of the Sdof OMA and ODS mode shapes (see `ods` and `modes_extraction(prob, ::FSDD)`)
"""
    AveragingMethod

Abstract type of the methods used to average the candidate mode shapes around a peak (see `ods` and `modes_extraction`)
"""
abstract type AveragingMethod end

"""
    SVWeightedAvg()

Average weighted by the first singular value of the CSD matrix (default)
"""
struct SVWeightedAvg <: AveragingMethod end

"""
    LinearAvg()

Arithmetic (unweighted) average
"""
struct LinearAvg <: AveragingMethod end
