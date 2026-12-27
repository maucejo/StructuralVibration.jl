"""
    poles_extraction(prob::EMAProblem, alg)
    poles_extraction(prob::MdofProblem, order, alg; stabdiag)

Extract poles from the Bode diagram fitting method

**Inputs**
* `prob::EMAProblem`: EMA problem containing FRF data and frequency vector
* `order`: Order of the model (only for Mdof methods)
* `alg`: Algorithm to extract the poles
    * Sdof methods:
        * `PeakPicking`: Peak picking method (default for Sdof methods)
        * `CircleFit`: Circle fitting method
        * `LSFit`: Least squares fitting method
    * Mdof methods:
        * `LSCF`: Least Squares Complex Frequency method (default for Mdof methods)
        * `pLSCF`: Polyreference Least Squares Complex Frequency method
        * `LSCE`: Least Squares Complex Exponential method (only for Mdof methods)
* `stabdiag::Bool`: Boolean to indicate the function is used to build a stability diagram (Only for Mdof methods, default: false)

**Outputs**
* `poles`: Vector of extracted complex poles

**Note**
- For Sdof methods, the natural frequencies and damping ratios are extracted from each FRF (each row of the matrix) and then averaged. The number of FRF used for averaging are those having the maximum (and same) number of peaks detected.
"""
function poles_extraction(prob::MdofProblem, order::Int, alg::MdofEMA = LSCF(); stabdiag = false)

    return compute_poles(prob, order, alg, stabdiag = stabdiag)
end

"""
    compute_poles(prob, order, alg = LSCE(); stabdiag, weighting)

Perform Least Squares Complex Exponential (LSCE) method to extract complex poles from Frequency Response Function (FRF) data.

**Inputs**
- `prob`: EMAMdofProblem containing FRF data and frequency vector
- `order::Int`: Model order (number of poles to extract)
- `alg::LSCE`: Modal extraction method
- `stabdiag`: Boolean to indicate the function is used to build a stability diagram (default: false)

**Output**
- `poles`: Vector of extracted complex poles
"""
@views function compute_poles(prob::MdofProblem, order::Int, alg::LSCE; stabdiag = false)
    # Extract FRF and frequency from problem
    frf = spectral_data(prob)
    freq = prob.freq

    # Approximate sampling frequency of the truncated signal
    fsred = 2.56*(freq[end]-freq[1])

    # Impulse function calculation
    no, ni, nf = size(frf)
    FRF = reshape(frf, (no*ni, nf))
    Hk = impulse_response(FRF, freq, fsred)

    # Model order and number of samples
    n = 2order
    nsamples = 10n # Number of samples used for the identification

    # Preallocation
    H0 = similar(Hk, nsamples, n+1)
    A = similar(Hk, nsamples*no*ni, n)
    b = similar(Hk, nsamples*no*ni)
    for (k, hk) in enumerate(eachrow(Hk))
        # Hankel matrix construction
        H0 .= Hankel(hk[1:nsamples], hk[nsamples:nsamples+n])

        # Construct A and b
        A[(1:nsamples) .+ (k-1)*nsamples, :] .= H0[:, 1:end-1]
        b[(1:nsamples) .+ (k-1)*nsamples] .= -H0[:, end]
    end

    # Compute the coefficients of the characteristic polynomial
    α = [qr(A)\b; 1.]

    # Compute the poles
    V = roots(Polynomial(α))
    p = log.(V)*fsred

    return poles_validity(p, order, freq, stabdiag)
end

"""
    compute_poles(prob, order, alg = LSCF(); stabdiag)

Perform Least Squares Complex Frequency (LSCF) method to extract complex poles from Frequency Response Function (FRF) data.

**Inputs**
- `prob`: EMAMdofProblem containing FRF data and frequency vector
- `order::Int`: Model order (number of poles to extract)
- `alg::LSCF`: Modal extraction method
- `stabdiag`: Boolean to indicate the function is used to build a stability diagram (default: false)

**Output**
- `poles`: Vector of extracted complex poles

**Reference**
[1] El-Kafafy M., Guillaume P., Peeters B., Marra F., Coppotelli G. (2012).Advanced Frequency-Domain Modal Analysis for Dealing with Measurement Noise and Parameter Uncertainty. In: Allemang R., De Clerck J., Niezrecki C., Blough J. (eds) Topics in Modal Analysis I, Volume 5. Conference Proceedings of the Society for Experimental Mechanics Series. Springer, New York, NY
"""
@views function compute_poles(prob::MdofProblem, order::Int, alg::LSCF; stabdiag = false)
    # Extract FRF and frequency from problem
    frf = spectral_data(prob)
    freq = prob.freq

    # FRF post-processing - Reshape FRF matrix
    (no, ni, nf) = size(frf)
    FRF = reshape(frf, (no*ni, nf))  # each row = one FRF across frequencies

    # LSCF computation - stable numerics
    ω = 2(freq .- freq[1])                # Reduced angular frequency
    Δt = 1/(2(freq[end] - freq[1]))    # Sampling interval
    modelOrder = 0:order
    nmodel = order + 1

    # Build basis matrix X0 (nf x nmodel), complex
    # Use the same basis as original: exp.(-1im*ω*modelOrder'*Δt) with ω = 2π*(f - f1)
    X0 = cispi.(-ω*modelOrder'*Δt)  # nf x nmodel
    Rk = real(X0'X0)

    # Preallocation
    M = zeros(eltype(freq), nmodel, nmodel)
    Yk = similar(X0)
    Sk = similar(M)
    Tk = similar(M)

    # Process each FRF (each row of FRF is length nf)
    for Hk in eachrow(FRF)
        # Build Yk, Sk, Tk
        @. Yk = -Hk*X0
        Sk .= real(X0'Yk)
        Tk .= real(Yk'Yk)

        # Accumulate robust contribution to M
        M .+= (Tk .- Sk'*(Rk\Sk))
    end

    # Extract submatrices for denominator solve
    A = -M[1:order, 1:order]
    b = M[1:order, nmodel]
    α = [qr(A)\b; 1.]

    # Compute poles from polynomial roots
    V = eltype(FRF).(roots(Polynomial(α)))
    p = similar(frf, order)
    try
        p .= -log.(V)/Δt
    catch e
        return fill(complex(NaN, NaN), order)
    end

    return poles_validity(p, order, freq, stabdiag)
end

"""
    compute_poles(prob, order, alg = pLSCF(); stabdiag)

Perform Polyreference Least Squares Complex Frequency (pLSCF) method to extract complex poles from Frequency Response Function (FRF) data.

**Inputs**
- `prob`: EMAMdofProblem containing FRF data and frequency vector
- `order::Int`: Model order (number of poles to extract)
- `alg::pLSCF`: Modal extraction method
- `frange`: Frequency range for analysis (default: [freq[1], freq[end]])
- `stabdiag`: Boolean to indicate the function is used to build a stability diagram (default: false)

**Output**
- `poles`: Vector of extracted complex poles

**Reference**

[1] El-Kafafy M., Guillaume P., Peeters B., Marra F., Coppotelli G. (2012).Advanced Frequency-Domain Modal Analysis for Dealing with Measurement Noise and Parameter Uncertainty. In: Allemang R., De Clerck J., Niezrecki C., Blough J. (eds) Topics in Modal Analysis I, Volume 5. Conference Proceedings of the Society for Experimental Mechanics Series. Springer, New York, NY
"""
@views function compute_poles(prob::MdofProblem, order::Int, alg::pLSCF; stabdiag = false)
    # Extract FRF and frequency from problem
    frf = spectral_data(prob)
    freq = prob.freq

    # FRF post-processing - Reshape FRF matrix
    (no, ni, nf) = size(frf)
    if ni > no
        frf = permutedims(frf, (2, 1, 3))
        (no, ni, nf) = size(frf)
    end

    # pLSCF computation
    ω = 2(freq .- freq[1]) # Reduced angular frequency
    Δt = 1/(2(freq[end] - freq[1])) # Sampling interval
    modelOrder = 0:order
    nmodel = order + 1

    # Reduced normal equation computation
    X0 = cispi.(-ω*modelOrder'*Δt)
    R0 = real(X0'X0)

    # Preallocation
    M = zeros(eltype(freq), ni*nmodel, ni*nmodel)
    Y0 = similar(X0, nf, ni*nmodel)
    H0 = similar(X0, ni, nf)
    S0 = similar(X0, nmodel, ni*nmodel)
    T0 = similar(M)

    for i in 1:no
        H0 .= frf[i, :, :]

        for f in 1:nf
            Y0[f, :] .= -kron(X0[f, :], H0[:, f])
        end

        # Build R0, S0, T0
        S0 .= real(X0'Y0)
        T0 .= real(Y0'Y0)

        # Accumulation of M
        M .+= (T0 .- S0'*(R0\S0))
    end

    # Computation of the coefficients of the denominator
    A = -M[1:order*ni, 1:order*ni]
    b = M[1:order*ni, (order*ni + 1):nmodel*ni]

    # Check condition number for better numerical stability
    # if cond(A) > 1e12
    #     # Use SVD for better stability
    #     F = svd(A)
    #     # Filter out very small singular values
    #     tol = maximum(F.S) * eps(eltype(F.S)) * max(size(A)...)
    #     inv_S = [s > tol ? 1/s : 0.0 for s in F.S]
    #     α = F.V * Diagonal(inv_S) * F.U' * b
    # else
    α = qr(A)\b
    # end

    # Construct the companion matrix
    Id = I(ni*(order - 1))
    Ze = zeros(ni*(order - 1), ni)
    C = vcat(hcat(Ze, Id), -α')

    # Pole calculation
    p = similar(frf, ni*order)
    try
        p .= -log.(eigvals(C))/Δt
    catch e
        return fill(eltype(frf)(complex(NaN, NaN)), order)
    end

    return poles_validity(p, order, freq, stabdiag)
end

## Function for stabilization diagram analysis
"""
    stabilization(prob, max_order, alg; stabcrit, progress)

Perform stabilization diagram analysis using the specified modal extraction method.

**Inputs**
- `prob::MdofProblem`: EMA-MDOF problem containing FRF data and frequency vector
- `max_order::Int`: Maximum model order for the stabilization analysis
- `alg::Union{MdofEMA, MdofOMA}`: Modal extraction algorithm
    - EMA algorithms:
        - `LSCE()`: Least Squares Complex Exponential method
        - `LSCF()`: Least Squares Complex Frequency method (default)
        - `pLSCF()`: Polyreference Least Squares Complex Frequency method
    - OMA algorithms:
        - `CovSSI()`: Covariance-based SSI method
        - `DataSSI()`: Data-based SSI method
- `frange`: Frequency range for analysis (default: [freq[1], freq[end]])
- `stabcrit`: Vector containing the stability criteria for natural frequencies and damping ratios (default: [0.01, 0.05])
- `progress::Bool`: Boolean to indicate whether to show progress bar (default: false)

**Output**
- `sol::EMAMdofStabilization`: Data structure containing the results of the stabilization analysis
"""
function stabilization(prob::MdofProblem, max_order::Int, alg::Union{MdofEMA, MdofOMA} = LSCF(); stabcrit = [0.01, 0.05], progress = false)

    # Extract FRF and frequency from problem
    frf = spectral_data(prob)

    # Initialization
    max_order += 1 # For having stability information from order 1 to max_order
    poles = [similar(frf, i) for i in 1:max_order]
    fn = [similar(prob.freq, i) for i in 1:max_order]
    dr = [similar(prob.freq, i) for i in 1:max_order]
    modefn = fill(NaN, max_order, max_order)
    mode_stabfn = falses(max_order, max_order)
    mode_stabdr = falses(max_order, max_order)

    p = Progress(max_order, desc = "Stabilization analysis: ", showspeed = true)
    for order in 1:max_order
        progress ? next!(p) : nothing
        try
            poles[order] .= poles_extraction(prob, order, alg, stabdiag = true)
        catch e
            poles[order] .= fill(eltype(frf)(complex(NaN, NaN)), order)
        end

        fne, dre = poles2modal(eltype(frf).(poles[order]))
        fn[order] .= fne
        dr[order] .= dre
        modefn[1:order, order] .= fn[order]

        if order > 1
            Nm = length(fn[order-1])
            mode_stabfn[1:Nm, order-1], mode_stabdr[1:Nm, order-1] = check_stability(fn[order], fn[order-1], dr[order], dr[order-1], eltype(prob.freq).(stabcrit))
        end
    end

    # Remove last order (not used for stability check)
    max_order -= 1
    return StabilizationAnalysis(prob, poles[1:max_order], modefn[1:max_order, 1:max_order], mode_stabfn[1:max_order, 1:max_order], mode_stabdr[1:max_order, 1:max_order])
end

"""
    check_stability(fn_new, fn_old, dr_new, dr_old, stabcrit)

Check the stability of natural frequencies and damping ratios between two consecutive model orders.

**Inputs**
- `fn_new`: Vector of natural frequencies at the new model order
- `fn_old`: Vector of natural frequencies at the old model order
- `dr_new`: Vector of damping ratios at the new model order
- `dr_old`: Vector of damping ratios at the old model order
- `stabcrit`: Vector containing the stability criteria for natural frequencies and damping ratios

**Outputs**
- `stabfn`: Boolean vector indicating the stability of natural frequencies
- `stabdr`: Boolean vector indicating the stability of damping ratios
"""
function check_stability(fn_new, fn_old, dr_new, dr_old, stabcrit)
    Nmodes_old = length(fn_old)
    stabfn = falses(Nmodes_old)
    stabdr = falses(Nmodes_old)

    if all(isnan.(fn_new))
        return stabfn, stabdr
    end

    for i in 1:Nmodes_old
        if isnan(fn_old[i])
            continue
        end

        # Find closest mode in new order
        idx = argmin(skipnan(abs.(fn_new .- fn_old[i])))

        # Compute differences
        dfn = abs(fn_new[idx] - fn_old[i])
        drn = abs(dr_new[idx] - dr_old[i])

        # Check frequency stability
        stabfn[i] = dfn ≤ stabcrit[1]*fn_old[i]

        # Check damping ratio stability
        stabdr[i] = drn ≤ stabcrit[2]*dr_old[i]
    end

    return stabfn, stabdr
end

## Mode extraction functions
"""
    mode_residues(prob, poles)

Compute the residues of a frequency response function (FRF) or of a half-spectrum given its poles.

**Inputs**
- `prob::MdofProblem`: Structure containing the FRF or the half-spectrum data and the frequency vector
- `poles`: Vector of complex poles

**Output**
- `res`: Residues corresponding to each pole

**Note**

The residues are estimated in the least-squares sense. For an `OMAProblem`, the levels of the modes may differ by several orders of magnitude, since the response spectra are proportional to the square of the FRFs. To prevent the residues of the weak modes from being contaminated by the dominant ones, the equations are divided by the norm of the half-spectrum matrix at each frequency, and the lower and upper residuals are estimated together with the residues.

These residuals are not returned, because they are only meaningful with the residues of the conjugate poles, which are estimated independently, whereas `half_csd_reconstruction` uses the conjugates of `res`. The residuals required for the reconstruction must be computed with `compute_residuals`.
"""
function mode_residues(prob::MdofProblem, poles)
    # Extract FRF and frequency from problem
    frf = spectral_data(prob)
    freq = prob.freq

    # Correct frange to avoid division by zero
    if freq[1] < 1.
        freq_red = freq[2:end]
        frf_red = permutedims(frf[:, :, 2:end], (3, 1, 2)) # Put the last dimension first for subsequent calculations
    else
        freq_red = freq
        frf_red = permutedims(frf, (3, 1, 2)) # Put the last dimension first for subsequent calculations
    end
    nm, ne = size(frf_red)[2:3]
    ω = 2π*freq_red

    # Least-squares problem
    valid_poles = .!isnan.(poles)
    p = [poles[valid_poles]; conj.(poles[valid_poles])]
    np = length(p)

    w = residue_weights(prob, frf_red)
    P = w .* [(1 ./(1im*ω .- transpose(p))) residual_terms(prob, ω)]

    # The residues are computing separately for the sake of accuracy
    res = similar(frf_red, np ÷ 2, nm, ne)
    for i in 1:ne
        # The first rows are the residues of the poles, followed by those of the conjugate poles and the residuals
        res[:, :, i] .= (P\(w .* frf_red[:, :, i]))[1:(np ÷ 2), :]
    end

    return res
end

"""
    residue_weights(prob::MdofProblem, H)

Weights applied to each frequency line of `H` (array nf x nm x ne) to compute the mode residues
* `EMAProblem`: No weighting
* `OMAProblem`: Inverse of the norm of the half-spectrum matrix

Note: This function is not intended to be used directly
"""
residue_weights(::EMAProblem, H) = ones(real(eltype(H)), size(H, 1))

function residue_weights(::OMAProblem, H)
    H_norm = norm.(eachslice(H, dims = 1))

    return [n > 0 ? 1/n : zero(n) for n in H_norm]
end

"""
    residual_terms(prob::MdofProblem, ω)

Basis functions of the residuals estimated together with the mode residues (matrix nf x nr)
* `EMAProblem`: None
* `OMAProblem`: Lower (1/iω) and upper (iω) residuals, scaled to have similar amplitudes

Note: This function is not intended to be used directly
"""
residual_terms(::EMAProblem, ω) = zeros(complex(eltype(ω)), length(ω), 0)
residual_terms(::OMAProblem, ω) = [ω[1]./(1im*ω) 1im*ω/ω[end]]

"""
    modeshape_extraction(prob, poles, alg; dpi)
    modeshape_extraction(residues, poles, alg; dpi, modetype)

Extract mode shapes using Sdof approximation

**Inputs**
* `prob::EMAProblem`: EMA problem containing FRF data and frequency vector
* `poles`: Vector of complex poles
* `alg::SdofModalExtraction` or `alg::MdofEMA`: Modal extraction algorithm
* `dpi`: Driving point indices - default = [1, 1]
    * `dpi[1]`: Driving point index on the measurement mesh
    * `dpi[2]`: Driving point index on the excitation mesh
* `modetype::ModeType`: Type of mode shape (only for Mdof methods)
    - `ComplexModes()`: EMA - Complex mode shapes (default)
    - `RealModes()`: EMA - Mode shapes scaled to unit modal mass (real mode shapes)
    - `OMAModes()`: OMA

**Output**
* `ms`: Mode shapes
* `ci`: Scaling factors vector (only for Mdof methods)

**Note**
- If the number of measurement points is less than the number of excitation points, the mode shapes are estimated at the excitation points (roving hammer test). Otherwise, the mode shapes are estimated at the measurement points (roving accelerometer test).
- The `alg` argument is here for performing multiple dispatch but is not used in the function.
- If `modetype` is set to `OMAModes()`, the mode shapes correspond to the first left singular vectors of the residues matrices (see Ref. [2]).

**References**
[1] M. Géradin and D. J. Rixen. "Mechanical Vibrations: Theory and Application to Structural Dynamics". 3rd. Edition, Wiley, 2015.

[2] C. Rainieri and G. Fabbrocino. "Operational Modal Analysis of Civil Engineering Structures: An Introduction and Guide for Applications". Springer, 2014.

[3] P. Verboven. "Frequency-domain system identification for modal analysis". PhD thesis, Katholieke Universiteit Leuven, 2002.
"""
function modeshape_extraction(residues, poles::Vector{T}, alg::MdofEMA; dpi = [1, 1], modetype::ModeType = ComplexModes()) where {T <: Complex}

    # Data preparation
    np, nm, ne = size(residues)
    if nm < ne
        # Roving hammer test
        Res = permutedims(residues, (3, 1, 2))
        dpi = [dpi[2], dpi[1]]
        nm = ne
    else
        # Roving accelerometer test
        Res = permutedims(residues, (2, 1, 3))
    end

    # Modal constant initialization
    ci = ones(eltype(Res), np)
    ms = similar(Res, nm, np)
    extract_modeshapes!(ms, ci, modetype, Res, poles, dpi)

    return ms, ci
end

"""
    extract_modeshapes!(ms, ci, modetype::ModeType, Res, poles, dpi)

Compute in place the mode shapes `ms` and the scaling factors `ci` from the residues `Res` (array nm x np x ne)

Note: This function is not intended to be used directly
"""
function extract_modeshapes!(ms, ci, ::ComplexModes, Res, poles, dpi)
    # Scaling factor calculation
    sqR = sqrt.(Res[dpi[1], :, dpi[2]])
    sqR[abs.(sqR) .≤ eps()] .= one(poles[1]) # Avoid division by zero

    # Mode shape extraction
    ms .= Res[:, :, dpi[2]] ./ transpose(sqR)

    return ms, ci
end

function extract_modeshapes!(ms, ci, ::RealModes, Res, poles, dpi)
    extract_modeshapes!(ms, ci, ComplexModes(), Res, poles, dpi)

    # Scaling mode shapes to unit modal mass
    fn, ξn = poles2modal(poles)
    ωn = 2π*fn
    @. ci /= 2im*ωn*√(1. - ξn^2)
    ms ./= sqrt.(transpose(ci))

    return ms, ci
end

# OMA - See Ref. [2, 3] of `modeshape_extraction`
function extract_modeshapes!(ms, ci, ::OMAModes, Res, poles, dpi)
    # The residue matrix of a mode is of rank 1 in theory: its first left singular vector is the mode shape
    for i in axes(Res, 2)
        ms[:, i] .= svd(Res[:, i, :]).U[:, 1]
    end

    return ms, ci
end

# """
#     solve(prob_ema::AutoEMASdofProblem)
#     solve(prob_ema::AutoEMAMdofProblem, order::Int; stabdiag, weighting)

# Solve automatically experimental modal analysis problem using Sdof or Mdof methods

# **Inputs**
# * `prob_ema`: Structure containing the input data for automatic experimental modal analysis using Sdof methods

# **Outputs**
# * `sol::EMASolution`: Structure containing the solution of the automatic experimental modal analysis using Sdof methods
# """
# function solve(prob_ema::AutoEMAMdofProblem)
#     # Unpack problem data
#     (; prob, order, dpi, alg) = prob_ema

#     # Extraction of natural frequencies and damping ratios
#     poles = poles_extraction(prob, order, alg)

#     # Extraction of mode shapes
#     res = mode_residues(prob, poles)

#     # Compute the residuals separately for accuracy
#     lr, ur = compute_residuals(prob, res, poles)

#     phi, ci = modeshape_extraction(res, poles, alg, dpi = dpi, modetype = RealModes())

#     return EMASolution(poles, real_normalization(phi), ci, res, lr, ur)
# end

"""
    solve(prob::EMAProblem, order, alg::MdofEMA = LSCF(); dpi)

Solve automatically experimental modal analysis problem using Mdof methods

**Inputs**
* `prob::EMAProblem`: EMA problem containing FRF data and frequency vector
* `order`: Order of the model (number of modes to extract)
* `alg::MdofEMA`: Modal extraction algorithm (default: LSCF())
* `dpi`: Driving point indices - default = [1, 1]
    * `dpi[1]`: Driving point index on the measurement mesh
    * `dpi[2]`: Driving point index on the excitation mesh

**Output**
* `sol::EMASolution`: Structure containing the solution of the experimental modal analysis using Mdof methods
"""
function solve(prob::EMAProblem, order, alg::MdofEMA = LSCF(); dpi = [1, 1])
    # Extraction of natural frequencies and damping ratios
    poles = poles_extraction(prob, order, alg)

    # Extraction of mode shapes
    res = mode_residues(prob, poles)

    # Compute the residuals separately for accuracy
    lr, ur = compute_residuals(prob, res, poles)

    phi, ci = modeshape_extraction(res, poles, alg, dpi = dpi, modetype = RealModes())

    return EMASolution(poles, real_normalization(phi), ci, res, lr, ur)
end