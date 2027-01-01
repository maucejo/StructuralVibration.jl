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

    # Sampling frequency of the truncated signal
    fsred = reduced_sampling_frequency(freq)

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
    reduced_sampling_frequency(freq)

Sampling frequency of the impulse responses computed from FRFs known over the frequency range of `freq`

It is about 2.56 times the width of the range, and exactly equal to the frequency resolution times the number of points of the inverse Fourier transform. Otherwise, the poles identified from the impulse responses would be scaled by the ratio of these two values.

Note: This function is not intended to be used directly
"""
function reduced_sampling_frequency(freq)
    df = (freq[end] - freq[1])/(length(freq) - 1)
    return df*round(2.56*(length(freq) - 1))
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
function compute_poles(prob::MdofProblem, order::Int, alg::LSCF; stabdiag = false)
    return poles_by_order(prob, order, alg, stabdiag = stabdiag)(order)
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
function compute_poles(prob::MdofProblem, order::Int, alg::pLSCF; stabdiag = false)
    return poles_by_order(prob, order, alg, stabdiag = stabdiag)(order)
end

"""
    poles_by_order(prob, max_order, alg; stabdiag = false)

Function returning the poles for a given model order, lower than or equal to `max_order`

For `LSCF` and `pLSCF`, the quantities that do not depend on the order are computed only once. The function must then be called with increasing orders.

Note: This function is not intended to be used directly
"""
poles_by_order(prob, max_order, alg; stabdiag = false) = order -> poles_extraction(prob, order, alg, stabdiag = stabdiag)

function poles_by_order(prob, max_order, alg::Union{LSCF, pLSCF}; stabdiag = false)
    freq = prob.freq
    Δt = 1/(2(freq[end] - freq[1]))    # Sampling interval

    H = reference_layout(alg, spectral_data(prob))
    ni = size(H, 2)
    T, V = normal_equations(H, freq, max_order)

    # Σ S'(R\S) for the current order. Each additional order adds one row of V.
    G = zero(T)
    nrows = Ref(0)

    return function (order)
        while nrows[] < order + 1
            nrows[] += 1
            Vl = @view V[:, :, nrows[]]
            mul!(G, Vl', Vl, true, true)
        end

        # Coefficients of the denominator, the last block being the identity matrix
        n = order*ni
        M = T[1:n+ni, 1:n+ni] .- @view G[1:n+ni, 1:n+ni]
        α = qr(-M[1:n, 1:n])\M[1:n, n+1:n+ni]

        # The logarithm is not defined if a root is equal to zero
        z = complex(denominator_roots(alg, α))
        p = any(iszero, z) ? fill(eltype(z)(NaN, NaN), n) : -log.(z)/Δt

        return poles_validity(p, order, freq, stabdiag)
    end
end

"""
    normal_equations(H, freq, order)

Quantities required to compute the reduced normal matrices of the LSCF and pLSCF methods for all the model orders up to `order`

For each output i, the matrices R = Re(X'X), Sᵢ = Re(X'Yᵢ) and Tᵢ = Re(Yᵢ'Yᵢ), where X[f, m] = exp(-iω[f] m Δt) and Yᵢ[f, (m, j)] = -X[f, m] Hᵢⱼ[f], are (block) Toeplitz matrices. They are deduced from their first rows and columns, i.e. from the Fourier transforms of 1, Hᵢⱼ and Σᵢ Hᵢₚ* Hᵢⱼ.

The reduced normal matrix is M = Σ (Tᵢ - Sᵢ'R⁻¹Sᵢ) = T - Σ Vᵢ'Vᵢ, where Vᵢ = L⁻¹Sᵢ and R = LL'. Since L is lower triangular, the matrices T and Vᵢ associated with a lower order are the first rows and columns of those computed here.

**Inputs**
* `H`: FRFs (no x ni x nf)
* `freq`: Frequencies (Hz)
* `order`: Maximum model order

**Outputs**
* `T`: Sum of the matrices Tᵢ (ni*(order + 1) x ni*(order + 1))
* `V`: Matrices Vᵢ (no x ni*(order + 1) x (order + 1)), the last dimension being that of the rows of Vᵢ

Note: This function is not intended to be used directly
"""
function normal_equations(H, freq, order)
    no, ni, nf = size(H)
    nmodel = order + 1
    Δt = 1/(2(freq[end] - freq[1]))

    X = cispi.(-2(freq .- freq[1]).*(0:order)'*Δt)
    C, D = real(X), imag(X)

    # R[a, m] = r(m - a)
    r = vec(sum(C, dims = 1))
    F = cholesky(Symmetric([r[abs(m - a) + 1] for a in 1:nmodel, m in 1:nmodel]), check = false)
    if !issuccess(F)
        throw(ArgumentError("The model order ($order) is too large for the number of frequency lines ($nf)"))
    end

    # S[a, (m, j)] = -s(m - a), with s(d) = Re(Σ H exp(-iω d Δt)) - Columns: d = -order:order
    Hv = reshape(H, no*ni, nf)
    HC, HD = real(Hv)*C, imag(Hv)*D
    s = [(HC .+ HD)[:, nmodel:-1:2] HC .- HD]
    S = similar(s, nmodel, no*ni, nmodel)
    for m in 1:nmodel, a in 1:nmodel
        @views S[a, :, m] .= .-s[:, m - a + nmodel]
    end
    V = permutedims(reshape(F.L\reshape(S, nmodel, :), nmodel, no, ni*nmodel), (2, 3, 1))

    # T[(a, p), (m, j)] = t(m - a), with t(d) = Re(Σ Hₚ* Hⱼ exp(-iω d Δt)) and t(-d) = t(d)'
    T = similar(s, ni*nmodel, ni*nmodel)
    for j in 1:ni, p in 1:ni
        G = vec(sum(conj.(@view H[:, p, :]).*(@view H[:, j, :]), dims = 1))
        t = C'real(G) .- D'imag(G)
        for m in 1:nmodel, a in 1:m
            T[(a - 1)*ni + p, (m - 1)*ni + j] = t[m - a + 1]
            T[(m - 1)*ni + j, (a - 1)*ni + p] = t[m - a + 1]
        end
    end

    return T, V
end

"""
    denominator_roots(alg, α)

Roots of the denominator from its coefficients `α`, without the last one, which is equal to one (`LSCF`) or to the identity matrix (`pLSCF`)

Note: This function is not intended to be used directly
"""
denominator_roots(::LSCF, α) = roots(Polynomial([vec(α); 1]))

function denominator_roots(::pLSCF, α)
    n, ni = size(α)

    # Companion matrix
    return eigvals([zeros(eltype(α), n - ni, ni) I(n - ni); -α'])
end

## Function for stabilization diagram analysis
"""
    stabilization(prob, max_order, alg; stabcrit = [0.01, 0.05], min_mac = 0.95, progress = false)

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
- `min_mac`: Minimum value of the MAC between the mode shapes at two consecutive orders (default: 0.95)
- `progress::Bool`: Boolean to indicate whether to show progress bar (default: false)

**Output**
- `sol::StabilizationAnalysis`: Data structure containing the results of the stabilization analysis

**Note**

The mode shapes are estimated from the residues of the poles (see `mode_residues`). If there is only one measurement point and one excitation point, the MAC is always equal to 1 and does not provide any information.
"""
function stabilization(prob::MdofProblem, max_order::Int, alg::Union{MdofEMA, MdofOMA} = LSCF(); stabcrit = [0.01, 0.05], min_mac = 0.95, progress = false)
    if !(0 ≤ min_mac ≤ 1)
        throw(ArgumentError("min_mac must be between 0 and 1"))
    end

    # Extract FRF and frequency from problem
    frf = spectral_data(prob)

    # Initialization
    max_order += 1 # For having stability information from order 1 to max_order
    poles = [similar(frf, i) for i in 1:max_order]
    ms = Matrix{eltype(frf)}[]
    fn = [similar(prob.freq, i) for i in 1:max_order]
    dr = [similar(prob.freq, i) for i in 1:max_order]
    modefn = fill(NaN, max_order, max_order)
    mode_stabfn = falses(max_order, max_order)
    mode_stabdr = falses(max_order, max_order)
    mode_stabms = falses(max_order, max_order)
    extract_poles = poles_by_order(prob, max_order, alg, stabdiag = true)

    p = Progress(max_order, desc = "Stabilization analysis: ", showspeed = true)
    for order in 1:max_order
        progress ? next!(p) : nothing
        try
            poles[order] .= extract_poles(order)
        catch e
            poles[order] .= fill(eltype(frf)(complex(NaN, NaN)), order)
        end

        fne, dre = poles2modal(eltype(frf).(poles[order]))
        fn[order] .= fne
        dr[order] .= dre
        modefn[1:order, order] .= fn[order]
        push!(ms, stabilization_modeshapes(prob, poles[order]))

        if order > 1
            Nm = length(fn[order-1])
            mode_stabfn[1:Nm, order-1], mode_stabdr[1:Nm, order-1] = check_stability(fn[order], fn[order-1], dr[order], dr[order-1], eltype(prob.freq).(stabcrit))
            mode_stabms[1:Nm, order-1] = check_mac(fn[order], fn[order-1], ms[order], ms[order-1], min_mac)
        end
    end

    # Remove last order (not used for stability check)
    max_order -= 1
    return StabilizationAnalysis(prob, poles[1:max_order], modefn[1:max_order, 1:max_order], mode_stabfn[1:max_order, 1:max_order], mode_stabdr[1:max_order, 1:max_order], mode_stabms[1:max_order, 1:max_order], ms[1:max_order])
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

"""
    check_mac(fn_new, fn_old, ms_new, ms_old, min_mac)

Check the stability of the mode shapes between two consecutive model orders, by comparing the modes having the closest natural frequencies, as in `check_stability`

**Inputs**
- `fn_new`, `fn_old`: Vectors of natural frequencies at the new and old model orders
- `ms_new`, `ms_old`: Mode shapes at the new and old model orders (one column per mode)
- `min_mac`: Minimum value of the MAC

**Output**
- `stabms`: Boolean vector indicating the stability of the mode shapes
"""
function check_mac(fn_new, fn_old, ms_new, ms_old, min_mac)
    stabms = falses(length(fn_old))
    valid = findall(!isnan, fn_new)
    isempty(valid) && return stabms

    for (i, f) in enumerate(fn_old)
        isnan(f) && continue
        idx = valid[argmin(abs.(fn_new[valid] .- f))]
        stabms[i] = only(mac(ms_new[:, idx], ms_old[:, i])) ≥ min_mac
    end

    return stabms
end

"""
    stability_level(stab::StabilizationAnalysis)

Stability of the poles, for each mode (row) and model order (column)
* 0: Not stable in frequency, or no pole
* 1: Stable in frequency, but not in damping
* 2: Stable in frequency and damping, but not in mode shape
* 3: Stable in frequency, damping and mode shape

Note: This function is not intended to be used directly
"""
function stability_level(stab::StabilizationAnalysis)
    (; mode_stabfn, mode_stabdr, mode_stabms) = stab

    return @. mode_stabfn*(1 + mode_stabdr*(1 + mode_stabms))
end

"""
    stabilization_modeshapes(prob, poles)

Mode shapes associated with the poles, used to compute the MAC. The residue matrix of a mode is of rank 1 in theory: its first singular vector gives the mode shape at the measurement points, or at the excitation points if they are more numerous (roving hammer test).

**Output**
* `ms`: Unscaled mode shapes (one column per pole), equal to `NaN` for the invalid poles

Note: This function is not intended to be used directly
"""
function stabilization_modeshapes(prob, poles)
    no, ni = size(spectral_data(prob))[1:2]
    ms = fill(eltype(poles)(NaN, NaN), max(no, ni), length(poles))

    valid = findall(!isnan, poles)
    isempty(valid) && return ms

    res = try
        mode_residues(prob, poles)
    catch
        # The mode shapes cannot be computed: the poles are not considered as stable
        return ms
    end

    for (k, i) in enumerate(valid)
        Ri = res[k, :, :]
        all(isfinite, Ri) || continue
        ms[:, i] .= svd(no ≥ ni ? Ri : transpose(Ri)).U[:, 1]
    end

    return ms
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

**Notes**

The residues are estimated in the least-squares sense, together with lower and upper residuals and with the residues of the conjugate poles, which are independent unknowns. These additional terms vary slowly over the frequency range: they absorb the contribution of the modes outside this range, which would otherwise be assigned to the identified modes.

They are not returned, because they have no physical meaning when taken separately, whereas `frf_reconstruction` and `half_csd_reconstruction` use the conjugates of `res`. The residuals required for the reconstruction must be computed with `compute_residuals`.

The equations are weighted according to the type of problem:
* `EMAProblem`: If the variance of the FRFs is given (see the keyword `varfrf` of `EMAProblem`), each equation is divided by the standard deviation of the FRF. Otherwise, there is no weighting. The covariance between the inputs (`covfrf`) is not used, except its diagonal.
* `OMAProblem`: The equations are divided by the norm of the half-spectrum matrix at each frequency. Since the response spectra are proportional to the square of the FRFs, the levels of the modes may differ by several orders of magnitude. The weighting prevents the residues of the weak modes from being contaminated by the dominant ones.
"""
function mode_residues(prob::MdofProblem, poles)
    # Lines used for the estimation
    lines = nonzero_lines(prob.freq)
    ω = 2π*prob.freq[lines]
    H = permutedims(spectral_data(prob)[:, :, lines], (3, 1, 2)) # Put the last dimension first for subsequent calculations
    nf, nm, ne = size(H)

    # Least-squares problem
    valid_poles = .!isnan.(poles)
    p = [poles[valid_poles]; conj.(poles[valid_poles])]
    np = length(p)

    P = [(1 ./(1im*ω .- transpose(p))) residual_terms(prob, ω)]

    # The first rows are the residues of the poles, followed by those of the conjugate poles and the residuals
    X = weighted_lstsq(P, reshape(H, nf, :), residue_weights(prob, lines))

    return reshape(X[1:(np ÷ 2), :], np ÷ 2, nm, ne)
end

# Lines used to compute the residues and the residuals, to avoid a division by zero
nonzero_lines(freq) = (freq[1] < 1. ? 2 : 1):length(freq)

"""
    residue_weights(prob::MdofProblem, lines)

Weights applied to the equations to compute the mode residues, for the frequency lines `lines`
* `EMAProblem`: Inverse of the standard deviation of each FRF (matrix nf x nm*ne), or no weighting (vector of ones) if their variance is not given
* `OMAProblem`: Inverse of the norm of the half-spectrum matrix (vector nf)

The lines at which the variance of a FRF is infinite or undefined are not taken into account. A variance equal to zero is replaced by the lowest non-zero variance of the FRF.

Note: This function is not intended to be used directly
"""
function residue_weights(prob::EMAProblem{C, R}, lines) where {C, R}
    isempty(prob.varfrf) && return ones(R, length(lines))

    w = reshape(permutedims(prob.varfrf[:, :, lines], (3, 1, 2)), length(lines), :)
    for wi in eachcol(w)
        # The weights are relative to the most accurate line
        vmin = minimum(v for v in wi if isfinite(v) && v > 0; init = R(Inf))
        for (k, v) in enumerate(wi)
            wi[k] = !isfinite(v) ? zero(R) : v ≤ vmin ? one(R) : sqrt(vmin/v)
        end
    end

    return w
end

function residue_weights(prob::OMAProblem, lines)
    S_norm = norm.(eachslice(prob.halfspec[:, :, lines], dims = 3))

    return [n > 0 ? 1/n : zero(n) for n in S_norm]
end

# Weighted least-squares solution of A*X = B, with the same weights for all the columns of B (vector), or not (matrix)
weighted_lstsq(A, B, w::AbstractVector) = (w .* A)\(w .* B)
weighted_lstsq(A, B, w::AbstractMatrix) = stack((wi .* A)\(wi .* b) for (b, wi) in zip(eachcol(B), eachcol(w)))

"""
    residual_terms(prob::MdofProblem, ω)

Basis functions of the residuals estimated together with the mode residues (matrix nf x 2)
* `EMAProblem`: Lower (1/ω²) and upper (constant) residuals
* `OMAProblem`: Lower (1/iω) and upper (iω) residuals

They are scaled to have similar amplitudes.

Note: This function is not intended to be used directly
"""
residual_terms(::EMAProblem, ω) = [(ω[1]./ω).^2 ones(length(ω))]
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

    return modal_model(prob, poles, alg; dpi)
end

"""
    modal_model(prob::EMAProblem, poles, alg::MdofEMA; dpi)

Mode shapes, residues and residuals associated with the poles

Note: This function is not intended to be used directly
"""
function modal_model(prob::EMAProblem, poles, alg::MdofEMA; dpi = [1, 1])
    # Extraction of mode shapes
    res = mode_residues(prob, poles)

    # Compute the residuals separately for accuracy
    lr, ur = compute_residuals(prob, res, poles)

    phi, ci = modeshape_extraction(res, poles, alg, dpi = dpi, modetype = RealModes())

    return EMASolution(poles, real_normalization(phi), ci, res, lr, ur)
end