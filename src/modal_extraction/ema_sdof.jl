"""
    poles_extraction(prob::EMAProblem, alg; width, min_prom, max_prom, pks_indices, scaling)
    poles_extraction(prob::EMAProblem, order, alg; stabdiag)

Extract poles using Sdof or Mdof experimental modal analysis methods

**Inputs**
* `prob::EMAProblem` or `prob::MdofProblem`: EMA problem containing FRF data and frequency vector
* `order`: Order of the model (only for Mdof methods)
* `alg`: Algorithm to extract the poles
    * Sdof methods:
        * `PeakPicking`: Peak picking method
        * `CircleFit`: Circle fitting method
        * `LSFit`: Least squares fitting method (default for Sdof methods)
    * Mdof methods:
        * `LSCF`: Least Squares Complex Frequency method (default for Mdof methods)
        * `pLSCF`: Polyreference Least Squares Complex Frequency method
        * `LSCE`: Least Squares Complex Exponential method (only for Mdof methods)
* `stabdiag::Bool`: Boolean to indicate the function is used to build a stability diagram (Only for Mdof methods, default: false)
* `width::Int`: Half-width of the peaks (only for Sdof methods, default: 1)
* `min_prom::Real`: Minimum peak prominence (only for Sdof methods, default: 0. dB)
* `max_prom::Real`: Maximum peak prominence (only for Sdof methods, default: Inf)
* `pks_indices::Vector{Int}`: Indices of peaks to consider (only for Sdof methods, default: empty vector)

**Outputs**
* `poles`: Vector of extracted complex poles

**Note**
- For Sdof methods, the natural frequencies and damping ratios are extracted from each FRF and then averaged. The average is weighted by the squared magnitude of the FRFs at the peak, since the variance of a pole is inversely proportional to it. The sensors close to a node of a mode, whose FRFs are dominated by the noise and by the other modes, have thus almost no influence on its pole. The FRFs from which the pole cannot be extracted are discarded.
"""
function poles_extraction(prob::EMAProblem, alg::SdofEMA = LSFit(); width::Int = 1, min_prom = 0., max_prom = Inf, pks_indices = Int[])
    # Extract FRF and frequency from problem
    frf = prob.frf
    freq = prob.freq
    # (; frf, freq) = prob

    no, ni, nf = size(frf)
    Hr = reshape(frf, no*ni, nf)

    # Estimate the number of peaks in the FRF
    pks = detect_peaks(Hr, width, min_prom, max_prom, pks_indices)
    npeak = length(pks.indices)

    # Poles extracted from each FRF (NaN if the extraction failed)
    pk = fill(eltype(frf)(NaN, NaN), no*ni, npeak)
    for (k, Hv) in enumerate(eachrow(Hr))
        p = compute_poles(Hv, freq, alg, pks)
        isempty(p) || (pk[k, :] .= p)
    end

    # Average the results from different FRFs
    return [average_pole(pk[:, i], Hr[:, idx]) for (i, idx) in enumerate(pks.indices)]
end

"""
    average_pole(poles, Hpeak)

Average of the poles extracted from several FRFs, weighted by the squared magnitude of the FRFs at the peak

The error of a pole extracted from a FRF is proportional to the noise-to-signal ratio at the peak. If the noise level is the same for all the FRFs, the weights are then inversely proportional to the variances of the poles, which minimizes the variance of the average.

**Inputs**
* `poles`: Pole extracted from each FRF (NaN if the extraction failed)
* `Hpeak`: Value of each FRF at the peak

**Output**
* `p`: Averaged pole, or NaN if there is no valid pole

Note: This function is not intended to be used directly
"""
function average_pole(poles, Hpeak)
    valid = findall(!isnan, poles)
    w = abs2.(Hpeak[valid])

    return sum(w.*poles[valid])/sum(w)
end

"""
    detect_peaks(Hr, width, min_prom, max_prom, pks_indices)

Detect the peaks of the average magnitude (in dB) of the FRFs stored in the rows of `Hr`, and compute their prominences, widths and edges

Note: This function is not intended to be used directly
"""
function detect_peaks(Hr, width, min_prom, max_prom, pks_indices)
    Hm = vec(20log10.(mean(abs, Hr, dims = 1)))
    if !isempty(pks_indices)
        pks = (indices = pks_indices, heights = Hm[pks_indices], data = Hm)
    else
        pks = findmaxima(Hm, width)
    end

    pks = peakproms!(pks, min = min_prom, max = max_prom) |> peakwidths!

    if isempty(pks.indices)
        throw(ErrorException("No peaks found in the FRF data. Adjust the peak detection parameters."))
    end

    return pks
end

"""
    half_power_point(Habs, freq, idmax, idend)

Half-power frequency on one side of a peak, i.e. between the lines `idmax` and `idend`

The magnitude of the FRF is linearly interpolated between the frequency lines, so that the half-power frequency is the solution of a linear equation. It is therefore a continuous function of the FRF, which is not the case if it is searched on a discrete grid. If the half-power level is reached several times, the closest point to the peak is selected. If it is not reached, the frequency line having the lowest magnitude is selected.

**Inputs**
* `Habs`: Magnitude of the FRF
* `freq`: Frequencies
* `idmax`: Index of the peak
* `idend`: Index of the last line on the considered side of the peak

**Outputs** (NamedTuple)
* `f`: Half-power frequency
* `j`: Index of the frequency line preceding the point, or of the selected line
* `t`: Relative position of the point between the lines `j` and `j + 1`
* `slope`: Variation of the magnitude between the lines `j` and `j + 1` (zero if a frequency line is selected)

Note: This function is not intended to be used directly
"""
function half_power_point(Habs, freq, idmax, idend)
    T = eltype(Habs)
    Hc = Habs[idmax]/T(√2)

    # Segments [j, j + 1], from the peak to the last line
    for j in (idend < idmax ? (idmax-1:-1:idend) : (idmax:idend-1))
        slope = Habs[j+1] - Habs[j]
        ((Habs[j] - Hc)*(Habs[j+1] - Hc) > 0 || iszero(slope)) && continue

        t = (Hc - Habs[j])/slope
        return (f = T(freq[j] + t*(freq[j+1] - freq[j])), j = j, t = T(t), slope = T(slope))
    end

    side = min(idmax, idend):max(idmax, idend)
    j = side[argmin(@view Habs[side])]
    return (f = T(freq[j]), j = j, t = zero(T), slope = zero(T))
end

"""
    compute_poles(H, freq, alg, width, min_prom, max_prom)


Extract poles from the peak picking method

**Inputs**
* `H::Array{Complex, 3}`: Frequency response function
* `freq::AbstractArray`: Frequency vector
* `width::Int`: Half-width of the peaks
* `alg`: Algorithm to extract the poles
    * `PeakPicking`: Peak picking method (default for Sdof methods)
    * `CircleFit`: Circle fitting method
    * `LSFit`: Least squares fitting method
* `pks`: NamedTuple containing indices, heights, prominences, widths, edges

**Outputs**
* `poles`: Extracted poles

**References**
[1] D.J. Ewins, "Modal Testing: Theory, Practice and Application", 2nd Edition, Research Studies Press, 2000.

[2] A. Brandt, "Noise and Vibration Analysis: Signal Analysis and Experimental Procedures", Wiley, 2011.
"""
function compute_poles(H, freq, alg::PeakPicking, pks)

    # Flat FRF - No peaks
    Habs = abs.(H)

    # Check if maximum and minimum are the same or if the coefficient of variation is too low
    if maximum(Habs) == minimum(Habs) || std(Habs[Habs .> 0]) < eltype(Habs)(0.1)*mean(Habs[Habs .> 0])
        return Complex{eltype(freq)}[]
    end

    # Estimation of natural frequencies and damping ratios
    ftemp = freq[pks.indices]
    fn = similar(ftemp)
    ξn = similar(ftemp)

    # Damping ratios estimation from the half-bandwidth method
    for (n, (f, idmax, edg)) in enumerate(zip(ftemp, pks.indices, pks.edges))
        # Half-power frequencies on the left and right sides of the peak
        fmin = half_power_point(Habs, freq, idmax, floor(Int, edg[1])).f
        fmax = half_power_point(Habs, freq, idmax, ceil(Int, edg[2])).f

        # A structural damping is supposed η = 2ξ. So ξ = η/2
        ξn[n] = (fmax^2 - fmin^2)/4f^2
        if ξn[n] > 1. || ξn[n] < 0.
            ξn[n] = NaN
        end

        # Correction of the natural frequency due to damping
        fn[n] = ftemp[n]/√(1 - ξn[n]^2)
    end

    return modal2poles(fn, ξn)
end

"""
    circle_orientation(Hpeak)

Sign to apply to a FRF so that its Nyquist circle is in the lower half-plane, from its value at the peak

The angles used by `CircleFit` are defined for a positive residue. If the residue is negative (points vibrating in opposite phase), the circle is in the upper half-plane. Changing the sign of the FRF does not modify its poles.

Note: This function is not intended to be used directly
"""
circle_orientation(Hpeak) = imag(Hpeak) > 0 ? -1 : 1

"""
    circle_point(H, freq, idmax, τ0)

Point of the Nyquist circle whose angle θ is such that tan(θ/2) = τ0, with θ = π + 2 arg(H)

The FRF is linearly interpolated between the frequency lines, so that the frequency of the point is the solution of a linear equation. It is therefore a continuous function of the FRF, which is not the case if the point is searched on a discrete grid. If several points are suitable, the closest to the peak is selected. If there is none, the frequency line having the closest angle is selected.

**Inputs**
* `H`: FRF around the peak, oriented with `circle_orientation`
* `freq`: Frequencies
* `idmax`: Index of the peak
* `τ0`: Value of tan(θ/2), i.e. 1 (θ = π/2) or -1 (θ = -π/2)

**Outputs** (NamedTuple)
* `f`: Frequency of the point
* `τ`: Value of tan(θ/2) at this point
* `j`: Index of the frequency line preceding the point, or of the selected line
* `t`: Relative position of the point between the lines `j` and `j + 1`
* `slope`: Variation of Im(H) + τ0 Re(H), which is zero at the point, between the lines `j` and `j + 1` (zero if a frequency line is selected)

Note: This function is not intended to be used directly
"""
function circle_point(H, freq, idmax, τ0)
    # tan(θ/2) = -Re(H)/Im(H)
    g = @. imag(H) + τ0*real(H)

    T = eltype(g)
    best = (f = T(NaN), τ = T(τ0), j = 0, t = zero(T), slope = zero(T))
    for j in 1:length(H)-1
        slope = g[j+1] - g[j]
        (g[j]*g[j+1] > 0 || iszero(slope)) && continue

        # The point must be in the lower half-plane
        t = -g[j]/slope
        (1 - t)*imag(H[j]) + t*imag(H[j+1]) < 0 || continue

        f = freq[j] + t*(freq[j+1] - freq[j])
        if best.j == 0 || abs(f - freq[idmax]) < abs(best.f - freq[idmax])
            best = (f = T(f), τ = T(τ0), j = j, t = T(t), slope = T(slope))
        end
    end
    best.j > 0 && return best

    j = argmin(@. abs(π + 2angle(H) - 2atan(τ0)))
    return (f = T(freq[j]), τ = -real(H[j])/imag(H[j]), j = j, t = zero(T), slope = zero(T))
end

function compute_poles(H, freq, alg::CircleFit, pks)

    # Flat FRF - No peaks
    Habs = abs.(H)

    # Check if maximum and minimum are the same or if the coefficient of variation is too low
    if maximum(Habs) == minimum(Habs) || std(Habs[Habs .> 0]) < eltype(freq)(0.1)*mean(Habs[Habs .> 0])
        return Complex{eltype(freq)}[]
    end

    # Estimation of natural frequencies and damping ratios
    fn = similar(freq[pks.indices])
    ξn = similar(fn)

    for (n, (idmax, edg)) in enumerate(zip(pks.indices, pks.edges))
        # Frequency range around the peak
        edge1 = floor(Int, edg[1])
        edge2 = ceil(Int, edg[2])
        freqs = freq[edge1:edge2]

        # Points of the circle such that θ₁ = π/2 and θ₂ = -π/2
        Hc = circle_orientation(H[idmax])*H[edge1:edge2]
        (; f, τ) = circle_point(Hc, freqs, idmax - edge1 + 1, 1)
        f1, τ1 = f, τ
        (; f, τ) = circle_point(Hc, freqs, idmax - edge1 + 1, -1)
        f2, τ2 = f, τ

        # Calculation of the natural frequency and damping ratio
        fn2 = (f1^2*τ2 - f2^2*τ1)/(τ2 - τ1)
        fn[n] = fn2 > 0. ? √fn2 : NaN
        ξn[n] = (f2^2 - f1^2)/(2fn2*(τ1 - τ2))

        if ξn[n] > 1. || ξn[n] < 0.
            ξn[n] = NaN
        end
    end

    return modal2poles(fn, ξn)
end

"""
    line_frequency(freq, e)

Frequency at the fractional index `e`, obtained by linear interpolation between the frequency lines

Note: This function is not intended to be used directly
"""
function line_frequency(freq, e)
    j = clamp(floor(Int, e), 1, length(freq) - 1)
    return freq[j] + (e - j)*(freq[j+1] - freq[j])
end

function compute_poles(H, freq, alg::LSFit, pks)

    # Flat FRF - No peaks
    Habs = abs.(H)

    # Check if maximum and minimum are the same or if the coefficient of variation is too low
    if maximum(Habs) == minimum(Habs) || std(Habs[Habs .> 0]) < eltype(freq)(0.1)*mean(Habs[Habs .> 0])
        return Complex{eltype(freq)}[]
    end

    # Estimation of natural frequencies and damping ratios
    fn = freq[pks.indices]
    ξn = similar(fn)

    nfreq_itp = 500
    freq_itp = similar(fn, nfreq_itp)
    ReH_itp = similar(freq_itp)
    ImH_itp = similar(freq_itp)
    Hitp = similar(H, nfreq_itp)

    A = similar(Hitp, nfreq_itp, 3)
    b = similar(Hitp, nfreq_itp)
    res = similar(fn, 3)
    for (n, (idmax, edg)) in enumerate(zip(pks.indices, pks.edges))
        # Frequency range around the peak
        edge1 = floor(Int, edg[1])
        edge2 = ceil(Int, edg[2])
        freqs = freq[edge1:edge2]

        # Real and imaginary parts of the frequency response function
        ReH = real(H[edge1:edge2])
        ImH = imag(H[edge1:edge2])

        itp_real = LinearInterpolation(ReH, freqs)
        itp_imag = LinearInterpolation(ImH, freqs)

        # The band is not rounded to the frequency lines, so that the poles are continuous functions of the FRF
        freq_itp .= LinRange(line_frequency(freq, edg[1]), line_frequency(freq, edg[2]), nfreq_itp)
        ReH_itp .= itp_real(freq_itp)
        ImH_itp .= itp_imag(freq_itp)
        @. Hitp = ReH_itp + 1im*ImH_itp

        # Construction of Least Squares problem
        A .= [Hitp 2im*freq_itp.*Hitp -one.(Hitp)]
        @. b = freq_itp^2*Hitp
        # Solve the system
        res .= qr(real(A))\real(b)

        # Calculation of the natural frequency and damping ratio
        if real(res[1]) ≤ 0.
            fn[n] = NaN
        else
            fn[n] = √res[1]
        end

        ξn[n] = res[2]/fn[n]

        if ξn[n] > 1. || ξn[n] < 0.
            ξn[n] = NaN
        end
    end

    return modal2poles(fn, ξn)
end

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

**References**
[1] M. Géradin and D. J. Rixen. "Mechanical Vibrations: Theory and Application to Structural Dynamics". 3rd. Edition, Wiley, 2015.

[2] C. Ranieri and G. Fabbrocino. "Operational Modal Analysis of Civil Engineering Structures: An Introduction and Guide for Applications". Springer, 2014.
"""
function modeshape_extraction(prob::EMAProblem, poles::Vector{T}, alg::SdofEMA; dpi = [1, 1]) where {T <: Complex}
    # Extract FRF and frequency from problem
    (; frf, freq) = prob
    ω = 2π*freq

    # Conversion of poles to modal parameters
    fn, ξn = poles2modal(poles)
    ωn = 2π*fn

    # Data preparation
    nm, ne = size(frf)[1:2]
    if nm < ne
        # Roving hammer test
        H = frf[dpi[1], :, :]
        dpi = [dpi[2], dpi[1]]
    else
        # Roving accelerometer test
        H = frf[:, dpi[2], :]
    end

    #Initialization
    nx::Int = size(H, 1)
    nfreq = length(fn)
    ϕn = similar(fn, nx, nfreq)

    # Nodes other than driving point
    pos_ndi = findall(x -> x ∉ dpi[1], 1:nx)

    for (n, (ω0, ξ)) in enumerate(zip(ωn, ξn))
        # Trick for estimating the mode shape when ξ = 0
        η = 2ξ
        if η == 0.
            η = 1e-16
        end

        pos_max = argmin(@. abs(ω - ω0))

        # Mode shape estimation at driving point
        Himag = -imag(H[:, pos_max])
        ϕn[dpi[1], n] = √(η*ω0^2*Himag[dpi[1]])

        # Mode shape estimation at other nodes
        for pos in pos_ndi
            ϕn[pos, n] = η*ω0^2*Himag[pos]/ϕn[dpi[1], n]
        end
    end

    return ϕn
end

"""
    circfit(x, y)

Fit a circle to a set of points (x, y) using the least squares method

# Inputs
* `x`: x-coordinates of the points
* `y`: y-coordinates of the points

# Outputs
* `xc`: x-coordinate of the circle center
* `yc`: y-coordinate of the circle center
* `R`: Radius of the circle
"""
function circfit(x, y)
    # System matrix
    S = [x y ones(eltype(x), length(x))]

    # RHS
    b = @. -x^2 - y^2

    # Solve the system
    coeff = (S'S)\(S'b)

    # Extraction of circle parameters
    xc = -coeff[1]/2
    yc = -coeff[2]/2
    R = √(xc^2 + yc^2 - coeff[end])

    return xc, yc, R
end

# """
#     solve(prob_ema::AutoEMASdofProblem)
#     solve(prob_ema::AutoEMAMdofProblem, order::Int; stabdiag, weighting)

# Solve automatically experimental modal analysis problem using Sdof or Mdof methods

# **Inputs**
# * `prob_ema`: Structure containing the input data for automatic experimental modal analysis using Sdof methods

# **Outputs**
# * `sol::EMASolution`: Structure containing the solution of the automatic experimental modal analysis using Sdof or Mdof methods
# """
# function solve(prob_ema::AutoEMASdofProblem)
#     # Unpack problem data
#     # (; prob, alg, dpi, idx_m, idx_e, width, min_prom, max_prom, pks_indices) = prob_ema
#     prob = prob_ema.prob
#     alg = prob_ema.alg
#     dpi = prob_ema.dpi
#     idx_m = prob_ema.idx_m
#     idx_e = prob_ema.idx_e
#     width = prob_ema.width
#     min_prom = prob_ema.min_prom
#     max_prom = prob_ema.max_prom
#     pks_indices = prob_ema.pks_indices

#     # Extraction of natural frequencies and damping ratios
#     poles = poles_extraction(prob, alg, width = width, min_prom = min_prom, max_prom = max_prom, pks_indices = pks_indices)

#     # Extraction of mode shapes
#     phi = modeshape_extraction(prob, poles, alg, dpi = dpi)

#     res, ci = mode2residues(phi, poles, idx_m, idx_e)

#     lr, ur = compute_residuals(prob, res, poles)

#     return  EMASolution(poles, phi, ci, res, lr, ur)
# end

"""
    solve(prob::EMAProblem, alg::SdofEMA = PeakPicking(); dpi, idx_m, idx_e, width, min_prom, max_prom, pks_indices)
    solve(prob::EMAProblem, order, alg::MdofEMA = LSCF(); dpi)

Solve automatically experimental modal analysis problem using Sdof or Mdof methods

**Inputs for Sdof methods**
* `prob::EMAProblem`: EMA problem containing FRF data and frequency vector
* `alg::SdofEMA`: Sdof experimental modal analysis method (default: PeakPicking())
* `dpi`: Driving point indices - default = [1, 1]
    * `dpi[1]`: Driving point index on the measurement mesh
    * `dpi[2]`: Driving point index on the excitation mesh
* `idx_m`: Indices of the mode shapes to consider for the mode residues estimation (default: [1])
* `idx_e`: Indices of the excitation points to consider for the mode residues estimation (default: [1])
* `width::Int`: Half-width of the peaks (default: 1)
* `min_prom::Real`: Minimum peak prominence (default: 0. dB)
* `max_prom::Real`: Maximum peak prominence (default: Inf)
* `pks_indices::Vector{Int}`: Indices of peaks to consider (default: empty vector)

**Inputs for Mdof methods**
* `prob::EMAProblem`: EMA problem containing FRF data and frequency vector
* `order`: Order of the model
* `alg::MdofEMA`: Mdof experimental modal analysis method (default: LSCF())
* `dpi`: Driving point indices - default = [1, 1]
    * `dpi[1]`: Driving point index on the measurement mesh
    * `dpi[2]`: Driving point index on the excitation mesh

**Outputs**
* `sol::EMASolution`: Structure containing the solution of the experimental modal analysis using Sdof or Mddof methods
"""
function solve(prob::EMAProblem, alg::SdofEMA = PeakPicking(); dpi = [1, 1], idx_m = [1], idx_e = [1], width = 1, min_prom = 0., max_prom = Inf, pks_indices = Int[])


    # Extraction of natural frequencies and damping ratios
    poles = poles_extraction(prob, alg, width = width, min_prom = min_prom, max_prom = max_prom, pks_indices = pks_indices)

    # Extraction of mode shapes
    phi = modeshape_extraction(prob, poles, alg, dpi = dpi)

    res, ci = mode2residues(phi, poles, idx_m, idx_e)

    lr, ur = compute_residuals(prob, res, poles)

    return  EMASolution(poles, phi, ci, res, lr, ur)
end