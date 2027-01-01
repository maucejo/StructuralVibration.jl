"""
    poles_variance(prob, alg::SdofEMA = LSFit(); window_input = hanning, window_output = window_input, bs = 1024, width = 1, min_prom = 0., max_prom = Inf, pks_indices = Int[])

    poles_variance(prob, order, alg::MdofEMA = LSCF(); window_input = hanning, window_output = window_input, bs = 1024)

Extract the poles and compute the variances of the natural frequencies and damping ratios due to the random errors of the FRFs

**Inputs**
* `prob::EMAProblem`: EMA problem containing the FRFs and their variance (see the keyword `varfrf` of `EMAProblem`, and `frf_variance`), or their covariance between the inputs (see the keyword `covfrf`, and `frf_covariance`)
* `order::Int`: Order of the model (only for Mdof methods)
* `alg`: Algorithm to extract the poles
    * Sdof methods:
        * `PeakPicking()`: Peak picking method
        * `CircleFit()`: Circle fitting method
        * `LSFit()`: Least squares fitting method (default for Sdof methods)
    * Mdof methods:
        * `LSCF()`: Least Squares Complex Frequency method (default for Mdof methods)
        * `pLSCF()`: Polyreference Least Squares Complex Frequency method
        * `LSCE()`: Least Squares Complex Exponential method
* `window_input`: Window function applied to the input signals to estimate the FRFs (default: hanning, as in `tfestimate`)
* `window_output`: Window function applied to the output signals (default: same as window_input)
* `bs::Int`: Number of points used to sample the windows (default: 1024). It has to be equal to the block size only if the shape of the windows depends on it.
* `width`, `min_prom`, `max_prom`, `pks_indices`: Parameters of the peak detection (only for Sdof methods, see `poles_extraction`)

**Outputs**
* `poles`: Vector of extracted complex poles, equal to those given by `poles_extraction`
* `varfn`: Variances of the natural frequencies (Hz²)
* `varξn`: Variances of the damping ratios

**Notes**
* The errors are propagated to the first order through all the steps of the algorithm. The approximation is valid if the standard deviations are small compared to the natural frequencies and damping ratios.
* The windows determine the correlation between the errors at neighboring frequency lines. Use `window_input = rect` if the errors are independent.
* The input is assumed to be a random signal, or a short impact at the beginning of the block to which a force window is applied. The errors are assumed to come from the noise on the outputs.
* The errors are assumed to be independent from one output to another. This is the case if they come from the noise of the sensors, but not if they come from an unmeasured excitation, which affects all the outputs.
* The errors are also assumed to be independent from one input to another if only the variance of the FRFs is given. If several correlated inputs act simultaneously, the covariance must be given with `covfrf`. Otherwise, the variances of the poles can be strongly over- or underestimated.
* Only the random error is estimated. The bias of the FRFs (e.g. leakage) and that of the algorithm (noise, choice of the model order) are not included.
* With `LSFit()`, the poles depend on the frequency band selected around each peak, which changes with the errors of the FRFs. This effect is included in the variances.
* For the Sdof methods, the peaks are assumed to be the same if the test is repeated. For noisy FRFs, use `pks_indices` or `min_prom` to discard the spurious peaks.
* With `PeakPicking()`, the natural frequency is that of a frequency line, which hardly changes if the test is repeated. The variance due to the frequency resolution Δf, equal to Δf²/12, is thus added to `varfn`.
* The frequency resolution of the FRFs must be that of the blocks, i.e. without zero-padding.

**Reference**

[1] T. De Troyer, P. Guillaume, R. Pintelon and S. Vanlanduit. "Fast calculation of confidence intervals on parameter estimates of least-squares frequency-domain estimators". Mechanical Systems and Signal Processing, 23(2), pp. 261-273, 2009.
"""
function poles_variance(prob::EMAProblem, order::Int, alg::MdofEMA = LSCF(); window_input = hanning, window_output = window_input, bs::Int = 1024)
    if isempty(prob.varfrf)
        throw(ArgumentError("The variance of the FRFs is required, see the keyword varfrf of EMAProblem"))
    end

    # Poles retained by the extraction method
    poles = poles_extraction(prob, order, alg)
    varfn = similar(prob.freq, length(poles))
    varξn = similar(varfn)

    # Linearization of the pole estimator
    lin = pole_linearization(alg, prob, order)
    σ = error_factor(prob)
    corr = line_correlation(window_input, window_output, bs)

    for (k, p) in enumerate(poles)
        dH, dHc = lin.sensitivity(p)
        ωn = abs(p)
        ξn = -real(p)/ωn

        # δωn = Re(p* δp)/ωn and δξn = -Re(δp)/ωn - ξn δωn/ωn
        cω = conj(p)/ωn
        varfn[k] = propagate_variance(cω, dH, dHc, σ, corr)/4π^2
        varξn[k] = propagate_variance(-(1 + ξn*cω)/ωn, dH, dHc, σ, corr)
    end

    return poles, varfn, varξn
end

function poles_variance(prob::EMAProblem, alg::SdofEMA = LSFit(); window_input = hanning, window_output = window_input, bs::Int = 1024, width::Int = 1, min_prom = 0., max_prom = Inf, pks_indices = Int[])
    (; frf, freq, varfrf) = prob

    if isempty(varfrf)
        throw(ArgumentError("The variance of the FRFs is required, see the keyword varfrf of EMAProblem"))
    end

    poles = poles_extraction(prob, alg, width = width, min_prom = min_prom, max_prom = max_prom, pks_indices = pks_indices)

    # Same peaks as in `poles_extraction`
    nf = length(freq)
    Hr = reshape(frf, :, nf)
    σ = error_factor(prob)
    pks = detect_peaks(Hr, width, min_prom, max_prom, pks_indices)
    pr = [compute_poles(Hv, freq, alg, pks) for Hv in eachrow(Hr)]
    corr = line_correlation(window_input, window_output, bs)

    varfn = similar(freq, length(poles))
    varξn = similar(varfn)
    for (k, (p, idmax, edg)) in enumerate(zip(poles, pks.indices, pks.edges))
        # FRFs used for averaging
        valid = [r for r in eachindex(pr) if !isempty(pr[r]) && !isnan(pr[r][k])]
        lines = floor(Int, edg[1]):ceil(Int, edg[2])

        ωn = abs(p)
        ξn = -real(p)/ωn
        cω = conj(p)/ωn
        cξ = -(1 + ξn*cω)/ωn

        # Weights of the average, see `average_pole`
        W = sum(abs2, Hr[valid, idmax])

        # Sensitivities of the natural frequency and damping ratio of the averaged pole
        bω = zeros(eltype(frf), size(Hr, 1), 1, nf)
        bξ = zero(bω)
        for r in valid
            f, ξ, df, dξ = sdof_sensitivity(alg, Hr[r, lines], freq[lines], idmax - lines[1] + 1, line_frequency.(Ref(freq), edg))

            # Pole p = 2πf(-ξ + i√(1 - ξ²)) - Its variation is a real combination of those of f and ξ
            s = √(1 - ξ^2)
            w = abs2(Hr[r, idmax])/W
            dpdf = 2π*w*(-ξ + 1im*s)
            dpdξ = 2π*f*w*(-1 - 1im*ξ/s)
            @. bω[r, 1, lines] = real(cω*dpdf)*df + real(cω*dpdξ)*dξ
            @. bξ[r, 1, lines] = real(cξ*dpdf)*df + real(cξ*dpdξ)*dξ

            # Variation of the weights: δ|H|² = Re(2H* δH)
            dpdw = (pr[r][k] - p)/W
            bω[r, 1, idmax] += 2real(cω*dpdw)*conj(Hr[r, idmax])
            bξ[r, 1, idmax] += 2real(cξ*dpdw)*conj(Hr[r, idmax])
        end

        # Contribution of the selection of the frequency band
        dfn, dξn = band_sensitivity(alg, Hr, freq, pks, k, σ, corr)
        bω .+= 2π*dfn
        bξ .+= dξn

        varfn[k] = propagate_variance(1., bω, zero(bω), σ, corr)/4π^2 + resolution_variance(alg, freq, idmax)
        varξn[k] = propagate_variance(1., bξ, zero(bξ), σ, corr)

        if isempty(valid)
            varfn[k] = varξn[k] = NaN
        end
    end

    return poles, varfn, varξn
end

"""
    pole_linearization(alg::MdofEMA, prob, order)

Linearization of the extraction of the poles around the measured FRFs

**Outputs** (NamedTuple)
* `poles`: Poles of the model, including the non-physical ones
* `sensitivity`: Function returning the sensitivities `dH` and `dHc` of a pole to the FRFs and to their conjugates (no x ni x nf), such that δp = Σ (dH δH + dHc δH*)

Note: This function is not intended to be used directly
"""
function pole_linearization(alg::Union{LSCF, pLSCF}, prob, order)
    lin = lscf_linearization(alg, prob, order)

    # Each pole is a function of the coefficients of the denominator
    return (; lin.poles, sensitivity = p -> measurement_layout.(Ref(alg), pole_sensitivity(lin, p), Ref(size(prob.frf))))
end

function pole_linearization(::LSCE, prob, order)
    (; frf, freq) = prob
    no, ni, nf = size(frf)

    # Same least-squares problem as in `compute_poles`
    fs = reduced_sampling_frequency(freq)
    h = impulse_response(reshape(frf, no*ni, nf), freq, fs)
    n = 2order
    ns = 10n
    H0 = reduce(vcat, [hk[a+j] for a in 1:ns, j in 0:n] for hk in eachrow(h))
    F = qr(H0[:, 1:n])
    α = [-(F\H0[:, n+1]); 1]
    r = reshape(-H0*α, ns, :)       # Residuals of the equations
    z = complex(roots(Polynomial(α)))
    poles = @. log(z)*fs + 2im*π*freq[1]

    # The impulse response is h(t) = Re(Σ c(t, f) H(f)), where the first line is at the zero frequency
    N = round(Int, fs/(freq[2] - freq[1]))
    c = [(f == 0 || 2f == N ? 1 : 2)/N*cispi(2f*t/N) for t in 0:ns+n-1, f in 0:nf-1]

    function sensitivity(p)
        k = argmin(abs.(poles .- p))
        v = z[k].^(0:n-1)

        # P(z) = 0 leads to δz = -v^T δα/P'(z). In addition, A'A δα = δA' r - A' δH0 α, and thus v^T δα = y^T δA' r - (A y)^T δH0 α
        dP = sum(j*α[j+1]*z[k]^(j-1) for j in 1:n)
        y = complex.(F.R\(F.R'\real(v)), F.R\(F.R'\imag(v)))
        Ay = reshape(H0[:, 1:n]*y, ns, :)

        # Sensitivities to the impulse responses: H0[a, j] = h[a + j]
        g = zeros(eltype(y), no*ni, ns + n)
        for j in 0:n, a in 1:ns, q in 1:no*ni
            g[q, a+j] -= Ay[a, q]*α[j+1]
            j < n && (g[q, a+j] += r[a, q]*y[j+1])
        end
        g .*= -fs/(z[k]*dP)

        return reshape(g*c/2, no, ni, nf), reshape(g*conj(c)/2, no, ni, nf)
    end

    return (; poles, sensitivity)
end

"""
    reference_layout(alg, A)

Arrange an array of size (no, ni, nf) as done by the pole extraction method `alg`
* `LSCF()`: All the FRFs share a scalar denominator - size (no*ni, 1, nf)
* `pLSCF()`: The smallest of the two first dimensions is used as the reference

Note: This function is not intended to be used directly
"""
reference_layout(::LSCF, A) = reshape(A, :, 1, size(A, 3))
reference_layout(::pLSCF, A) = size(A, 2) > size(A, 1) ? permutedims(A, (2, 1, 3)) : A

"""
    measurement_layout(alg, A, dims)

Inverse operation of `reference_layout`, where `dims = (no, ni, nf)` is the size of the FRFs

Note: This function is not intended to be used directly
"""
measurement_layout(::LSCF, A, dims) = reshape(A, dims)
measurement_layout(::pLSCF, A, dims) = dims[2] > dims[1] ? permutedims(A, (2, 1, 3)) : A

"""
    lscf_linearization(alg, prob, order)

Quantities required to linearize the LSCF and pLSCF methods around the measured FRFs. The scalar denominator of the LSCF method is treated as a polyreference denominator with one reference.

**Outputs** (NamedTuple)
* `X0`: Basis functions (nf x (order + 1))
* `α`: Coefficients of the denominator ((order + 1)*ni x ni), the last block being the identity matrix
* `M`: Factorization of the normal matrix
* `Z`: For each output, regressors after elimination of the numerator (nf x order*ni)
* `E`: For each output, residual of the equations (nf x ni)
* `F`: Eigenvalues and right eigenvectors of the companion matrix, `Wl` being the left eigenvectors
* `poles`: Poles associated with the eigenvalues
* `Δt`: Sampling interval

Note: This function is not intended to be used directly
"""
function lscf_linearization(alg, prob, order)
    (; freq) = prob
    H = reference_layout(alg, prob.frf)
    no, ni, nf = size(H)
    n = order*ni

    # Same normalized frequency axis as in `compute_poles`
    Δt = 1/2(freq[end] - freq[1])
    X0 = cispi.(-2(freq .- freq[1]).*(0:order)'*Δt)
    R = cholesky(Symmetric(real(X0'X0)))

    # Regressors projected onto the orthogonal complement of the numerator
    P = map(1:no) do i
        Y = similar(X0, nf, n + ni)
        for m in 0:order, j in 1:ni
            @views Y[:, m*ni + j] .= -X0[:, m + 1].*H[i, j, :]
        end

        Y - X0*(R\real(X0'Y))
    end

    # The accumulated matrix is the same as in `compute_poles`, since the projection is idempotent
    M = sum(real(Pi'Pi) for Pi in P)
    M1 = lu(M[1:n, 1:n])
    α = [-(M1\M[1:n, n+1:end]); Matrix{eltype(M)}(I, ni, ni)]

    # Companion matrix
    C = [zeros(n - ni, ni) I(n - ni); -α[1:n, :]']
    F = eigen(C)
    Wl = inv(F.vectors)     # Left eigenvectors in rows, such that Wl*V = I

    poles = @. -log(complex(F.values))/Δt + 2im*π*freq[1]

    return (; X0, α, M1, Z = [Pi[:, 1:n] for Pi in P], E = [Pi*α for Pi in P], F, Wl, poles, Δt)
end

"""
    pole_sensitivity(lin, p)

First-order variation of the pole `p` with respect to the FRFs: δp = Σ (dH δH + dHc δH*), where the sum is over all the FRFs and frequency lines

**Outputs**
* `dH`, `dHc`: Sensitivities to the FRFs and to their conjugates (no x ni x nf)

Note: This function is not intended to be used directly
"""
function pole_sensitivity(lin, p)
    (; X0, α, M1, Z, E, F, Wl, poles, Δt) = lin
    nf, nmodel = size(X0)
    ni = size(α, 2)
    n = size(α, 1) - ni

    # Eigenvalue z = exp(-pΔt) associated with the pole
    k = argmin(abs.(poles .- p))
    z = F.values[k]
    v = F.vectors[:, k]
    t = Wl[k, n-ni+1:n]     # Last block of the left eigenvector

    # The last block row of the companion matrix is -α', so that δz = -v^T δα t.
    # In addition, M1 δα = -G, where G is the variation of the normal equations. Hence, δz = q^T G t and δp = -δz/(z Δt)
    q = complex.(M1\real(v), M1\imag(v))
    scale = -1/(z*Δt)

    # G is the real part of Ω, which is linear in δH
    dH = similar(X0, length(Z), ni, nf)
    dHc = similar(dH)
    for (i, (Zi, Ei)) in enumerate(zip(Z, E))
        dH[i, :, :] .= scale/2 .* normal_sensitivity(X0, α, Zi, Ei, q, t)
        dHc[i, :, :] .= scale/2 .* conj.(normal_sensitivity(X0, α, Zi, Ei, conj(q), conj(t)))
    end

    return dH, dHc
end

# Derivatives of q^T Ω t with respect to the FRFs of one output (ni x nf), with Ω = Z^H δY α + (E^H δY1)^T
function normal_sensitivity(X0, α, Z, E, q, t)
    nmodel = size(X0, 2)
    ni = size(α, 2)

    # δY[f, (m-1)*ni + j] = -X0[f, m] δH[j, f]
    αt = reshape(α*t, ni, nmodel)
    qr = reshape(q, ni, nmodel - 1)
    zq = conj(Z)*q
    et = conj(E)*t

    return -(αt*transpose(X0)).*transpose(zq) .- (qr*transpose(X0[:, 1:nmodel-1])).*transpose(et)
end

"""
    resolution_variance(alg::SdofEMA, freq, idx)

Variance of the natural frequency due to the frequency resolution. For `PeakPicking`, the error is uniformly distributed over the width Δf of the frequency line `idx`, so that its variance is Δf²/12. The other methods interpolate between the lines.

Note: This function is not intended to be used directly
"""
resolution_variance(::SdofEMA, freq, idx) = zero(eltype(freq))
resolution_variance(::PeakPicking, freq, idx) = ((freq[idx+1] - freq[idx-1])/2)^2/12

"""
    band_sensitivity(alg::SdofEMA, Hr, freq, pks, k, σ, corr)

First-order variations of the natural frequency and damping ratio of the peak `k` due to the selection of the frequency band around the peak

The band is limited by the points at which the average magnitude of the FRFs (in dB), linearly interpolated between the frequency lines, is equal to the mean of its values at the peak and at the reference minimum. The variation δe of a limit e is thus such that slope δe = δlevel - δHm(e).

* The slope between two adjacent lines can be dominated by the errors. It is thus computed over the smallest number of lines for which the variation of the magnitude is significant.
* The poles are not linear functions of the limits. Their derivatives are replaced by the mean slopes over ± one standard deviation of the limits.
* The reference minimum can be reached at several lines if the FRFs are flat between two peaks (see `minimum_weights`).

Only `LSFit` is concerned, because the influence of the neighboring modes on the fit depends on the band. The points used by the other methods do not depend on the band, provided that it contains them.

**Outputs**
* `dfn`, `dξn`: Sensitivities, such that δfn = Re(Σ dfn δH) and δξn = Re(Σ dξn δH) - size (nr, 1, nf), or zero if the band has no influence

Note: This function is not intended to be used directly
"""
band_sensitivity(::SdofEMA, Hr, freq, pks, k, σ, corr) = zero(eltype(freq)), zero(eltype(freq))
function band_sensitivity(alg::LSFit, Hr, freq, pks, k, σ, corr)
    nr, nf = size(Hr)
    idmax = pks.indices[k]
    edges = pks.edges[k]
    Hm = pks.data

    dfn = zeros(eltype(Hr), nr, 1, nf)
    dξn = zero(dfn)

    # Lines defining the reference level
    idmin = argmin(abs.(Hm .- (Hm[idmax] - pks.proms[k])))
    level = (Hm[idmax] + Hm[idmin])/2
    isfinite(level) || return dfn, dξn

    # Variation of the average magnitude in dB, and its standard deviation
    Hav = mean(abs, Hr, dims = 1)
    dHm = reshape((@. 20/log(10)*conj(Hr)/abs(Hr)/(nr*Hav)), nr, 1, nf)
    dHm[.!isfinite.(dHm)] .= 0
    σm = sqrt.(vec(sum(abs2, scale_errors(dHm, σ), dims = (1, 2)))/2)

    # Variation of the reference level
    dlevel = zero(dfn)
    dlevel[:, 1, idmax] .+= dHm[:, 1, idmax]/2
    valley, weights = minimum_weights(Hm, σm, idmin, idmin < idmax ? (1:idmax-1) : (idmax+1:nf))
    for (i, w) in zip(valley, weights)
        dlevel[:, 1, i] .+= w*dHm[:, 1, i]/2
    end

    # Poles averaged over the FRFs for a given band
    function averaged_pole(edge1, edge2)
        pk = (indices = [idmax], edges = [(edge1, edge2)])
        p = map(eachrow(Hr)) do Hv
            q = compute_poles(Hv, freq, alg, pk)
            isempty(q) ? eltype(Hr)(NaN, NaN) : only(q)
        end
        return first.(poles2modal([average_pole(p, Hr[:, idmax])]))
    end

    for (side, e) in enumerate(edges)
        j = clamp(floor(Int, e), 1, nf - 1)
        t = e - j

        # The limit of the band is not defined by the level (e.g. first or last line)
        abs((1 - t)*Hm[j] + t*Hm[j+1] - level) > 1e-6*pks.proms[k] && continue

        # Difference between the level and the magnitude at the limit
        b = copy(dlevel)
        b[:, 1, j] .-= (1 - t)*dHm[:, 1, j]
        b[:, 1, j+1] .-= t*dHm[:, 1, j+1]
        σb = sqrt(propagate_variance(1., b, zero(b), σ, corr))
        isfinite(σb) || continue

        # Lines on the considered side of the peak, on which the magnitude increases towards the peak
        first_line, last_line, direction = side == 1 ? (1, idmax, 1) : (idmax, nf, -1)
        lo, hi = j, j + 1
        while direction*(Hm[hi] - Hm[lo]) < 4σb && (lo > first_line || hi < last_line)
            lo, hi = max(lo - 1, first_line), min(hi + 1, last_line)
        end
        slope = (Hm[hi] - Hm[lo])/(hi - lo)
        direction*slope > 0 || continue

        # Mean slope of the poles
        δ = max(σb/abs(slope), 1e-4)
        bounds = side == 1 ? (1, idmax - 0.5) : (idmax + 0.5, nf)
        e1, e2 = clamp(e - δ, bounds...), clamp(e + δ, bounds...)
        e2 > e1 || continue
        p1, p2 = side == 1 ? (averaged_pole(e1, edges[2]), averaged_pole(e2, edges[2])) : (averaged_pole(edges[1], e1), averaged_pole(edges[1], e2))
        df, dξ = (p2 .- p1)./(e2 - e1)
        isfinite(df) && isfinite(dξ) || continue

        dfn .+= df/slope*b
        dξn .+= dξ/slope*b
    end

    return dfn, dξn
end

"""
    minimum_weights(Hm, σm, idmin, side)

Probability that each line of the valley around `idmin` is the minimum of `Hm`, for independent Gaussian errors of standard deviations `σm`

The variation of the minimum is the sum of the variations of the lines weighted by these probabilities. If the valley is flat, the minimum is less scattered than the value at a given line.

**Outputs**
* `valley`: Lines of the valley, among those of the range `side`
* `weights`: Probabilities

Note: This function is not intended to be used directly
"""
function minimum_weights(Hm, σm, idmin, side)
    s0 = σm[idmin]
    (0 < s0 < Inf) || return idmin:idmin, [one(s0)]

    # Lines that can be the minimum
    candidate(i) = i in side && 0 < σm[i] < Inf && Hm[i] < Hm[idmin] + 8s0
    i1 = i2 = idmin
    while candidate(i1 - 1)
        i1 -= 1
    end
    while candidate(i2 + 1)
        i2 += 1
    end
    valley = i1:i2

    # P(i) = ∫ pdf_i(x) Π_{j ≠ i} P(H_j > x) dx
    weights = zeros(eltype(Hm), length(valley))
    for x in LinRange(Hm[idmin] - 5s0, Hm[idmin] + 5s0, 101)
        z = @. (x - Hm[valley])/σm[valley]
        logq = logerfc.(z/√2) .- log(2)
        weights .+= @. exp(-z^2/2 + $sum(logq) - logq)/σm[valley]
    end

    return valley, weights/sum(weights)
end

"""
    sdof_sensitivity(alg::SdofEMA, H, freq, idmax, band = extrema(freq))

First-order variations of the natural frequency and damping ratio estimated by `compute_poles` from the FRF `H` around a peak of index `idmax`. The frequency limits `band`, only used by `LSFit`, are assumed to be fixed (see `band_sensitivity`).

**Outputs**
* `fn`, `ξn`: Natural frequency and damping ratio
* `dfn`, `dξn`: Sensitivities, such that δfn = Re(Σ dfn δH) and δξn = Re(Σ dξn δH)

Note: This function is not intended to be used directly
"""
function sdof_sensitivity(::LSFit, H, freq, idmax, band = extrema(freq))
    # Same least-squares problem as in `compute_poles`, for a FRF normalized to improve the conditioning
    scale = maximum(abs, H)
    f = LinRange(band[1], band[2], 500)
    W = interpolation_matrix(freq, f)
    h = W*H/scale
    A = [real(h) -2f.*imag(h) -ones(length(f))]
    b = f.^2 .*real(h)

    F = qr(A)
    Ri = inv(F.R)
    N = Ri*Ri'              # (A'A)⁻¹
    P = Matrix(F.Q)*Ri'     # A(A'A)⁻¹
    x = F\b
    res = b - A*x

    # δx = (A'A)⁻¹[δA' res + A'(δb - δA x)], where δA and δb are linear in the real and imaginary parts of h
    dx(k) = W'*complex.(N[k, 1]*res .+ P[:, k].*(f.^2 .- x[1]), 2f.*(N[k, 2]*res .- P[:, k]*x[2]))/scale

    fn = √x[1]
    ξn = x[2]/fn
    dfn = dx(1)/2fn
    dξn = (dx(2) .- ξn*dfn)/fn

    return fn, ξn, dfn, dξn
end

function sdof_sensitivity(::CircleFit, H, freq, idmax, band = extrema(freq))
    s = circle_orientation(H[idmax])
    Hc = s*H

    # Variations of the frequency and of τ = tan(θ/2) for a point of the circle
    function point_sensitivity(τ0)
        (; f, τ, j, t, slope) = circle_point(Hc, freq, idmax, τ0)
        df, dτ = zero(H), zero(H)
        if iszero(slope)
            # Fixed frequency line: δτ = (1 + τ²) Im(δH/H)
            dτ[j] = -1im*(1 + τ^2)*s/Hc[j]
        else
            # Fixed angle: Im(H) + τ0 Re(H) remains equal to zero at the frequency f
            c = -s*(τ0 - 1im)*(freq[j+1] - freq[j])/slope
            df[j] = (1 - t)*c
            df[j+1] = t*c
        end

        return f, τ, df, dτ
    end

    f1, τ1, df1, dτ1 = point_sensitivity(1)
    f2, τ2, df2, dτ2 = point_sensitivity(-1)

    fn2 = (f1^2*τ2 - f2^2*τ1)/(τ2 - τ1)
    dfn2 = @. ((f2^2 - f1^2)*(τ1*dτ2 - τ2*dτ1)/(τ2 - τ1) + 2*(f1*τ2*df1 - f2*τ1*df2))/(τ2 - τ1)
    fn = √fn2
    ξn = (f2^2 - f1^2)/(2fn2*(τ1 - τ2))
    dfn = dfn2/2fn
    dξn = @. (f2*df2 - f1*df1)/(fn2*(τ1 - τ2)) - ξn*((dτ1 - dτ2)/(τ1 - τ2) + dfn2/fn2)

    return fn, ξn, dfn, dξn
end

function sdof_sensitivity(::PeakPicking, H, freq, idmax, band = extrema(freq))
    Habs = abs.(H)
    dHabs = conj.(H)./Habs      # δ|H| = Re(H* δH)/|H|

    # Half-power frequency on one side of the peak. The level of the FRF at this frequency remains equal to Hmax/√2.
    function half_power(idend)
        (; f, j, t, slope) = half_power_point(Habs, freq, idmax, idend)
        df = zero(H)

        # The half-power level is not reached: fixed frequency line
        iszero(slope) && return f, df

        c = (freq[j+1] - freq[j])/slope
        df[j] -= (1 - t)*c*dHabs[j]
        df[j+1] -= t*c*dHabs[j+1]
        df[idmax] += c*dHabs[idmax]/√2

        return f, df
    end

    fmin, dfmin = half_power(1)
    fmax, dfmax = half_power(length(H))

    f = freq[idmax]
    ξn = (fmax^2 - fmin^2)/4f^2
    dξn = (fmax*dfmax .- fmin*dfmin)/2f^2
    fn = f/√(1 - ξn^2)
    dfn = fn*ξn/(1 - ξn^2)*dξn

    return fn, ξn, dfn, dξn
end

"""
    interpolation_matrix(x, xq)

Matrix of the linear interpolation at the points `xq` of data known at the points `x`

Note: This function is not intended to be used directly
"""
function interpolation_matrix(x, xq)
    W = zeros(eltype(x), length(xq), length(x))
    for (q, xi) in enumerate(xq)
        j = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
        t = (xi - x[j])/(x[j+1] - x[j])
        W[q, j] = 1 - t
        W[q, j+1] = t
    end

    return W
end

"""
    error_factor(prob::EMAProblem)

Factor of the errors of the FRFs, from which they are expressed as a function of independent errors of unit variance (see `scale_errors`)
* If only the variance of the FRFs is given: Standard deviation - size (no, ni, nf)
* If their covariance C between the inputs is given: Lower triangular matrix L such that C = L L^H, for each output and frequency line - size (no, ni, ni, nf)

Note: This function is not intended to be used directly
"""
function error_factor(prob::EMAProblem)
    (; varfrf, covfrf) = prob
    isempty(covfrf) && return sqrt.(varfrf)

    L = zero(covfrf)
    for f in axes(covfrf, 4), o in axes(covfrf, 1)
        @views covariance_factor!(L[o, :, :, f], covfrf[o, :, :, f])
    end

    return L
end

# Cholesky factor of a positive semidefinite matrix, which can be singular (e.g. no noise). A row of infinite variance has no covariance.
function covariance_factor!(L, C)
    n = size(C, 1)
    for j in 1:n
        c = real(C[j, j])
        if isinf(c)
            L[j, j] = c
            continue
        end

        d = c - sum(abs2, @view L[j, 1:j-1])
        tol = sqrt(eps(typeof(d)))*abs(c)
        d < -tol && throw(ArgumentError("The covariance of the FRFs must be positive semidefinite"))

        # Zero pivot, up to round-off errors
        d ≤ 10n*eps(typeof(d))*abs(c) && continue

        L[j, j] = sqrt(d)
        for i in j+1:n
            isinf(real(C[i, i])) && continue
            L[i, j] = (C[i, j] - sum(L[i, k]*conj(L[j, k]) for k in 1:j-1; init = zero(eltype(L))))/L[j, j]
        end
    end

    return L
end

"""
    scale_errors(b, σ)

Coefficients of the independent errors e of unit variance, such that Σ b δH = Σ scale_errors(b, σ) e, where `σ` is given by `error_factor`

The first two dimensions of `b` can be merged. The lines that have no influence are ignored, even if their variance is infinite (zero coherence).

Note: This function is not intended to be used directly
"""
scale_errors(b, σ::AbstractArray{<:Real, 3}) = ((b, σ) -> iszero(b) ? b : σ*b).(reshape(b, size(σ)), σ)
function scale_errors(b, L::AbstractArray{<:Number, 4})
    no, ni, _, nf = size(L)
    B = reshape(b, no, ni, nf)

    # δH_i = Σ_j L_ij e_j
    s = zero(B)
    for f in 1:nf, j in 1:ni, i in j:ni, o in 1:no
        iszero(B[o, i, f]) || (s[o, j, f] += B[o, i, f]*L[o, i, j, f])
    end

    return s
end

"""
    propagate_variance(c, dH, dHc, σ, corr)

Variance of Re(c δp), with δp = Σ (dH δH + dHc δH*), for errors δH equally distributed between the real and imaginary parts, whose standard deviation or covariance is given by the factor `σ` (see `error_factor`). `corr[l + 1] = E[e(f + l) e(f)*]` is the correlation between the errors of unit variance at two lines separated by l lines.

Note: This function is not intended to be used directly
"""
function propagate_variance(c, dH, dHc, σ, corr)
    # Re(c δp) = Re(Σ b δH)
    b = scale_errors(c.*dH .+ conj.(c.*dHc), σ)
    nf = size(b, 3)

    # E[Re(Σ b δH)²] = Σ Re(b_f b_g* corr(f - g))/2, with corr(-l) = corr(l)*
    return sum(0:min(length(corr), nf) - 1) do l
        s = @views dot(b[:, :, 1:nf-l], b[:, :, 1+l:nf])
        (l == 0 ? 1 : 2)*real(corr[l + 1]*s)/2
    end
end

"""
    line_correlation(window_input, window_output, bs)

Correlation between the errors of a FRF at lines separated by 0, 1, 2... lines, due to the windows

The error is proportional to V X*, where V and X are the spectra of the noise on the output and of the input. The correlation coefficient ρ(l) of each spectrum between two lines separated by l lines is the Fourier transform of its squared window, normalized to ρ(0) = 1. Hence, the correlation of the error is ρv(l) ρx(l)*. It is real if the windows are identical or symmetric, but complex in general.

Note: This function is not intended to be used directly
"""
function line_correlation(window_input, window_output, bs)
    ρ(window) = (w = abs2.(window(bs)); rfft(w)/sum(w))
    corr = ρ(window_output).*conj.(ρ(window_input))

    return corr[1:findlast(c -> abs(c) > 1e-4, corr)]
end
