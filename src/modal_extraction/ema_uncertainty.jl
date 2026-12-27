"""
    poles_variance(prob, order, alg = LSCF(); window_input = hanning, window_output = window_input, bs = 1024)

Extract the poles and compute the variances of the natural frequencies and damping ratios due to the random errors of the FRFs

**Inputs**
* `prob::EMAProblem`: EMA problem containing the FRFs and their variance (see the keyword `varfrf` of `EMAProblem`, and `frf_variance`)
* `order::Int`: Order of the model
* `alg::MdofEMA`: Algorithm to extract the poles
    * `LSCF()`: Least Squares Complex Frequency method (default)
    * `pLSCF()`: Polyreference Least Squares Complex Frequency method
* `window_input`: Window function applied to the input signals to estimate the FRFs (default: hanning, as in `tfestimate`)
* `window_output`: Window function applied to the output signals (default: same as window_input)
* `bs::Int`: Number of points used to sample the windows (default: 1024). It has to be equal to the block size only if the shape of the windows depends on it.

**Outputs**
* `poles`: Vector of extracted complex poles, equal to `poles_extraction(prob, order, alg)`
* `varfn`: Variances of the natural frequencies (Hz²)
* `varξn`: Variances of the damping ratios

**Notes**
* The errors are propagated to the first order through all the steps of the algorithm. The approximation is valid if the standard deviations are small compared to the natural frequencies and damping ratios.
* The windows determine the correlation between the errors at neighboring frequency lines. Use `window_input = rect` if the errors are independent.
* The input is assumed to be a random signal, or a short impact at the beginning of the block to which a force window is applied. The errors are assumed to come from the noise on the outputs.
* The errors are assumed to be independent from one FRF to another. This is the case if they come from the noise of the sensors, but not if they come from an unmeasured excitation, which affects all the outputs.
* Only the random error is estimated. The bias of the FRFs (e.g. leakage) and that of the algorithm (noise, choice of the model order) are not included.
* The frequency resolution of the FRFs must be that of the blocks, i.e. without zero-padding.

**Reference**

[1] T. De Troyer, P. Guillaume, R. Pintelon and S. Vanlanduit. "Fast calculation of confidence intervals on parameter estimates of least-squares frequency-domain estimators". Mechanical Systems and Signal Processing, 23(2), pp. 261-273, 2009.
"""
function poles_variance(prob::EMAProblem, order::Int, alg::Union{LSCF, pLSCF} = LSCF(); window_input = hanning, window_output = window_input, bs::Int = 1024)
    if isempty(prob.varfrf)
        throw(ArgumentError("The variance of the FRFs is required, see the keyword varfrf of EMAProblem"))
    end

    # Poles retained by the extraction method
    poles = poles_extraction(prob, order, alg)
    varfn = similar(prob.freq, length(poles))
    varξn = similar(varfn)

    # Linearization of the pole estimator: each pole is a function of the coefficients of the denominator
    lin = lscf_linearization(alg, prob, order)
    σ = sqrt.(reference_layout(alg, prob.varfrf))
    corr = line_correlation(window_input, window_output, bs)

    for (k, p) in enumerate(poles)
        dH, dHc = pole_sensitivity(lin, p)
        ωn = abs(p)
        ξn = -real(p)/ωn

        # δωn = Re(p* δp)/ωn and δξn = -Re(δp)/ωn - ξn δωn/ωn
        cω = conj(p)/ωn
        varfn[k] = propagate_variance(cω, dH, dHc, σ, corr)/4π^2
        varξn[k] = propagate_variance(-(1 + ξn*cω)/ωn, dH, dHc, σ, corr)
    end

    return poles, varfn, varξn
end

function poles_variance(::EMAProblem, ::Int, alg::MdofEMA; kwargs...)
    throw(ArgumentError("The variance of the poles is not available for $(nameof(typeof(alg))). Use LSCF or pLSCF"))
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
    propagate_variance(c, dH, dHc, σ, corr)

Variance of Re(c δp), with δp = Σ (dH δH + dHc δH*), for errors δH of standard deviation `σ`, equally distributed between the real and imaginary parts, and of correlation `corr[l + 1] = E[δH(f + l) δH(f)*]/(σ(f + l) σ(f))` between two lines separated by l lines

Note: This function is not intended to be used directly
"""
function propagate_variance(c, dH, dHc, σ, corr)
    # Re(c δp) = Re(Σ b δH)
    b = σ.*(c.*dH .+ conj.(c.*dHc))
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
