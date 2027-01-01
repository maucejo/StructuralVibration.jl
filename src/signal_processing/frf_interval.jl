"""
    frf_interval(H, varH; level = 0.95, dof = Inf)

Credible intervals of the magnitude and phase of transfer functions, computed from their variance

**Inputs**
* `H::AbstractArray`: Estimated transfer function(s), of any size
* `varH::AbstractArray`: Variance of `H` (see `frf_variance`), of the same size as `H`
* `level::Real`: Probability that the interval contains the exact value (default: 0.95)
* `dof::Real`: Number of real degrees of freedom of the estimation of `varH`, at least equal to 2 (default: Inf, i.e. the variance is assumed to be exactly known)
    * `SISO()`: `dof = 2(navg - 1)`
    * `MIMO()`: `dof = 2(navg - ni)`, where `ni` is the number of inputs

**Output**
* `interval`: Named tuple containing
    * `magnitude`: Named tuple `(; lower, upper)` containing the bounds of the magnitude
    * `phase`: Named tuple `(; lower, upper)` containing the bounds of the phase (in rad)

**Notes**
* The errors are assumed to be Gaussian and equally distributed between the real and imaginary parts, and no prior information is given on the transfer function. If the variance is known, the magnitude follows a Rice distribution. Otherwise, the Gaussian distribution is replaced by a bivariate Student distribution. The finite value of `dof` is recommended as soon as the number of averages is known, especially if it is low.
* The interval of the magnitude has equal probabilities on both sides, and its lower bound is always positive. The interval of the phase is centered on `angle(H)`. It is not wrapped, so that its bounds can be outside [-π, π].
* If the variance is zero, the interval is reduced to the estimate. If it is infinite or undefined, the magnitude is in [0, Inf] and the phase is known to within ±π.
* The assumption on the errors holds for `H1Est()`, and to the first order for `H2Est()`. For the other estimators, the intervals are only valid if the coherence is close to 1. They are not valid at 0 Hz, where the transfer function is real.
* If the exact magnitude is lower than the standard deviation, e.g. at the bottom of an antiresonance, it is often below the lower bound: if the estimation is repeated, the 95 % intervals contain it in only about 50 % of the cases when it is 4 times lower. The lower bound is then not meaningful.
* The intervals are valid for each frequency separately, not for the whole curve. The bias of the estimate (leakage, noise on the input) is not included.

**References**

[1] S. O. Rice. "Mathematical analysis of random noise". Bell System Technical Journal, 24(1), pp. 46-156, 1945.

[2] R. F. Pawula, S. O. Rice and J. H. Roberts. "Distribution of the phase angle between two vectors perturbed by Gaussian noise". IEEE Transactions on Communications, 30(8), pp. 1828-1841, 1982.
"""
function frf_interval(H::AbstractArray{<:Number}, varH::AbstractArray{<:Real}; level::Real = 0.95, dof::Real = Inf)
    check_frf_errors(H, varH, dof)
    dof ≥ 2 || throw(ArgumentError("The number of degrees of freedom must be at least equal to 2"))
    0 < level < 1 || throw(ArgumentError("The level must be between 0 and 1"))

    T = float(real(promote_type(eltype(H), eltype(varH))))
    table = IntervalTable(Float64(level), Float64(dof))

    lower, upper, phase_lower, phase_upper = ntuple(_ -> similar(H, T), 4)
    for k in eachindex(H, varH, lower, upper, phase_lower, phase_upper)
        h = abs(H[k])
        ϕ = angle(H[k])
        s = sqrt(varH[k]/2)     # Standard deviation of the real and imaginary parts

        if iszero(s)
            lower[k], upper[k], Δϕ = h, h, zero(T)
        elseif isfinite(h) && isfinite(s)
            δl, δu, Δϕ = reduced_bounds(table, h, s)
            lower[k] = max(h + s*δl, zero(T))
            upper[k] = h + s*δu
        else
            lower[k], upper[k], Δϕ = zero(T), T(Inf), T(π)
        end

        phase_lower[k] = ϕ - Δϕ
        phase_upper[k] = ϕ + Δϕ
    end

    return (; magnitude = (; lower, upper), phase = (; lower = phase_lower, upper = phase_upper))
end

"""
    frf_samples(H, varH, n; dof = Inf, rng = Random.default_rng())

    frf_samples(H, covH, n; dof = Inf, rng = Random.default_rng())

Random samples of transfer functions, representative of their uncertainty

They are used to propagate the uncertainty to any quantity computed from the transfer functions, e.g. a mean square mobility or a transmissibility.

**Inputs**
* `H::AbstractArray`: Estimated transfer function(s)
* `varH::AbstractArray`: Variance of `H` (see `frf_variance`), of the same size as `H`. The errors of all the transfer functions are then independent.
* `covH::AbstractArray`: Covariance of `H` between the inputs (see `frf_covariance`) - size (no, ni, ni, nf). `H` is then of size (no, ni, nf), and the errors are only independent between the outputs and between the frequencies.
* `n::Int`: Number of samples
* `dof::Real`: Number of real degrees of freedom of the estimation of the variance (default: Inf, i.e. the variance is assumed to be exactly known). See `frf_interval`.
* `rng::AbstractRNG`: Random number generator

**Output**
* `samples`: Samples of `H` - size (size(H)..., n)

**Notes**
* The samples are consistent with the intervals given by `frf_interval`, whose assumptions also apply here.
* For a finite value of `dof`, the variance of the samples is `varH*dof/(dof - 2)`, because the uncertainty on `varH` is taken into account. It is infinite if `dof ≤ 2`.
* If the variance of a transfer function is infinite or undefined, its samples are equal to `NaN`.

**Reference**

[1] G. Marsaglia and W. W. Tsang. "A simple method for generating gamma variables". ACM Transactions on Mathematical Software, 26(3), pp. 363-372, 2000.
"""
function frf_samples(H::AbstractArray{<:Number, N}, varH::AbstractArray{<:Real, N}, n::Int; dof::Real = Inf, rng::AbstractRNG = Random.default_rng()) where {N}
    check_frf_errors(H, varH, dof)
    n ≥ 1 || throw(ArgumentError("The number of samples must be at least equal to 1"))

    T = float(real(promote_type(eltype(H), eltype(varH))))
    samples = Array{Complex{T}}(undef, size(H)..., n)
    for sample in eachslice(samples, dims = N + 1)
        for (k, h, v) in zip(eachindex(sample), H, varH)
            e = student_scale(rng, T, dof)*randn(rng, Complex{T})
            sample[k] = isfinite(v) ? h + sqrt(T(v))*e : Complex{T}(NaN, NaN)
        end
    end

    return samples
end

function frf_samples(H::AbstractArray{<:Number, 3}, covH::AbstractArray{<:Number, 4}, n::Int; dof::Real = Inf, rng::AbstractRNG = Random.default_rng())
    no, ni, nf = size(H)
    if size(covH) != (no, ni, ni, nf)
        throw(DimensionMismatch("The covariance must be of size (no, ni, ni, nf) = ($no, $ni, $ni, $nf)"))
    end
    dof > 0 || throw(ArgumentError("The number of degrees of freedom must be positive"))
    n ≥ 1 || throw(ArgumentError("The number of samples must be at least equal to 1"))

    T = float(real(promote_type(eltype(H), eltype(covH))))
    samples = Array{Complex{T}}(undef, no, ni, nf, n)
    L = Matrix{Complex{T}}(undef, ni, ni)
    e = Vector{Complex{T}}(undef, ni)
    @views for f in 1:nf, o in 1:no
        C = covH[o, :, :, f]

        # Undefined covariance, e.g. undefined coherence
        if any(isnan, C)
            samples[o, :, f, :] .= Complex{T}(NaN, NaN)
            continue
        end

        # δH = L e, with C = L L^H
        fill!(L, zero(Complex{T}))
        covariance_factor!(L, C)
        for k in 1:n
            # The errors of the FRFs of an output depend on the same estimate of the noise
            randn!(rng, e)
            e .*= student_scale(rng, T, dof)
            for i in 1:ni
                samples[o, i, f, k] = isfinite(C[i, i]) ? H[o, i, f] + sum(L[i, j]*e[j] for j in 1:i) : Complex{T}(NaN, NaN)
            end
        end
    end

    return samples
end

function check_frf_errors(H, varH, dof)
    if size(H) != size(varH)
        throw(DimensionMismatch("The transfer functions and their variance must have the same size"))
    end

    any(<(0), varH) && throw(ArgumentError("The variance of the transfer functions must be positive"))
    dof > 0 || throw(ArgumentError("The number of degrees of freedom must be positive"))

    return nothing
end

"""
    student_scale(rng, T, dof)

Random factor sqrt(dof/w) by which a Gaussian vector is multiplied to obtain a multivariate Student distribution, where w follows a χ² distribution with `dof` degrees of freedom

Note: This function is not intended to be used directly
"""
student_scale(rng, ::Type{T}, dof) where {T} = isinf(dof) ? one(T) : T(sqrt(dof/2rand_gamma(rng, dof/2)))

# Gamma distribution of shape a and unit scale (Marsaglia and Tsang, 2000)
function rand_gamma(rng, a)
    a < 1 && return rand_gamma(rng, a + 1)*rand(rng)^(1/a)

    d = a - 1/3
    c = 1/sqrt(9d)
    while true
        x = randn(rng)
        v = (1 + c*x)^3
        v > 0 && log(rand(rng)) < x^2/2 + d*(1 - v + log(v)) && return d*v
    end
end

"""
    IntervalTable(level, dof)

Bounds of the credible intervals as a function of the signal-to-noise ratio κ = |H|/s, where s is the standard deviation of the real and imaginary parts of `H`

The bounds are smooth functions of x = κ/(κ + 2), which is between 0 (no signal) and 1 (no noise). They are computed at the Chebyshev points, then interpolated. The relative error is lower than 1e-5 up to a level of 99 %, and of the order of 1e-4 at 99.9 %.

**Fields**
* `x`: Interpolation points
* `w`: Barycentric weights
* `lower`, `upper`: Bounds of the magnitude, (|H|_bound - |H|)/s
* `phase`: Half-width of the interval of the phase, multiplied by κ + 2

Note: This structure is not intended to be used directly
"""
struct IntervalTable
    x::Vector{Float64}
    w::Vector{Float64}
    lower::Vector{Float64}
    upper::Vector{Float64}
    phase::Vector{Float64}

    function IntervalTable(level::Float64, dof::Float64; n::Int = 64)
        x = [sinpi(k/2n)^2 for k in 0:n]
        w = [(-1.)^k*(0 < k < n ? 1. : 0.5) for k in 0:n]
        nodes, weights = gausslegendre(128)

        lower, upper, phase = ntuple(_ -> similar(x), 3)
        for (k, xk) in enumerate(x)
            if k > n
                # No noise: the errors of the magnitude and of the phase follow a univariate distribution
                q = central_quantile(level, dof)
                lower[k], upper[k], phase[k] = -q, q, q
            else
                κ = 2xk/(1 - xk)
                lower[k] = magnitude_quantile((1 - level)/2, κ, dof) - κ
                upper[k] = magnitude_quantile((1 + level)/2, κ, dof) - κ
                phase[k] = (κ + 2)*phase_halfwidth(level, κ, dof, nodes, weights)
            end
        end

        return new(x, w, lower, upper, phase)
    end
end

"""
    reduced_bounds(table::IntervalTable, h, s)

Bounds of the magnitude with respect to `h`, divided by `s`, and half-width of the interval of the phase

Note: This function is not intended to be used directly
"""
function reduced_bounds(table::IntervalTable, h, s)
    # κ may overflow if s is very small
    x = h/(h + 2s)

    num = (0., 0., 0.)
    den = 0.
    for k in eachindex(table.x)
        values = (table.lower[k], table.upper[k], table.phase[k])
        dx = x - table.x[k]
        if iszero(dx)
            num, den = values, 1.
            break
        end

        c = table.w[k]/dx
        num = num .+ c.*values
        den += c
    end
    δl, δu, phase = num./den

    # 1/(κ + 2) = s/(h + 2s)
    return δl, δu, phase*(s/(h + 2s))
end

"""
    radial_survival(d², dof)

Probability that the distance between a bivariate Student variable (Gaussian if `dof = Inf`) and its center is greater than d

Note: This function is not intended to be used directly
"""
radial_survival(d², dof) = isinf(dof) ? exp(-d²/2) : exp(-dof/2*log1p(d²/dof))

"""
    magnitude_cdf(ρ, κ, dof)

Probability that the magnitude of a bivariate Student variable (Gaussian if `dof = Inf`) of unit scale, centered at a distance κ from the origin, is lower than ρ

The integral over the disk is converted into an integral over its boundary with the divergence theorem. The integrand is a smooth periodic function, for which the trapezoidal rule converges exponentially.

Note: This function is not intended to be used directly
"""
function magnitude_cdf(ρ, κ, dof)
    n = ceil(Int, 64 + 8max(ρ, κ))

    s = 0.
    for k in 0:n
        c = cospi(k/n)
        d² = (κ - ρ)^2 + 2κ*ρ*(1 - c)
        q = d² < 1e-12 ? 0.5 : (1 - radial_survival(d², dof))/d²
        s += (0 < k < n ? 1. : 0.5)*q*ρ*(ρ - κ*c)
    end

    return s/n
end

"""
    phase_tail(Δϕ, κ, dof, nodes, weights)

Probability that the phase of the variable defined in `magnitude_cdf` is not in [-Δϕ, Δϕ]

It is given by the formula of Pawula et al. for a Gaussian variable, whose average over the variance has a closed form for a Student variable. `nodes` and `weights` are those of a Gauss-Legendre quadrature.

Note: This function is not intended to be used directly
"""
function phase_tail(Δϕ, κ, dof, nodes, weights)
    a = (κ*sin(Δϕ))^2
    half = (π - Δϕ)/2

    return half/π*sum(w*radial_survival(a/sin(half*(1 + y))^2, dof) for (y, w) in zip(nodes, weights))
end

function magnitude_quantile(p, κ, dof)
    upper = κ + 1.
    while magnitude_cdf(upper, κ, dof) < p
        upper += upper
    end

    return find_root(ρ -> magnitude_cdf(ρ, κ, dof) - p, 0., upper)
end

phase_halfwidth(level, κ, dof, nodes, weights) = find_root(Δϕ -> 1 - level - phase_tail(Δϕ, κ, dof, nodes, weights), 0., Float64(π))

# Bound q such that P(|t| < q) = level for a univariate Student variable (Gaussian if dof = Inf)
function central_quantile(level, dof)
    isinf(dof) && return sqrt(2)*erfinv(level)

    # dof/(dof + t²) follows a beta distribution
    y, yc = beta_inc_inv(dof/2, 0.5, 1 - level)

    return sqrt(dof*yc/y)
end

"""
    find_root(f, a, b)

Root of the increasing function `f` between `a` and `b`, computed by the Illinois method

Note: This function is not intended to be used directly
"""
function find_root(f, a::Float64, b::Float64)
    fa, fb = f(a), f(b)
    side = 0
    for _ in 1:200
        c = (a*fb - b*fa)/(fb - fa)
        a < c < b || (c = (a + b)/2)
        fc = f(c)
        (iszero(fc) || b - a ≤ 1e-13*b) && return c

        if fc > 0
            abs(b - c) ≤ 1e-13*b && return c
            b, fb = c, fc
            side == 1 && (fa /= 2)
            side = 1
        else
            abs(c - a) ≤ 1e-13*b && return c
            a, fa = c, fc
            side == -1 && (fb /= 2)
            side = -1
        end
    end

    return (a + b)/2
end
