"""
    residues_variance(prob, poles; window_input = hanning, window_output = window_input, bs = 1024)

    residues_variance(prob, poles, order, alg::MdofEMA = LSCF(); window_input = hanning, window_output = window_input, bs = 1024)

Compute the mode residues and their variances due to the random errors of the FRFs

**Inputs**
* `prob::EMAProblem`: EMA problem containing the FRFs and their variance (see the keyword `varfrf` of `EMAProblem`, and `frf_variance`), or their covariance between the inputs (see the keyword `covfrf`, and `frf_covariance`)
* `poles`: Vector of complex poles used to compute the residues
* `order::Int`, `alg`: Order of the model and algorithm used to extract the poles with `poles_extraction`. If they are not given, the poles are assumed to be exact.
    * `LSCF()`: Least Squares Complex Frequency method (default)
    * `pLSCF()`: Polyreference Least Squares Complex Frequency method
* `window_input`: Window function applied to the input signals to estimate the FRFs (default: hanning, as in `tfestimate`)
* `window_output`: Window function applied to the output signals (default: same as window_input)
* `bs::Int`: Number of points used to sample the windows (default: 1024)

**Outputs**
* `res`: Residues, equal to those given by `mode_residues`
* `varres`: Variances of the residues, of the same size as `res`

**Notes**
* The variance of a complex residue is E[|δR|²], i.e. the sum of the variances of its real and imaginary parts, as for the FRFs.
* The errors are propagated to the first order, under the same assumptions as in `poles_variance`.
* The errors of the poles come from the same FRFs as those of the residues, and are thus correlated with them. If `order` and `alg` are given, this effect is taken into account. The poles can then be a selection of those extracted at this order, e.g. the physical ones.
* If the poles are assumed to be exact, the variances can be strongly underestimated, since the error of a residue is generally dominated by that of the damping ratio.
* Only the random error is estimated. The bias due to the modes out of the frequency range is not included.

**Reference**

[1] T. De Troyer, P. Guillaume, R. Pintelon and S. Vanlanduit. "Fast calculation of confidence intervals on parameter estimates of least-squares frequency-domain estimators". Mechanical Systems and Signal Processing, 23(2), pp. 261-273, 2009.
"""
function residues_variance(prob::EMAProblem, poles, args...; window_input = hanning, window_output = window_input, bs::Int = 1024)
    lin = residue_linearization(prob, poles, args...; window_input, window_output, bs)
    varres = similar(lin.res, eltype(prob.freq))
    np, no, ni = size(varres)
    for k in 1:np, o in 1:no, i in 1:ni
        Σ = joint_covariance(lin, k, [(o, i)])
        varres[k, o, i] = Σ[1, 1] + Σ[2, 2]
    end

    return lin.res, varres
end

"""
    modeshapes_variance(prob, poles; dpi = [1, 1], modetype = ComplexModes(), real_normalized = false, window_input = hanning, window_output = window_input, bs = 1024)

    modeshapes_variance(prob, poles, order, alg::MdofEMA = LSCF(); dpi = [1, 1], modetype = ComplexModes(), real_normalized = false, window_input = hanning, window_output = window_input, bs = 1024)

Compute the mode shapes and their variances due to the random errors of the FRFs

**Inputs**
* `prob`, `poles`, `order`, `alg`, `window_input`, `window_output`, `bs`: See `residues_variance`
* `dpi`: Driving point indices (default: [1, 1], see `modeshape_extraction`)
* `modetype::ModeType`: Type of mode shape
    * `ComplexModes()`: Complex mode shapes (default)
    * `RealModes()`: Mode shapes scaled to unit modal mass
* `real_normalized::Bool`: If true, `real_normalization` is applied to the mode shapes (default: false). With `RealModes()`, the mode shapes are then those given by `solve(prob, order, alg)`.

**Outputs**
* `ms`: Mode shapes, equal to those given by `modeshape_extraction` (and `real_normalization`)
* `varms`: Variances of the mode shapes, of the same size as `ms`

**Notes**
* The variance of a complex mode shape is E[|δΨ|²], i.e. the sum of the variances of its real and imaginary parts.
* See `residues_variance` for the assumptions and the influence of the errors of the poles.
* All the components depend on the residue at the driving point, whose error is thus propagated to the whole mode shape.
"""
function modeshapes_variance(prob::EMAProblem, poles, args...; dpi = [1, 1], modetype::ModeType = ComplexModes(), real_normalized::Bool = false, window_input = hanning, window_output = window_input, bs::Int = 1024)
    modetype isa OMAModes && throw(ArgumentError("The variance of the mode shapes is only available for ComplexModes and RealModes"))

    lin = residue_linearization(prob, poles, args...; window_input, window_output, bs)
    (; res, p) = lin
    ms = modeshape_extraction(res, p, LSCF(); dpi, modetype)[1]
    nx, np = size(ms)

    # FRFs from which the mode shapes are computed, as in `modeshape_extraction`
    no, ni = size(res)[2:3]
    frfs, d = no < ni ? ([(dpi[1], i) for i in 1:ni], dpi[2]) : ([(o, dpi[2]) for o in 1:no], dpi[1])

    varms = similar(ms, eltype(prob.freq))
    for k in 1:np
        Σ = joint_covariance(lin, k, frfs)
        Ψ = ms[:, k]
        J = modeshape_jacobian(modetype, Ψ, res[k, frfs[d]...], p, k, d)
        if real_normalized
            varms[:, k] .= diag(normalization_jacobian(Ψ)*J*Σ*(normalization_jacobian(Ψ)*J)')
        else
            v = diag(J*Σ*J')
            varms[:, k] .= v[1:nx] .+ v[nx+1:2nx]
        end
    end

    return (real_normalized ? real_normalization(ms) : ms), varms
end

"""
    residue_linearization(prob, poles; window_input, window_output, bs)
    residue_linearization(prob, poles, order, alg; window_input, window_output, bs)

Quantities required to linearize `mode_residues` around the measured FRFs. The variation of the residue of the mode k for the FRF c = (o, i) is:

δR = Σ_f G[k, f, c] δH_c(f) + Σ_m (A[k, m, c] δp_m + B[k, m, c] δp_m*)

**Outputs** (NamedTuple)
* `res`, `p`: Residues and corresponding poles
* `G`, `A`, `B`: Previous coefficients
* `σ`: Factor of the errors of the FRFs (see `error_factor`)
* `corr`: Correlation between the errors at different lines (see `line_correlation`)
* `Sc`: Coefficients of the variations of the real and imaginary parts of the poles, as a function of the independent errors, after application of the correlation between the lines (empty if the poles are assumed to be exact)
* `Cp`: Covariance matrix of the real and imaginary parts of the poles

Note: This function is not intended to be used directly
"""
function residue_linearization(prob::EMAProblem, poles, order::Int, alg::Union{LSCF, pLSCF} = LSCF(); window_input, window_output, bs)
    check_variance(prob)
    p = poles[.!isnan.(poles)]
    lin = lscf_linearization(alg, prob, order)

    # Coefficients of the variations of Re(p) and Im(p)
    dp = map(p) do pk
        if minimum(abs, lin.poles .- pk) > 0.01abs(pk)
            throw(ArgumentError("The pole $pk is not a pole of the model of order $order"))
        end
        measurement_layout.(Ref(alg), pole_sensitivity(lin, pk), Ref(size(prob.frf)))
    end

    return residue_linearization(prob, p, dp, line_correlation(window_input, window_output, bs))
end

residue_linearization(prob::EMAProblem, poles; window_input, window_output, bs) = (check_variance(prob); residue_linearization(prob, poles[.!isnan.(poles)], [], line_correlation(window_input, window_output, bs)))

function residue_linearization(::EMAProblem, poles, ::Int, alg::MdofEMA; kwargs...)
    throw(ArgumentError("The variance of the poles is not available for $(nameof(typeof(alg))). Use LSCF or pLSCF"))
end

function residue_linearization(prob::EMAProblem, p, dp::Vector, corr)
    (; frf, freq) = prob
    no, ni, nf = size(frf)
    np = length(p)

    # Same least-squares problem as in `mode_residues`
    lines = nonzero_lines(freq)
    ω = 2π*freq[lines]
    q = [p; conj(p)]
    P = [(1 ./(1im*ω .- transpose(q))) residual_terms(prob, ω)]
    D = @. 1/(1im*ω - $(transpose(q)))^2      # Derivatives of the columns of P with respect to the poles
    w = residue_weights(prob, lines)

    T = eltype(frf)
    res = mode_residues(prob, p)
    G = zeros(T, np, nf, no, ni)
    A = zeros(T, np, np, no, ni)
    B = zeros(T, np, np, no, ni)
    for i in 1:ni, o in 1:no
        wc = w isa AbstractVector ? w : @view w[:, (i - 1)*no + o]
        h = frf[o, i, lines]
        F = qr(wc.*P)
        Ri = inv(F.R)
        N = Ri*Ri'
        Gc = Ri*(Matrix(F.Q)'.*transpose(wc))
        X = Gc*h

        # δX = (P^H W² P)⁻¹ δP^H W² r + Gc (δH - δP X), where the columns of δP are proportional to δp or δp*
        t = D'*(wc.^2 .*(h - P*X))
        C1 = -(Gc[1:np, :]*D).*transpose(X[1:2np])
        C2 = N[1:np, 1:2np].*transpose(t)

        G[:, lines, o, i] .= Gc[1:np, :]
        A[:, :, o, i] .= C1[:, 1:np] .+ C2[:, np+1:2np]
        B[:, :, o, i] .= C1[:, np+1:2np] .+ C2[:, 1:np]
    end

    # Re(c δp) = Re(Σ b δH), with b = c dH + (c dHc)*, for the real (c = 1) and imaginary (c = -i) parts
    σ = error_factor(prob)
    S = [scale_errors(c.*dH .+ conj.(c.*dHc), σ) for c in (1, -1im) for (dH, dHc) in dp]
    Sc = [correlate_lines(s, corr) for s in S]

    Cp = [real(dot(c, s))/2 for s in S, c in Sc]

    return (; res, p, G, A, B, σ, corr, Sc, Cp)
end

function check_variance(prob::EMAProblem)
    isempty(prob.varfrf) && throw(ArgumentError("The variance of the FRFs is required, see the keyword varfrf of EMAProblem"))
end

"""
    correlate_lines(s, corr)

Array c such that E[Re(Σ u e) Re(Σ s e)] = Re(Σ u c*)/2, for errors e of unit variance whose correlation between the lines (last dimension) is given by `corr` (see `line_correlation`)

Note: This function is not intended to be used directly
"""
function correlate_lines(s, corr)
    nf = size(s, ndims(s))
    c = corr[1]*s
    line(a, r) = selectdim(a, ndims(a), r)
    for l in 1:min(length(corr), nf)-1
        line(c, 1+l:nf) .+= conj(corr[l + 1]).*line(s, 1:nf-l)
        line(c, 1:nf-l) .+= corr[l + 1].*line(s, 1+l:nf)
    end

    return c
end

"""
    joint_covariance(lin, k, frfs)

Covariance matrix of the errors of the residues of the mode `k` for the FRFs `frfs` (vector of tuples (o, i)), and of the poles

The variables are the real parts of the residues, their imaginary parts, the real parts of the poles and their imaginary parts. The covariances of the poles are zero if they are assumed to be exact.

Note: This function is not intended to be used directly
"""
function joint_covariance(lin, k, frfs)
    (; p, G, A, B, σ, corr, Sc, Cp) = lin
    n, np = length(frfs), length(p)

    # Direct contribution of the FRFs, as a function of the independent errors: an array (ni x nf) for each output
    U = [direct_errors(view(G, k, :, o, i), σ, o, i) for (o, i) in frfs]
    Uc = correlate_lines.(U, Ref(corr))

    # The real and imaginary parts are Re(δR) and Re(-iδR)
    Σ = zeros(real(eltype(G)), 2n + 2np, 2n + 2np)
    for b in 1:n, a in 1:b
        frfs[a][1] == frfs[b][1] || continue    # Independent outputs
        z = dot(Uc[b], U[a])/2
        Σ[a, b] = Σ[n+a, n+b] = real(z)
        Σ[b, a] = Σ[n+b, n+a] = real(z)
        Σ[a, n+b] = Σ[n+b, a] = -imag(z)
        Σ[n+a, b] = Σ[b, n+a] = imag(z)
    end
    isempty(Sc) && return Σ

    Σ[2n+1:end, 2n+1:end] .= Cp
    for r in 1:2np, a in 1:n
        z = @views dot(Sc[r][frfs[a][1], :, :], U[a])/2
        Σ[a, 2n+r] = Σ[2n+r, a] = real(z)
        Σ[n+a, 2n+r] = Σ[2n+r, n+a] = imag(z)
    end

    # Contribution of the poles: A δp + B δp* = (A + B) Re(δp) + i(A - B) Im(δp)
    J = Matrix{eltype(Σ)}(I, size(Σ))
    for (a, (o, i)) in enumerate(frfs), m in 1:np
        cr = A[k, m, o, i] + B[k, m, o, i]
        ci = 1im*(A[k, m, o, i] - B[k, m, o, i])
        J[a, 2n+m], J[n+a, 2n+m] = reim(cr)
        J[a, 2n+np+m], J[n+a, 2n+np+m] = reim(ci)
    end

    return J*Σ*J'
end

# Coefficients of the independent errors (ni x nf) for the linear combination g of the errors of the FRF (o, i), see `scale_errors`
function direct_errors(g, σ::AbstractArray{<:Real, 3}, o, i)
    u = zeros(eltype(g), size(σ, 2), length(g))
    for (f, gf) in enumerate(g)
        iszero(gf) || (u[i, f] = gf*σ[o, i, f])
    end

    return u
end

function direct_errors(g, L::AbstractArray{<:Number, 4}, o, i)
    u = zeros(promote_type(eltype(g), eltype(L)), size(L, 2), length(g))
    for (f, gf) in enumerate(g), j in 1:i
        iszero(gf) || (u[j, f] = gf*L[o, i, j, f])
    end

    return u
end

"""
    modeshape_jacobian(modetype::ModeType, Ψ, Rd, p, k, d)

Derivatives of the real and imaginary parts of the mode shape `Ψ` with respect to the variables of `joint_covariance`, where `Rd` is the residue at the driving point, of index `d`

Note: This function is not intended to be used directly
"""
function modeshape_jacobian(modetype::ModeType, Ψ, Rd, p, k, d)
    n, np = length(Ψ), length(p)
    s = sqrt(Rd)

    # Complex derivatives with respect to the residues: Ψ = R/√Rd
    dΨ = Matrix{eltype(Ψ)}(I, n, n)*modeshape_scale(modetype, p[k])
    if abs(s) > eps()
        dΨ ./= s
        dΨ[:, d] .-= Ψ/2Rd
    end

    J = zeros(real(eltype(Ψ)), 2n, 2n + 2np)
    J[1:n, 1:n] .= J[n+1:2n, n+1:2n] .= real(dΨ)
    J[n+1:2n, 1:n] .= imag(dΨ)
    J[1:n, n+1:2n] .= -imag(dΨ)

    # Modal mass: the scaling factor depends on the imaginary part of the pole
    if modetype isa RealModes
        J[1:n, 2n+np+k] .= real(Ψ)/2imag(p[k])
        J[n+1:2n, 2n+np+k] .= imag(Ψ)/2imag(p[k])
    end

    return J
end

# Factor applied to the complex mode shapes by `modeshape_extraction`
modeshape_scale(::ComplexModes, p) = one(p)
modeshape_scale(::RealModes, p) = 1/sqrt(1/(2im*imag(p)))

"""
    normalization_jacobian(Ψ)

Derivatives of the mode shape given by `real_normalization` with respect to the real and imaginary parts of the mode shape `Ψ`

Note: This function is not intended to be used directly
"""
function normalization_jacobian(Ψ)
    x, y = real(Ψ), imag(Ψ)

    # Slope of the line fitted to the points (x, y): a = Σ xc yc/Σ xc²
    xc, yc = x .- mean(x), y .- mean(y)
    Sxx = sum(abs2, xc)
    a = dot(xc, yc)/Sxx
    θ = atan(a)

    # ϕ = Re(Ψ exp(-iθ)), so that δϕ = Re(δΨ exp(-iθ)) + Im(Ψ exp(-iθ)) δθ
    dθ = [(yc .- 2a*xc); xc]/(Sxx*(1 + a^2))

    return [cos(θ)*I(length(x)) sin(θ)*I(length(x))] .+ imag(Ψ*cis(-θ)).*dθ'
end
