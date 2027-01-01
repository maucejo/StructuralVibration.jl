"""
    solve(prob::EMAProblem, poles, alg::MLMM; dpi = [1, 1], driving_points = [dpi], window_input = hanning, window_output = window_input, bs = 1024)

Refine the poles and the residues of an experimental modal analysis with the MLMM method (Maximum Likelihood estimation based on the Modal Model)

**Inputs**
* `prob::EMAProblem`: EMA problem containing the FRFs and, preferably, their variance (keyword `varfrf`) or their covariance between the inputs (keyword `covfrf`)
* `poles`: Initial poles, i.e. a vector of complex poles or the structure returned by `poles_selection`
* `alg::MLMM`: Parameters of the method (see `MLMM`)
* `dpi`: Driving point indices - default = [1, 1]
    * `dpi[1]`: Driving point index on the measurement mesh
    * `dpi[2]`: Driving point index on the excitation mesh
* `driving_points`: Vector of the pairs (output, input) located at the same point and in the same direction, used if `reciprocity = true` or `reject = true` (default: [dpi])
* `window_input`: Window function applied to the input signals to estimate the FRFs (default: hanning, as in `tfestimate`)
* `window_output`: Window function applied to the output signals (default: same as window_input)
* `bs::Int`: Number of points used to sample the windows (default: 1024)

**Output**
* `sol::MLMMSolution`: Refined modal parameters, variances of the natural frequencies and damping ratios, and information about the convergence

**Notes**
* The FRFs are described by the modal model H(ω) = Σ [ψL/(s - λ) + (ψL)*/(s - λ*)] + LR/s² + UR, with s = iω, where ψ and L are the mode shape and the participation factors of each mode, and LR and UR are real lower and upper residuals.
* The parameters minimize the sum of the squared differences between the measured and modeled FRFs, weighted by the inverse of the (co)variance of the FRFs. If it is not given, the weights are uniform and the variances of the modal parameters are not computed.
* The number of modes is that of the initial poles, which must be physical and close enough to the solution. The invalid poles (`NaN`) are ignored.
* The windows have no influence on the modal parameters, but only on their variances, because they correlate the errors of neighboring frequency lines. Use `window_input = rect` if the errors are independent.
* With `alg.reciprocity = true`, the residues and the residuals satisfy H[o₁, i₂] = H[o₂, i₁] for all the driving points (o₁, i₁) and (o₂, i₂). At least two driving points are required.
* With `alg.reject = true`, a mode is removed if adding a mass at one of the driving points increases its damped natural frequency, i.e. if Im(-λ² ψₘLₘ) > 0 at the point m. Several driving points make the rejection more efficient. They must not be on a node of a physical mode, and the sign of the sensors must be correct: otherwise, physical modes can be rejected. Some spurious modes can remain, generally with a large variance.
* The variances describe the random errors, for a model assumed to be exact. They include neither the leakage nor the errors due to a wrong number of modes. See `poles_variance` for the other assumptions.

**References**

[1] M. El-Kafafy, T. De Troyer, B. Peeters and P. Guillaume. "Fast maximum-likelihood identification of modal parameters with uncertainty intervals: A modal model-based formulation". Mechanical Systems and Signal Processing, 37, pp. 422-439, 2013.

[2] M. El-Kafafy, B. Peeters, P. Guillaume and T. De Troyer. "Constrained maximum likelihood modal parameter identification applied to structural dynamics". Mechanical Systems and Signal Processing, 72-73, pp. 567-589, 2016.

[3] M. El-Kafafy, B. Peeters, T. Geluk and P. Guillaume. "The MLMM modal parameter estimation method: A new feature to maximize modal model robustness". Mechanical Systems and Signal Processing, 120, pp. 465-485, 2019.
"""
function solve(prob::EMAProblem, poles::AbstractVector{<:Complex}, alg::MLMM; dpi = [1, 1], driving_points = [dpi], window_input = hanning, window_output = window_input, bs::Int = 1024)
    valid = findall(!isnan, poles)
    p0 = poles[valid]
    isempty(p0) && throw(ArgumentError("At least one initial pole is required"))
    all(p -> real(p) < 0 && imag(p) > 0, p0) || throw(ArgumentError("The initial poles must have a negative real part and a positive imaginary part"))

    corr = line_correlation(window_input, window_output, bs)

    # Function barrier: the type of the weights depends on the data
    return mlmm_solve(prob, mlmm_data(prob, alg, driving_points), p0, valid, alg, dpi, corr)
end

solve(prob::EMAProblem, sel::PolesSelection, alg::MLMM; kwargs...) = solve(prob, sel.poles, alg; kwargs...)

# Levenberg-Marquardt algorithm
function mlmm_solve(prob, data, p0, valid, alg, dpi, corr)
    mlmm_check_size(data, length(p0))

    kept = copy(valid)
    θ, ref = mlmm_start(prob, p0, data)
    sys = mlmm_system(data, θ, ref)
    cost0 = sys.cost
    if alg.reject
        θ, ref, sys, _ = mlmm_reject!(kept, data, θ, ref, sys)
    end

    μ = 1e-3
    niter = 0
    converged = false
    while niter < alg.maxiter && !converged
        niter += 1
        d = diag(sys.M)
        δ = (sys.M + μ*Diagonal(d))\sys.D

        # The cost cannot be significantly reduced
        if dot(δ, sys.D) ≤ alg.tol*sys.cost || sys.cost ≤ (10eps(typeof(cost0)))^2*data.energy
            converged = true
            break
        end

        θn = mlmm_update(data, θ, ref, δ)
        accepted = all(p -> real(p) < 0 && imag(p) > 0, θn.p)
        if accepted
            sysn = mlmm_system(data, θn, ref)
            accepted = sysn.cost < sys.cost
        end

        if accepted
            converged = sys.cost - sysn.cost ≤ alg.tol*sys.cost
            θ, sys = θn, sysn
            μ /= 10

            # The cost can increase when modes are removed: the iterations must go on
            if alg.reject
                θ, ref, sys, rejected = mlmm_reject!(kept, data, θ, ref, sys)
                converged &= !rejected
            end
        else
            μ *= 10
            μ > 1e12 && break
        end
    end
    converged || @warn "MLMM has not converged after $niter iterations. Check the initial poles or increase maxiter."

    # Modal parameters
    res, lr, ur = mlmm_residues(data, θ, sys)
    # RealModes() only scales the mode shapes to unit modal mass: they are still complex, and are converted into real ones by `mlmm_modeshapes`. The constraint on the residues is given by `alg.modetype`.
    Ψ, ci = modeshape_extraction(res, θ.p, LSCF(); dpi, modetype = RealModes())
    varfn, varξn = mlmm_variance(prob, data, θ, sys, corr)

    return MLMMSolution(EMASolution(θ.p, mlmm_modeshapes(alg.modetype, Ψ), ci, res, lr, ur), varfn, varξn, cost0, sys.cost, niter, converged, kept)
end

# Number of equations and of real parameters
function mlmm_check_size(data, np)
    (; H, groups, shape_dirs, factor_dirs) = data
    ni, nf = size(H, 2), size(H, 3)
    nlin(g) = length(shape_dirs)*np + 2g.nres
    neq(g) = 2length(g.outputs)*ni*nf
    nθ = np*(2 + length(factor_dirs)*(ni - 1))
    if any(g -> neq(g) < nlin(g), groups) || sum(neq, groups) < nθ + sum(nlin, groups)
        throw(ArgumentError("The number of frequency lines ($nf) is too small to identify $np modes"))
    end
end

mlmm_modeshapes(::ComplexModes, Ψ) = size(Ψ, 1) > 1 ? real_normalization(Ψ) : real(Ψ)

# The mode shapes are already real, or purely imaginary if the driving point residue has the wrong sign
mlmm_modeshapes(::RealModes, Ψ) = stack(sum(abs2, real(ψ)) ≥ sum(abs2, imag(ψ)) ? real(ψ) : imag(ψ) for ψ in eachcol(Ψ))

"""
    mlmm_sensitivity(data, θ, sys)

Sensitivity Im(-λ² ψₘLₘ) of the damped natural angular frequency of each mode to a mass added at each driving point m (np x number of driving points). It is negative for a physical mode.

Note: This function is not intended to be used directly
"""
mlmm_sensitivity(data, θ, sys) = [imag(-θ.p[r]^2*sys.ψ[r, o]*θ.L[r, i]) for r in eachindex(θ.p), (o, i) in data.pairs]

"""
    mlmm_reject!(kept, data, θ, ref, sys)

Remove the modes whose mass sensitivity is positive at one or more driving points, and update the vector `kept` of the indices of the modes

**Outputs**
* `θ`, `ref`, `sys`: Parameters and reduced system without the rejected modes
* `rejected`: true if at least one mode is rejected

Note: This function is not intended to be used directly
"""
function mlmm_reject!(kept, data, θ, ref, sys)
    keep = findall(s -> all(≤(0), s), eachrow(mlmm_sensitivity(data, θ, sys)))
    length(keep) == length(θ.p) && return θ, ref, sys, false
    isempty(keep) && throw(ArgumentError("All the modes have a positive mass sensitivity at one of the driving points. Check the driving points and the sign of the FRFs."))

    keepat!(kept, keep)
    θk, refk = (; p = θ.p[keep], L = θ.L[keep, :]), ref[keep]

    return θk, refk, mlmm_system(data, θk, refk), true
end

"""
    mlmm_data(prob::EMAProblem, alg = MLMM(), driving_points = [(1, 1)])

Data used by the MLMM method

If there are more inputs than outputs, the roles of the inputs and outputs are exchanged to reduce the number of nonlinear parameters. This is not possible if the errors are correlated between the inputs (`covfrf`).

**Outputs** (NamedTuple)
* `H`: FRFs (no x ni x nf)
* `s`: Laplace variable iω
* `ω0`: Scaling factor of the lower residual
* `W`: Weights of the FRFs (see `mlmm_variance_weights` and `mlmm_covariance_weights`)
* `energy`: Weighted sum of the squares of the FRFs
* `lines`: Frequency lines
* `transposed`: true if the inputs and outputs are exchanged
* `pairs`: Driving points (output, input)
* `groups`: Groups of outputs whose linear parameters are independent (see `mlmm_groups`)
* `shape_dirs`, `factor_dirs`: Directions in the complex plane of the components of the mode shapes and of the participation factors: 1 and i if the modes are complex, i and 1 respectively if they are real, so that the residues are purely imaginary

Note: This function is not intended to be used directly
"""
function mlmm_data(prob::EMAProblem{C, R}, alg = MLMM(), driving_points = [(1, 1)]) where {C, R}
    pairs = mlmm_pairs(prob, driving_points)
    shape_dirs, factor_dirs = mlmm_directions(C, alg.modetype)
    lines = nonzero_lines(prob.freq)
    ω = 2π*prob.freq[lines]
    s, ω0 = 1im*ω, mean(ω)

    if isempty(prob.covfrf)
        transposed = size(prob.frf, 2) > size(prob.frf, 1)
        dims = transposed ? (2, 1, 3) : (1, 2, 3)
        H = permutedims(prob.frf[:, :, lines], dims)
        W = permutedims(mlmm_variance_weights(prob, lines), dims)
        transposed && (pairs = reverse.(pairs))
        groups = mlmm_groups(size(H, 1), size(H, 2), pairs, alg.reciprocity)
        return (; H, s, ω0, W, energy = weighted_energy(W, H), lines, transposed, pairs, groups, shape_dirs, factor_dirs)
    end

    H = prob.frf[:, :, lines]
    W = mlmm_covariance_weights(prob, lines)
    groups = mlmm_groups(size(H, 1), size(H, 2), pairs, alg.reciprocity)
    return (; H, s, ω0, W, energy = weighted_energy(W, H), lines, transposed = false, pairs, groups, shape_dirs, factor_dirs)
end

mlmm_directions(::Type{C}, ::ComplexModes) where {C} = C[1, im], C[1, im]
mlmm_directions(::Type{C}, ::RealModes) where {C} = C[im], C[1]

function mlmm_pairs(prob, driving_points)
    pairs = Tuple{Int, Int}[(dp[1], dp[2]) for dp in driving_points]
    isempty(pairs) && throw(ArgumentError("At least one driving point is required"))
    no, ni = size(prob.frf, 1), size(prob.frf, 2)
    all(p -> 1 ≤ p[1] ≤ no && 1 ≤ p[2] ≤ ni, pairs) || throw(ArgumentError("The indices of the driving points are not consistent with the size of the FRF matrix"))
    allunique(first.(pairs)) && allunique(last.(pairs)) || throw(ArgumentError("An output or an input can only belong to one driving point"))

    return pairs
end

"""
    mlmm_groups(no, ni, pairs, reciprocity)

Groups of outputs whose linear parameters are independent

Without constraint, each output is a group, whose linear parameters are the components of the mode shapes and the residuals. If the reciprocity is imposed, the driving points form a single group. Their mode shape components are QL, where Q is a scaling factor of each mode, which replaces them in the linear parameters, and their residuals are symmetric.

**Output**
* `groups`: Vector of NamedTuples
    * `outputs`: Indices of the outputs
    * `inputs`: Indices of the corresponding inputs, or 0 without constraint
    * `idres`: Index of the residuals of each FRF of the group (outputs x inputs)
    * `nres`: Number of independent lower (or upper) residuals

Note: This function is not intended to be used directly
"""
function mlmm_groups(no, ni, pairs, reciprocity)
    free = [(outputs = [o], inputs = [0], idres = reshape(collect(1:ni), 1, ni), nres = ni) for o in 1:no]
    reciprocity || return free
    length(pairs) > 1 || throw(ArgumentError("At least two driving points are required to impose the reciprocity"))

    outputs, inputs = first.(pairs), last.(pairs)
    idres = zeros(Int, length(pairs), ni)
    nres = 0
    for (k, _) in enumerate(outputs), i in 1:ni
        # Symmetric FRF, if already numbered
        l = findfirst(==(i), inputs)
        if l !== nothing && l < k
            idres[k, i] = idres[l, inputs[k]]
        else
            idres[k, i] = (nres += 1)
        end
    end

    return [[(; outputs, inputs, idres, nres)]; free[setdiff(1:no, outputs)]]
end

weighted_energy(W, H) = sum(sum(abs2, apply_weights(W, o, output_frfs(H, o))) for o in axes(H, 1))

# FRFs of the output `o` (nf x ni x 1)
output_frfs(H, o) = permutedims(H[o:o, :, :], (3, 2, 1))

"""
    mlmm_variance_weights(prob::EMAProblem, lines)

Weights W = √(2/var) (no x ni x nf), such that the real and imaginary parts of the weighted errors W δH have a unit variance, or ones if the variance of the FRFs is not given

As in `mode_residues`, the lines at which the variance is infinite or undefined are ignored, and the variances equal to zero are replaced by the lowest non-zero variance of the FRF.

Note: This function is not intended to be used directly
"""
function mlmm_variance_weights(prob::EMAProblem{C, R}, lines) where {C, R}
    no, ni = size(prob.frf, 1), size(prob.frf, 2)
    isempty(prob.varfrf) && return ones(R, no, ni, length(lines))

    v = prob.varfrf[:, :, lines]
    vmin = lowest_variances(v)

    return [isfinite(v[o, i, f]) ? sqrt(2/max(v[o, i, f], vmin[o, i])) : zero(R) for o in 1:no, i in 1:ni, f in axes(v, 3)]
end

"""
    mlmm_covariance_weights(prob::EMAProblem, lines)

Weights W = √2 L⁻¹ (no x ni x ni x nf), where L is the Cholesky factor of the covariance between the inputs, for each output and frequency line. The real and imaginary parts of the weighted errors W δH are then independent, with a unit variance.

The infinite, undefined and zero variances are processed as in `mlmm_variance_weights`.

Note: This function is not intended to be used directly
"""
function mlmm_covariance_weights(prob::EMAProblem{C, R}, lines) where {C, R}
    no, ni = size(prob.frf, 1), size(prob.frf, 2)
    v = prob.varfrf[:, :, lines]
    vmin = lowest_variances(v)

    W = zeros(C, no, ni, ni, length(lines))
    for (k, f) in enumerate(lines), o in 1:no
        idx = findall(isfinite, v[o, :, k])
        isempty(idx) && continue

        Σ = prob.covfrf[o, idx, idx, f]
        for (a, i) in enumerate(idx)
            Σ[a, a] = max(real(Σ[a, a]), vmin[o, i])
        end
        F = cholesky(Hermitian(Σ), check = false)
        if !issuccess(F)
            # Singular covariance: some combinations of the FRFs are exact
            F = cholesky(Hermitian(Σ + sqrt(eps(R))*Diagonal(Σ)))
        end
        W[o, idx, idx, k] .= sqrt(R(2))*inv(F.L)
    end

    return W
end

# Lowest non-zero variance of each FRF, or of all the FRFs if a FRF has only zero variances (no matter its value if there is no random error)
function lowest_variances(v::AbstractArray{R, 3}) where {R}
    lowest(x) = minimum(y -> isfinite(y) && y > 0 ? y : R(Inf), x; init = R(Inf))
    vglobal = lowest(v)
    default = isinf(vglobal) ? R(2) : vglobal

    return [(vm = lowest(@view v[o, i, :]); isinf(vm) ? default : vm) for o in axes(v, 1), i in axes(v, 2)]
end

"""
    apply_weights(W, o, X)

Apply the weights `W` (see `mlmm_data`) of the output `o` to the columns of `X`, of size (nf, ni, ncol)

Note: This function is not intended to be used directly
"""
apply_weights(W::AbstractArray{<:Real, 3}, o, X) = X.*transpose(@view W[o, :, :])
function apply_weights(W::AbstractArray{<:Number, 4}, o, X)
    Y = zero(X)
    nf, ni, ncol = size(X)
    @views for c in 1:ncol, i in 1:ni, j in i:ni
        Y[:, j, c] .+= W[o, j, i, :].*X[:, i, c]
    end

    return Y
end

# Transpose of the previous operation: coefficients of the errors of the FRFs from those of the weighted errors
apply_weights_transpose(W::AbstractArray{<:Real, 3}, o, X) = apply_weights(W, o, X)
function apply_weights_transpose(W::AbstractArray{<:Number, 4}, o, X)
    Y = zero(X)
    nf, ni, ncol = size(X)
    @views for c in 1:ncol, i in 1:ni, j in i:ni
        Y[:, i, c] .+= W[o, j, i, :].*X[:, j, c]
    end

    return Y
end

"""
    mlmm_start(prob, p, data)

Initial nonlinear parameters of the MLMM method: poles `p` and participation factors `L` (np x ni), given by the first singular vectors of the residues

The product ψL does not change if ψ is multiplied by a constant and L divided by it. The largest participation factor of each mode, of index `ref`, is thus set to 1 and is not an unknown.

Note: This function is not intended to be used directly
"""
function mlmm_start(prob, p, data)
    res = mode_residues(prob, p)
    data.transposed && (res = permutedims(res, (1, 3, 2)))

    np, _, ni = size(res)
    L = similar(res, np, ni)
    ref = zeros(Int, np)
    for r in 1:np
        l = conj(svd(res[r, :, :]).V[:, 1])
        ref[r] = argmax(abs.(l))
        L[r, :] .= project_factors.(l./l[ref[r]], length(data.factor_dirs) == 1)
    end

    return (; p, L), ref
end

# Real participation factor: magnitude of the complex one, with the sign of its real part
project_factors(l, isreal) = isreal ? oftype(l, copysign(abs(l), real(l))) : l

"""
    mlmm_update(data, θ, ref, δ)

Update the nonlinear parameters. `δ` contains the variations of the real and imaginary parts of each pole, then those of the free participation factors (see `free_factors`).

Note: This function is not intended to be used directly
"""
function mlmm_update(data, θ, ref, δ)
    p, L = copy(θ.p), copy(θ.L)
    np = length(p)
    for r in 1:np
        p[r] += complex(δ[2r-1], δ[2r])
    end
    for (k, (r, j, d)) in enumerate(free_factors(data, ref))
        L[r, j] += δ[2np+k]*d
    end

    return (; p, L)
end

# Free participation factors: mode, input and direction in the complex plane
free_factors(data, ref) = [(r, j, d) for d in data.factor_dirs, j in axes(data.H, 2), r in eachindex(ref) if j != ref[r]]

"""
    mlmm_system(data, θ, ref)

Reduced normal equations of the MLMM method for the nonlinear parameters `θ`

For each group of outputs (see `mlmm_groups`), the mode shape components, or the scaling factors, and the residuals are the solution of a linear least-squares problem. They are eliminated by projecting the equations onto the orthogonal complement of the corresponding columns.

**Outputs** (NamedTuple)
* `M`, `D`: Normal matrix and second member, such that the variation of the parameters is M⁻¹D
* `cost`: Weighted sum of the squared errors
* `ψ`: Mode shapes (np x no)
* `lr`, `ur`: Lower and upper residuals (no x ni)
* `S`: For each output, projected Jacobian matrix (nf x ni x nθ), whose real and imaginary parts correspond to those of the equations

Note: This function is not intended to be used directly
"""
function mlmm_system(data, θ, ref)
    (; H, s, ω0, W, groups, shape_dirs) = data
    (; p, L) = θ
    C = eltype(H)
    T = real(C)
    no, ni, nf = size(H)
    np = length(p)

    g = @. 1/(s - $(transpose(p)))
    gc = @. 1/(s - $(adjoint(p)))
    factors = free_factors(data, ref)

    nθ = 2np + length(factors)
    M = zeros(T, nθ, nθ)
    D = zeros(T, nθ)
    ψ = zeros(C, np, no)
    lr = zeros(T, no, ni)
    ur = zeros(T, no, ni)
    S = Vector{Array{C, 3}}(undef, no)
    cost = zero(T)
    for (; outputs, inputs, idres, nres) in groups
        nk = length(outputs)

        # Weighted equations of the group, whose real and imaginary parts are separated
        function equations(X)
            Y = similar(X)
            for (k, o) in enumerate(outputs)
                Y[:, :, k, :] = apply_weights(W, o, X[:, :, k, :])
            end
            Z = reshape(Y, nf*ni*nk, :)
            return [real(Z); imag(Z)]
        end

        # The mode shape component is ψ = xf, where x is a linear parameter and f = 1, or L if the reciprocity is imposed
        f(r, k) = inputs[k] == 0 ? one(C) : L[r, inputs[k]]

        # Derivatives with respect to the linear parameters
        nψ = length(shape_dirs)*np
        G = zeros(C, nf, ni, nk, nψ + 2nres)
        for k in 1:nk, i in 1:ni
            for (a, d) in enumerate(shape_dirs), r in 1:np
                add_response!(view(G, :, i, k, (a-1)*np + r), d*f(r, k)*L[r, i], view(g, :, r), view(gc, :, r))
            end
            @views @. G[:, i, k, nψ+idres[k, i]] = (ω0/s)^2
            G[:, i, k, nψ+nres+idres[k, i]] .= 1
        end

        # Elimination of the linear parameters. The pivoting accounts for the FRFs that are completely ignored.
        F = qr(equations(G), ColumnNorm())
        y = vec(equations(reshape(permutedims(H[outputs, :, :], (3, 2, 1)), nf, ni, nk, 1)))
        x = F\y
        rk = count(>(size(G, 4)*eps(T)*abs(F.R[1, 1])), abs.(diag(F.R)))
        Q = Matrix(F.Q)[:, 1:rk]
        project(A) = A - Q*(Q'A)

        q = [sum(x[(a-1)*np+r]*d for (a, d) in enumerate(shape_dirs)) for r in 1:np]
        for (k, o) in enumerate(outputs), i in 1:ni
            lr[o, i] = ω0^2*x[nψ+idres[k, i]]
            ur[o, i] = x[nψ+nres+idres[k, i]]
        end
        for (k, o) in enumerate(outputs), r in 1:np
            ψ[r, o] = q[r]*f(r, k)
        end

        # Jacobian matrix with respect to the poles and to the free participation factors
        J = zeros(C, nf, ni, nk, nθ)
        for k in 1:nk, i in 1:ni
            for r in 1:np
                R = q[r]*f(r, k)*L[r, i]
                @views @. J[:, i, k, 2r-1] = R*g[:, r]^2 + conj(R)*gc[:, r]^2
                @views @. J[:, i, k, 2r] = 1im*(R*g[:, r]^2 - conj(R)*gc[:, r]^2)
            end
            for (n, (r, j, d)) in enumerate(factors)
                dR = zero(C)
                j == i && (dR += q[r]*f(r, k)*d)
                j == inputs[k] && (dR += q[r]*d*L[r, i])
                iszero(dR) || add_response!(view(J, :, i, k, 2np + n), dR, view(g, :, r), view(gc, :, r))
            end
        end

        Sg = project(equations(J))
        Eg = project(y)
        mul!(M, Sg', Sg, true, true)
        mul!(D, Sg', Eg, true, true)
        cost += sum(abs2, Eg)

        n = nf*ni*nk
        Sc = reshape(complex.(view(Sg, 1:n, :), view(Sg, n+1:2n, :)), nf, ni, nk, nθ)
        for (k, o) in enumerate(outputs)
            S[o] = Sc[:, :, k, :]
        end
    end

    return (; M, D, cost, ψ, lr, ur, S)
end

# Contribution of a mode of residue R. Since it is linear in (R, R*), it also gives the derivatives from those of the residue.
add_response!(h, R, g, gc) = (@. h += R*g + conj(R)*gc)

"""
    mlmm_residues(data, θ, sys)

Residues (np x nm x ne) and lower and upper residuals (nm x ne) from the parameters of the MLMM method

Note: This function is not intended to be used directly
"""
function mlmm_residues(data, θ, sys)
    np, ni = size(θ.L)
    res = [sys.ψ[r, o]*θ.L[r, i] for r in 1:np, o in axes(sys.ψ, 2), i in 1:ni]
    lr, ur = complex(sys.lr), complex(sys.ur)

    return data.transposed ? (permutedims(res, (1, 3, 2)), permutedims(lr), permutedims(ur)) : (res, lr, ur)
end

"""
    mlmm_covariance(prob, data, sys, corr)

Covariance matrix of the nonlinear parameters of the MLMM method, deduced from the errors of the FRFs

The variation of the parameters is δθ = M⁻¹ Σ Re(S^H W δH), whose covariance is M⁻¹ B M⁻¹. If the errors are independent from one line to another, B = M and the covariance is the inverse of the normal matrix. Otherwise, B depends on the correlation `corr` between the lines due to the windows (see `line_correlation`).

Note: This function is not intended to be used directly
"""
function mlmm_covariance(prob, data, sys, corr)
    (; W, lines, transposed) = data
    no, ni, nf = size(data.H)
    nθ = size(sys.M, 1)

    σ = error_factor(prob)
    σ = selectdim(σ, ndims(σ), lines)
    transposed && (σ = permutedims(σ, (2, 1, 3)))

    B = zero(sys.M)
    for o in 1:no
        b = apply_weights_transpose(W, o, conj(sys.S[o]))

        # Coefficients of the independent errors, the frequency lines being the last dimension
        U = reduce(vcat, reshape(scale_errors(permutedims(b[:, :, k:k], (3, 2, 1)), selectdim(σ, 1, o:o)), 1, ni, nf) for k in 1:nθ)
        Uc = correlate_lines(U, corr)
        B .+= real(reshape(U, nθ, :)*reshape(Uc, nθ, :)')/2
    end

    # Scaling of the parameters, which have different units
    d = sqrt.(diag(sys.M))
    Mi = inv(Symmetric(sys.M./(d.*d')))./(d.*d')

    return Mi*(B + B')/2*Mi
end

function mlmm_variance(prob, data, θ, sys, corr)
    T = eltype(prob.freq)
    isempty(prob.varfrf) && return T[], T[]

    Σ = mlmm_covariance(prob, data, sys, corr)
    varfn = similar(prob.freq, length(θ.p))
    varξn = similar(varfn)
    for (r, p) in enumerate(θ.p)
        # δωn = Re(p* δp)/ωn and δξn = -Re(δp)/ωn - ξn δωn/ωn
        ωn = abs(p)
        ξn = -real(p)/ωn
        Σp = Σ[2r-1:2r, 2r-1:2r]
        dω = [real(p), imag(p)]/ωn
        dξ = [-1/ωn, 0] - ξn*dω/ωn
        varfn[r] = dot(dω, Σp, dω)/4π^2
        varξn[r] = dot(dξ, Σp, dξ)
    end

    return varfn, varξn
end
