using StructuralVibration, FFTW, LinearAlgebra, Random, Statistics, Test

Random.seed!(1)

# Exact FRFs of 3 modes, with real residuals
mlmm_freq = 5.:0.5:60.
mlmm_poles = modal2poles([20., 42., 47.], [0.02, 0.01, 0.015])
mlmm_start_poles = modal2poles([20., 42., 47.].*[1.01, 0.99, 1.01], [0.02, 0.01, 0.015].*[1.2, 0.8, 1.2])
function mlmm_frf(no, ni; idx = 1:3, freq = mlmm_freq)
    ms = randn(max(no, ni), 3)
    res = mode2residues(complex.(ms), mlmm_poles, 1:no, 1:ni)[1][idx, :, :]
    lr = complex(0.1*mean(abs, res)*2π*20*randn(no, ni))
    ur = complex(0.1*mean(abs, res)/(2π*20)*randn(no, ni))

    return frf_reconstruction(res, mlmm_poles[idx], freq; lr, ur), res, lr, ur
end

mlmm_noise(varH) = sqrt.(varH).*randn(ComplexF64, size(varH))

# Covariance between the inputs, whose diagonal is `varH`
function mlmm_random_covariance(varH)
    no, ni, nf = size(varH)
    C = zeros(ComplexF64, no, ni, ni, nf)
    for f in 1:nf, o in 1:no
        X = randn(ComplexF64, ni, ni) + 2ones(ni, ni)
        R = X*X'
        s = sqrt.(varH[o, :, f]./real(diag(R)))
        C[o, :, :, f] .= s.*R.*s'
    end

    return C
end

diagonal_covariance(varH) = [i == j ? complex(varH[o, i, f]) : 0im for o in axes(varH, 1), i in axes(varH, 2), j in axes(varH, 2), f in axes(varH, 3)]

@testset "MLMM - Exact FRFs" begin
    for (no, ni, idx) in ((3, 2, 1:3), (2, 3, 1:3), (3, 1, 1:3), (1, 3, 1:3), (1, 1, 1:1))
        H, res, lr, ur = mlmm_frf(no, ni; idx)
        varH = 1e-8*mean(abs2, H)*(0.5 .+ rand(size(H)...))
        for kw in ((;), (; varfrf = varH), (; covfrf = mlmm_random_covariance(varH)))
            prob = EMAProblem(H, mlmm_freq; kw...)
            mlmm = @inferred solve(prob, mlmm_start_poles[idx], MLMM())
            @test mlmm.converged
            @test mlmm.cost < 1e-15*mlmm.cost0
            @test mlmm.sol.poles ≈ mlmm_poles[idx] rtol = 1e-9
            @test mlmm.sol.res ≈ res rtol = 1e-8
            @test mlmm.sol.lr ≈ lr rtol = 1e-6
            @test mlmm.sol.ur ≈ ur rtol = 1e-6
            @test length(mlmm.varfn) == length(mlmm.varξn) == (isempty(kw) ? 0 : length(idx))

            (; sol) = mlmm
            @test frf_reconstruction(sol.res, sol.poles, mlmm_freq; sol.lr, sol.ur) ≈ H rtol = 1e-8
        end
    end
end

# Complete least-squares problem, without elimination of the linear parameters. Its Jacobian is computed by central differences.
function complete_system(H, freq, θ, ref, x, ω0, W)
    np, ni = size(θ.L)
    no = size(H, 1)
    free = [(r, i) for r in 1:np for i in 1:ni if i != ref[r]]
    c = [reinterpret(Float64, θ.p); reduce(vcat, [[real(θ.L[r, i]), imag(θ.L[r, i])] for (r, i) in free]; init = Float64[]); vec(x)]

    function weighted_errors(c)
        p = complex.(c[1:2:2np], c[2:2:2np])
        L = copy(θ.L)
        for (k, (r, i)) in enumerate(free)
            L[r, i] = complex(c[2np+2k-1], c[2np+2k])
        end
        y = reshape(c[2np*ni+1:end], :, no)
        res = [complex(y[r, o], y[np+r, o])*L[r, i] for r in 1:np, o in 1:no, i in 1:ni]
        lr = [complex(ω0^2*y[2np+i, o]) for o in 1:no, i in 1:ni]
        ur = [complex(y[2np+ni+i, o]) for o in 1:no, i in 1:ni]
        E = H - frf_reconstruction(res, p, freq; lr, ur)
        e = vec(stack(W[o, :, :, f]*E[o, :, f] for o in 1:no, f in eachindex(freq)))

        return [real(e); imag(e)]
    end

    scales = [repeat(abs.(θ.p), inner = 2); ones(2length(free)); vec(repeat(maximum(abs, x, dims = 2), 1, no))]
    J = stack(eachindex(c)) do k
        h = 1e-6*scales[k]
        cp, cm = copy(c), copy(c)
        cp[k] += h
        cm[k] -= h
        -(weighted_errors(cp) - weighted_errors(cm))/2h
    end

    return J, weighted_errors(c)
end

@testset "MLMM - Reduced and complete systems" begin
    SV = StructuralVibration
    for (no, ni, cov) in ((3, 2, false), (3, 2, true), (2, 1, false))
        H = mlmm_frf(no, ni)[1]
        varH = 1e-4*mean(abs2, H)*(0.5 .+ rand(size(H)...))
        H += mlmm_noise(varH)
        C = cov ? mlmm_random_covariance(varH) : diagonal_covariance(varH)
        prob = cov ? EMAProblem(H, mlmm_freq, covfrf = C) : EMAProblem(H, mlmm_freq, varfrf = varH)

        # The residuals of the linear problem are not zero
        data = SV.mlmm_data(prob)
        θ, ref = SV.mlmm_start(prob, mlmm_start_poles, data)
        sys = SV.mlmm_system(data, θ, ref)

        # Independent calculation of the weights
        W = zeros(ComplexF64, no, ni, ni, length(mlmm_freq))
        for f in eachindex(mlmm_freq), o in 1:no
            W[o, :, :, f] = sqrt(2)*inv(cholesky(Hermitian(C[o, :, :, f])).L)
        end
        x = [real(sys.ψ); imag(sys.ψ); sys.lr'/data.ω0^2; sys.ur']
        J, e = complete_system(H, mlmm_freq, θ, ref, x, data.ω0, W)
        n = size(sys.M, 1)
        s = vec(sqrt.(sum(abs2, J, dims = 1)))

        @test sys.cost ≈ sum(abs2, e)
        @test norm((J./s')[:, n+1:end]'*e) < 1e-6*norm(e)
        @test sys.M\sys.D ≈ (((J./s')\e)./s)[1:n] rtol = 1e-5
        @test inv(sys.M) ≈ (inv((J./s')'*(J./s'))./(s.*s'))[1:n, 1:n] rtol = 1e-5

        # Gradient of the cost, without assumption on the linear parameters
        for k in 1:n
            δ = zeros(n)
            δ[k] = 1e-5/sqrt(sys.M[k, k])*sqrt(sys.cost)
            cost(d) = SV.mlmm_system(data, SV.mlmm_update(data, θ, ref, d), ref).cost
            @test (cost(δ) - cost(-δ))/2δ[k] ≈ -2sys.D[k] atol = 1e-5*sqrt(sys.M[k, k]*sys.cost)
        end

        # Independent lines: the covariance is the inverse of the normal matrix
        @test SV.mlmm_covariance(prob, data, sys, [1. + 0im]) ≈ inv(sys.M) rtol = 1e-6

        # The choice of the participation factor equal to 1 has no influence on the poles
        if ni > 1
            ref2 = 3 .- ref
            θ2 = (; θ.p, L = stack([θ.L[r, :]./θ.L[r, ref2[r]] for r in 1:3], dims = 1))
            sys2 = SV.mlmm_system(data, θ2, ref2)
            corr = SV.line_correlation(hanning, hanning, 1024)
            Σ(s) = SV.mlmm_covariance(prob, data, s, corr)[1:6, 1:6]
            @test sys2.cost ≈ sys.cost
            @test (sys2.M\sys2.D)[1:6] ≈ (sys.M\sys.D)[1:6] rtol = 1e-6
            @test Σ(sys2) ≈ Σ(sys) rtol = 1e-6
        end
    end
end

# Sensitivity of the solution to the errors of the FRFs. The linearization is exact if the FRFs fit the model.
@testset "MLMM - Variance by finite differences" begin
    SV = StructuralVibration
    freq = 10.:1.:58.
    for (no, ni, window, cov) in ((2, 2, hanning, true), (1, 2, hanning, false), (2, 1, rect, false))
        H = mlmm_frf(no, ni; freq)[1]
        varH = 1e-4*mean(abs2, H)*(0.5 .+ rand(size(H)...))
        kw = cov ? (; covfrf = mlmm_random_covariance(varH)) : (; varfrf = varH)
        prob = EMAProblem(H, freq; kw...)
        modal(X) = reduce(vcat, poles2modal(solve(EMAProblem(X, freq; kw...), mlmm_poles, MLMM(tol = 1e-14)).sol.poles))

        h = 1e-4*maximum(abs, H)
        b = zeros(ComplexF64, 6, size(H)...)
        for idx in CartesianIndices(H), (dir, c) in ((h, 1.), (1im*h, -1im))
            Hp, Hm = copy(H), copy(H)
            Hp[idx] += dir
            Hm[idx] -= dir
            b[:, idx] .+= c*(modal(Hp) - modal(Hm))/2h
        end
        σ = SV.error_factor(prob)
        corr = SV.line_correlation(window, window, 1024)
        ref = [SV.propagate_variance(1., bi, zero(bi), σ, corr) for bi in eachslice(b, dims = 1)]

        mlmm = solve(prob, mlmm_poles, MLMM(), window_input = window)
        @test mlmm.varfn ≈ ref[1:3] rtol = 1e-3
        @test mlmm.varξn ≈ ref[4:6] rtol = 1e-3
    end
end

@testset "MLMM - Properties" begin
    H = mlmm_frf(3, 2)[1]
    varH = 1e-4*mean(abs2, H)*(0.5 .+ rand(size(H)...))
    H += mlmm_noise(varH)
    ω = reshape(2π*mlmm_freq, 1, 1, :)
    run(prob; kw...) = solve(prob, mlmm_start_poles, MLMM(); kw...)
    ref = run(EMAProblem(H, mlmm_freq, varfrf = varH))
    same(a, b) = isapprox(a.sol.poles, b.sol.poles, rtol = 1e-7) && isapprox(a.varfn, b.varfn, rtol = 1e-4) && isapprox(a.varξn, b.varξn, rtol = 1e-4) && isapprox(a.cost, b.cost, rtol = 1e-7)
    @test ref.converged && ref.cost < ref.cost0

    # Unit of the FRFs, type of FRF, order of the outputs, reciprocity and diagonal covariance
    @test same(run(EMAProblem(1e6H, mlmm_freq, varfrf = 1e12varH)), ref)
    @test same(run(EMAProblem(1e-9H, mlmm_freq, varfrf = 1e-18varH)), ref)
    @test same(run(EMAProblem(-ω.^2 .*H, mlmm_freq, quantity = Acceleration(), varfrf = ω.^4 .*varH)), ref)
    @test same(run(EMAProblem(H[[3, 1, 2], :, :], mlmm_freq, varfrf = varH[[3, 1, 2], :, :])), ref)
    @test same(run(EMAProblem(permutedims(H, (2, 1, 3)), mlmm_freq, varfrf = permutedims(varH, (2, 1, 3)))), ref)
    @test same(run(EMAProblem(H, mlmm_freq, covfrf = diagonal_covariance(varH))), ref)

    # The level of the errors changes the variances, but not the poles
    sol4 = run(EMAProblem(H, mlmm_freq, varfrf = 4varH))
    @test sol4.sol.poles ≈ ref.sol.poles rtol = 1e-7
    @test sol4.varfn ≈ 4ref.varfn rtol = 1e-4
    @test sol4.cost ≈ ref.cost/4 rtol = 1e-7

    # A line of infinite variance has no influence, whatever its value
    varo = copy(varH)
    varo[:, :, 30] .= Inf
    Ho = copy(H)
    Ho[:, :, 30] .*= 10
    for (v1, v2) in (((; varfrf = varo), (; varfrf = varo)), ((; covfrf = diagonal_covariance(varo)), (; varfrf = varo)))
        a = run(EMAProblem(Ho, mlmm_freq; v1...))
        b = run(EMAProblem(H, mlmm_freq; v2...))
        @test a.converged && all(isfinite, a.varfn)
        @test a.varξn ≈ b.varξn rtol = 1e-4
    end

    # Structure returned by poles_selection, invalid poles and errors
    prob = EMAProblem(H, mlmm_freq, varfrf = varH)
    sel = poles_selection(stabilization(prob, 20, LSCF()))
    @test solve(prob, sel, MLMM()).sol.poles == solve(prob, sel.poles, MLMM()).sol.poles
    @test same(solve(prob, [mlmm_start_poles[1], NaN + NaN*im, mlmm_start_poles[2:3]...], MLMM()), ref)
    @test_throws ArgumentError solve(prob, ComplexF64[], MLMM())
    @test_throws ArgumentError solve(prob, conj(mlmm_start_poles), MLMM())
    @test_throws ArgumentError solve(prob, -conj(mlmm_start_poles), MLMM())
    @test_throws ArgumentError solve(EMAProblem(H[:, :, 1:2], mlmm_freq[1:2]), mlmm_start_poles, MLMM())
    @test_throws ArgumentError MLMM(maxiter = 0)
    @test_throws ArgumentError MLMM(tol = 0.)

    mlmm = @test_logs (:warn,) solve(prob, mlmm_start_poles, MLMM(maxiter = 1))
    @test !mlmm.converged && mlmm.niter == 1
end

# FRFs estimated from windowed signals. The errors are correlated between the lines (window) and between the inputs.
@testset "MLMM - Monte Carlo" begin
    fs, bs, navg = 128., 512, 30
    freq = rfftfreq(bs, fs)
    band = findall(10 .≤ freq .≤ 58)
    H = mlmm_frf(3, 2; freq = freq[band])[1]
    w = hanning(bs)
    noise = 0.02*maximum(abs, H)
    spectra(n) = rfft(w.*randn(bs, n, navg), 1)[band, :, :]
    A = [1. 0.; 0.8 0.6]
    estimate() = begin
        X, V = spectra(2), noise*spectra(3)
        δH = zeros(ComplexF64, 3, 2, length(band))
        C = zeros(ComplexF64, 3, 2, 2, length(band))
        for f in eachindex(band)
            Xf = A*X[f, :, :]
            G = inv(Hermitian(Xf*Xf'))
            δH[:, :, f] = V[f, :, :]*Xf'*G
            for o in 1:3
                C[o, :, :, f] = noise^2*sum(abs2, w)*transpose(G)
            end
        end
        H + δH, C
    end

    ndraw = 400
    draws = map(1:ndraw) do _
        X, C = estimate()
        solve(EMAProblem(X, freq[band], covfrf = C), mlmm_start_poles, MLMM(), bs = bs)
    end
    @test all(d -> d.converged, draws)

    modal = stack([reduce(vcat, poles2modal(d.sol.poles)) for d in draws])
    predicted = mean([d.varfn; d.varξn] for d in draws)
    @test all(0.75 .< vec(var(modal, dims = 2))./predicted .< 1.33)    # Standard deviation: sqrt(2/400) = 7 %

    # Bias lower than 4 standard deviations of the mean
    exact = reduce(vcat, poles2modal(mlmm_poles))
    @test all(abs.(vec(mean(modal, dims = 2)) - exact) .< 4sqrt.(predicted/ndraw))

    # The cost of an exact model is close to its expected value
    @test mean(d.cost for d in draws) ≈ 2*6*length(band) - (2*3*2 + 3*(2*3 + 2*2)) rtol = 0.02

    # The errors of the initial poles are reduced
    errors = map(1:50) do _
        X, C = estimate()
        prob = EMAProblem(X, freq[band], covfrf = C)
        p = poles_extraction(prob, 20, LSCF())
        p0 = [p[argmin(abs.(p .- pe))] for pe in mlmm_poles]
        [reduce(vcat, poles2modal(poles)) - exact for poles in (p0, solve(prob, p0, MLMM()).sol.poles)]
    end
    rms(k) = vec(sqrt.(mean(abs2, stack(getindex.(errors, k)), dims = 2)))
    @test all(rms(2) .< rms(1))
end

# FRFs of a structure satisfying the constraints: 4 outputs, 3 inputs, the outputs 3 and 1 being the driving points of the inputs 1 and 2
mlmm_dps = [(3, 1), (1, 2)]
function constrained_frf(modetype; freq = mlmm_freq)
    ϕo = modetype isa RealModes ? complex.(0.5 .+ rand(4, 3)) : 0.5 .+ rand(4, 3) + 0.3im*randn(4, 3)
    ϕi = [ϕo[3, :] ϕo[1, :] 0.5 .+ rand(3)]
    res = [ϕo[o, r]*ϕi[r, i]/(2im*imag(mlmm_poles[r])) for r in 1:3, o in 1:4, i in 1:3]
    residual(a) = (X = a*randn(4, 3); X[1, 1] = X[3, 2]; complex(X))
    lr, ur = residual(10.), residual(1e-4)

    return frf_reconstruction(res, mlmm_poles, freq; lr, ur), res, lr, ur
end

mlmm_constraints = [(; modetype, reciprocity) for modetype in (ComplexModes(), RealModes()), reciprocity in (false, true)]

@testset "MLMM - Constraints" begin
    SV = StructuralVibration
    for kw in mlmm_constraints
        H, res, lr, ur = constrained_frf(kw.modetype)
        varH = 1e-4*mean(abs2, H)*(0.5 .+ rand(size(H)...))
        alg = MLMM(; kw...)

        # Exact FRFs
        for prob in (EMAProblem(H, mlmm_freq), EMAProblem(H, mlmm_freq, varfrf = varH), EMAProblem(H, mlmm_freq, covfrf = mlmm_random_covariance(varH)))
            mlmm = @inferred solve(prob, mlmm_start_poles, alg, dpi = [3, 1], driving_points = mlmm_dps)
            @test mlmm.converged && mlmm.kept == 1:3
            @test mlmm.sol.poles ≈ mlmm_poles rtol = 1e-9
            @test mlmm.sol.res ≈ res rtol = 1e-7
            @test mlmm.sol.lr ≈ lr rtol = 1e-6
            @test mlmm.sol.ur ≈ ur rtol = 1e-6
        end

        # Same result if the inputs and the outputs are exchanged
        probt = EMAProblem(permutedims(H, (2, 1, 3)), mlmm_freq, varfrf = permutedims(varH, (2, 1, 3)))
        @test solve(probt, mlmm_start_poles, alg, driving_points = reverse.(mlmm_dps)).sol.res ≈ permutedims(res, (1, 3, 2)) rtol = 1e-7

        # Noisy FRFs: the constraints are exactly satisfied, and increase the cost
        prob = EMAProblem(H + mlmm_noise(varH), mlmm_freq, varfrf = varH)
        mlmm = solve(prob, mlmm_start_poles, alg, driving_points = mlmm_dps, window_input = rect)
        free = solve(prob, mlmm_start_poles, MLMM(), window_input = rect)
        (; sol) = mlmm
        if kw.reciprocity
            @test sol.res[:, 1, 1] ≈ sol.res[:, 3, 2] rtol = 1e-12
            @test sol.lr[1, 1] == sol.lr[3, 2] && sol.ur[1, 1] == sol.ur[3, 2]
        end
        kw.modetype isa RealModes && @test norm(real(sol.res)) < 1e-12*norm(sol.res)
        @test mlmm.cost ≥ free.cost*(1 - 1e-9)
        @test all(mlmm.varξn .≤ free.varξn*1.05)

        # Gradient of the cost
        data = SV.mlmm_data(prob, alg, mlmm_dps)
        θ, ref = SV.mlmm_start(prob, mlmm_start_poles, data)
        sys = SV.mlmm_system(data, θ, ref)
        for k in axes(sys.M, 1)
            δ = zeros(size(sys.M, 1))
            δ[k] = 1e-5*sqrt(sys.cost/sys.M[k, k])
            cost(d) = SV.mlmm_system(data, SV.mlmm_update(data, θ, ref, d), ref).cost
            @test (cost(δ) - cost(-δ))/2δ[k] ≈ -2sys.D[k] atol = 1e-5*sqrt(sys.M[k, k]*sys.cost)
        end
    end

    # The mode shapes are real, even if a sensor has the wrong sign
    H = constrained_frf(RealModes())[1]
    ms(X) = solve(EMAProblem(X, mlmm_freq), mlmm_start_poles, MLMM(modetype = RealModes()), dpi = [3, 1]).sol.ms
    @test abs.(ms(-H)) ≈ abs.(ms(H)) rtol = 1e-7

    prob = EMAProblem(H, mlmm_freq)
    @test_throws ArgumentError MLMM(modetype = OMAModes())
    @test_throws ArgumentError solve(prob, mlmm_start_poles, MLMM(reciprocity = true))
    @test_throws ArgumentError solve(prob, mlmm_start_poles, MLMM(), driving_points = [(5, 1)])
    @test_throws ArgumentError solve(prob, mlmm_start_poles, MLMM(), driving_points = [(1, 1), (1, 2)])
end

# The linearization is exact if the FRFs satisfy the constraints
@testset "MLMM - Variance with constraints" begin
    SV = StructuralVibration
    freq = 10.:2.:58.
    for kw in mlmm_constraints[2:4]
        H = constrained_frf(kw.modetype; freq)[1]
        varH = 1e-4*mean(abs2, H)*(0.5 .+ rand(size(H)...))
        errors = (; covfrf = mlmm_random_covariance(varH))
        run(X, tol) = solve(EMAProblem(X, freq; errors...), mlmm_poles, MLMM(; tol, kw...), driving_points = mlmm_dps)

        h = 1e-4*maximum(abs, H)
        b = zeros(ComplexF64, 6, size(H)...)
        for idx in CartesianIndices(H), (dir, c) in ((h, 1.), (1im*h, -1im))
            Hp, Hm = copy(H), copy(H)
            Hp[idx] += dir
            Hm[idx] -= dir
            modal(X) = reduce(vcat, poles2modal(run(X, 1e-14).sol.poles))
            b[:, idx] .+= c*(modal(Hp) - modal(Hm))/2h
        end
        σ = SV.error_factor(EMAProblem(H, freq; errors...))
        corr = SV.line_correlation(hanning, hanning, 1024)
        ref = [SV.propagate_variance(1., bi, zero(bi), σ, corr) for bi in eachslice(b, dims = 1)]

        mlmm = run(H, 1e-10)
        @test mlmm.varfn ≈ ref[1:3] rtol = 1e-3
        @test mlmm.varξn ≈ ref[4:6] rtol = 1e-3
    end
end

# Simulation example of El-Kafafy et al. (2019): 5-dof system, excited at the dofs 1 and 3, with a noise level of 5 %
@testset "MLMM - Rejection of modes" begin
    SV = StructuralVibration
    K = Matrix(SymTridiagonal([1.; fill(2., 4)], fill(-1., 4)))
    C = 0.01K
    freq = collect(range(0., 0.5, length = 401))[2:end]
    frf(M) = stack(inv(K - (2π*f)^2*M + 2im*π*f*C)[:, [1, 3]] for f in freq)
    function chain_poles(M)
        p = eigvals([zeros(5, 5) I(5); -M\K -M\C])
        return sort(p[imag.(p) .> 0], by = imag)
    end
    M = Matrix(1.0I(5))
    H = frf(M)
    poles = chain_poles(M)
    dps = [(1, 1), (3, 2)]
    alg = MLMM(reject = true)

    # Sensitivity: comparison with the poles of the system with an additional mass
    data = SV.mlmm_data(EMAProblem(H, freq), alg, dps)
    θ, ref = SV.mlmm_start(EMAProblem(H, freq), poles, data)
    sensitivity = SV.mlmm_sensitivity(data, θ, SV.mlmm_system(data, θ, ref))
    for (k, m) in enumerate((1, 3))
        h = 1e-5
        ΔM = zeros(5, 5)
        ΔM[m, m] = h
        @test sensitivity[:, k] ≈ imag(chain_poles(M + ΔM) - chain_poles(M - ΔM))/2h rtol = 1e-6
        @test all(<(0), sensitivity[:, k])
    end

    # 4 spurious poles are added between the physical ones
    varH = (0.05*abs.(H)).^2
    initial = [poles; (poles[1:4] + poles[2:5])/2]
    draws = map(1:100) do _
        prob = EMAProblem(H + mlmm_noise(varH), freq, varfrf = varH)
        # The convergence can be slow if a spurious mode remains
        Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            [solve(prob, p, alg; driving_points = dps, window_input = rect) for p in (poles, initial)]
        end
    end
    @test all(d -> d[1].kept == 1:5 && issubset(1:5, d[2].kept), draws)

    # All the spurious modes are rejected in 88 % of the tests of the article. Standard deviation for 100 tests: 3 %
    clean = filter(d -> d[2].kept == 1:5, draws)
    @test length(clean) ≥ 75
    @test all(d -> d[2].converged && isapprox(d[2].sol.poles, d[1].sol.poles, rtol = 1e-6), clean)
    @test all(d -> length(d[2].varfn) == length(d[2].kept) == size(d[2].sol.ms, 2), draws)

    # The other modes are kept if the rejection is not requested, and rejected if the sign of the sensors is wrong
    prob = EMAProblem(H, freq)
    @test solve(prob, [NaN + NaN*im; poles], alg, driving_points = dps).kept == 2:6
    @test_throws ArgumentError solve(EMAProblem(-H, freq), poles, alg, driving_points = dps)
end

# First example of El-Kafafy et al. (2013): 2 modes, 2 outputs, 1 input
@testset "MLMM - Published standard deviations" begin
    poles = [-0.6283 + 6.2832im, -0.6283 + 12.5664im]
    res = reshape([1.0im 1.0im; 1.0im -1.0im], 2, 2, 1)
    freq = range(0.3, 3., length = 100)
    H = frf_reconstruction(res, poles, freq)
    mlmm = solve(EMAProblem(H, freq, varfrf = fill(7.2e-3, size(H))), poles, MLMM(), window_input = rect)

    # Values read on the figure 5 of the article
    @test sqrt.(mlmm.varfn) ≈ [1.8e-3, 1.7e-3] rtol = 0.06
    @test sqrt.(mlmm.varξn) ≈ [1.7e-3, 0.86e-3] rtol = 0.06
end
