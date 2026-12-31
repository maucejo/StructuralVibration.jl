using StructuralVibration, LinearAlgebra, Random, Statistics, Test

Random.seed!(1)

# FRFs of a system with 2 modes in the frequency range and one outside
res_poles = modal2poles([20., 42., 80.], [0.02, 0.01, 0.015])
res_freq = 5.:1.:60.
function residues_frf(no, ni)
    ms = 0.5 .+ rand(max(no, ni), 3)
    ms[2, 2] *= -1
    H = frf_reconstruction(mode2residues(ms, res_poles, 1:no, 1:ni)[1], res_poles, res_freq)
    varH = 1e-6*mean(abs2, H)*(0.5 .+ rand(no, ni, length(res_freq)))

    return H .+ sqrt.(varH).*randn(ComplexF64, size(H)), varH
end

# Physical poles among those extracted at a given order
physical_poles(prob, order, alg) = (p = poles_extraction(prob, order, alg); [p[argmin(abs.(p .- p0))] for p0 in res_poles[1:2]])

# Gradients b of the real and imaginary parts of `fun`, such that δ = Re(Σ b δH), obtained by central differences
function residues_fd_gradients(fun, H)
    h = 1e-6*maximum(abs, H)
    values(X) = (v = vec(fun(X)); eltype(v) <: Real ? v : [real(v); imag(v)])
    b = zeros(ComplexF64, length(values(H)), size(H)...)
    for idx in CartesianIndices(H), (dir, c) in ((h, 1.), (1im*h, -1im))
        Hp, Hm = copy(H), copy(H)
        Hp[idx] += dir
        Hm[idx] -= dir
        b[:, idx] .+= c*(values(Hp) - values(Hm))/2h
    end

    return b
end

# Variance obtained from the gradients, for errors correlated between the lines and between the inputs
function residues_fd_variance(fun, prob, window)
    b = residues_fd_gradients(fun, prob.frf)
    σ = StructuralVibration.error_factor(prob)
    corr = StructuralVibration.line_correlation(window, window, 1024)
    v = [StructuralVibration.propagate_variance(1., bi, zero(bi), σ, corr) for bi in eachslice(b, dims = 1)]
    y = fun(prob.frf)

    return reshape(eltype(y) <: Real ? v : v[1:length(y)] + v[length(y)+1:end], size(y))
end

# Covariance between the inputs, whose diagonal is `varH`
function residues_covariance(varH)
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

# The errors of the poles are correlated with those of the residues
@testset "Residues variance - Finite differences" begin
    for (alg, order, no, ni, window, cov) in ((LSCF(), 8, 3, 1, rect, false), (LSCF(), 8, 3, 2, hanning, false),
                                              (pLSCF(), 5, 3, 2, rect, false), (pLSCF(), 5, 2, 3, hanning, true), (LSCF(), 8, 3, 2, rect, true))
        H, varH = residues_frf(no, ni)
        kw = cov ? (; covfrf = residues_covariance(varH)) : (; varfrf = varH)
        prob = EMAProblem(H, res_freq; kw...)
        problem(X) = EMAProblem(X, res_freq; kw...)
        poles = physical_poles(prob, order, alg)
        dpi = [2, 1]

        for args in ((order, alg), ())
            current_poles(X) = isempty(args) ? poles : physical_poles(problem(X), order, alg)
            residues(X) = mode_residues(problem(X), current_poles(X))

            res, varres = residues_variance(prob, poles, args...; window_input = window)
            @test res == mode_residues(prob, poles)
            @test varres ≈ residues_fd_variance(residues, prob, window) rtol = 1e-4

            for modetype in (ComplexModes(), RealModes()), real_normalized in (false, true)
                shapes(X) = (Ψ = modeshape_extraction(residues(X), current_poles(X), alg; dpi, modetype)[1]; real_normalized ? real_normalization(Ψ) : Ψ)
                ms, varms = modeshapes_variance(prob, poles, args...; dpi, modetype, real_normalized, window_input = window)
                @test ms ≈ shapes(H)
                @test varms ≈ residues_fd_variance(shapes, prob, window) rtol = 1e-4
            end
        end
    end
end

@testset "Residues variance - Properties" begin
    H, varH = residues_frf(3, 2)
    prob = EMAProblem(H, res_freq, varfrf = varH)
    poles = physical_poles(prob, 8, LSCF())
    methods = ((poles,), (poles, 8, LSCF()))
    ω = reshape(2π*res_freq, 1, 1, :)

    for args in methods
        varres = residues_variance(prob, args...)[2]
        varms = modeshapes_variance(prob, args..., modetype = RealModes(), real_normalized = true)[2]
        @test all(>(0), varres) && all(>(0), varms)

        # Unit of the FRFs, type of FRF and level of the errors
        for (probi, factor) in ((EMAProblem(1e6H, res_freq, varfrf = 1e12varH), 1e12), (EMAProblem(H, res_freq, varfrf = 4varH), 4),
                                (EMAProblem(-ω.^2 .*H, res_freq, quantity = Acceleration(), varfrf = ω.^4 .*varH), 1))
            @test residues_variance(probi, args...)[2] ≈ factor*varres rtol = 1e-4
        end

        # Diagonal covariance: same result as with the variance
        covH = [i == j ? complex(varH[o, i, f]) : 0im for o in 1:3, i in 1:2, j in 1:2, f in eachindex(res_freq)]
        probc = EMAProblem(H, res_freq, covfrf = covH)
        @test residues_variance(probc, args...)[2] ≈ varres
        @test modeshapes_variance(probc, args..., modetype = RealModes(), real_normalized = true)[2] ≈ varms

        # A FRF of infinite variance at a line, where it is not taken into account by the least-squares fit of the residues
        varo = copy(varH)
        varo[:, :, 30] .= Inf
        length(args) == 1 && @test all(isfinite, residues_variance(EMAProblem(H, res_freq, varfrf = varo), args...)[2])
    end

    # The invalid poles are ignored, as by `mode_residues`
    invalid = [poles[1], NaN + NaN*im, poles[2]]
    @test residues_variance(prob, invalid)[2] == residues_variance(prob, poles)[2]
    @test residues_variance(prob, invalid, 8)[2] == residues_variance(prob, poles, 8)[2]

    @test_throws ArgumentError residues_variance(EMAProblem(H, res_freq), poles)
    @test_throws ArgumentError residues_variance(EMAProblem(H, res_freq), poles, 8)
    @test_throws ArgumentError residues_variance(prob, poles, 8, LSCE())
    @test_throws ArgumentError residues_variance(prob, 1.1poles, 8)
    @test_throws ArgumentError modeshapes_variance(prob, poles, modetype = OMAModes())
end

@testset "Residues variance - Monte Carlo" begin
    ms = [1. 0.8; 0.7 -1.; -0.4 0.6]
    freq = 5.:0.25:40.
    H = solve(ModalFRFProblem(2π*[15., 28.], [0.03, 0.02], freq, ms, ms[1:2, :])).u
    varH = fill((5e-3*maximum(abs, H))^2, size(H))
    exact = modal2poles([15., 28.], [0.03, 0.02])
    variance(X) = (v = stack(X); dropdims(sum(abs2, v .- mean(v, dims = ndims(v)), dims = ndims(v)), dims = ndims(v))/(length(X) - 1))

    for (order, alg) in ((4, LSCF()), (2, pLSCF()))
        tests = map(1:1000) do _
            prob = EMAProblem(H .+ sqrt.(varH).*randn(ComplexF64, size(H)), freq, varfrf = varH)
            p = poles_extraction(prob, order, alg)
            poles = [p[argmin(abs.(p .- p0))] for p0 in exact]
            args = (prob, poles, order, alg)
            kw = (modetype = RealModes(), real_normalized = true, window_input = rect)
            (residues_variance(args...; window_input = rect), modeshapes_variance(args...; kw...), residues_variance(prob, poles, window_input = rect))
        end

        # Standard deviation of the empirical variance: sqrt(2/1000) = 4.5 %
        for i in 1:2
            ratio = mean(last.(getindex.(tests, i)))./variance(first.(getindex.(tests, i)))
            @test all(0.8 .< ratio .< 1.25)
        end

        # The errors of the poles cannot be neglected
        ratio = mean(last.(getindex.(tests, 3)))./variance(first.(getindex.(tests, 3)))
        @test minimum(ratio) < 0.5
    end
end
