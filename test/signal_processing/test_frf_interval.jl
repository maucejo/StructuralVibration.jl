using StructuralVibration, LinearAlgebra, Random, Statistics, Test

Random.seed!(1)

@testset "FRF intervals - Monte Carlo" begin
    # The standard deviation of the empirical probabilities is lower than 5e-4
    n = 10^6
    for dof in (Inf, 38, 8, 2), κ in (0., 0.5, 1.5, 4., 20.)
        # Arbitrary phase and scale. κ = |H|/s, with s² = varH/2
        H = [3e-7κ*cis(2.5)]
        varH = [2*(3e-7)^2]
        samples = vec(frf_samples(H, varH, n; dof))

        for level in (0.5, 0.95)
            (; magnitude, phase) = frf_interval(H, varH; level, dof)
            p = (1 - level)/2
            @test mean(abs.(samples) .< magnitude.lower) ≈ p atol = 2.5e-3
            @test mean(abs.(samples) .> magnitude.upper) ≈ p atol = 2.5e-3

            Δϕ = (phase.upper[1] - phase.lower[1])/2
            @test (phase.upper[1] + phase.lower[1])/2 ≈ angle(H[1])
            @test mean(abs.(angle.(samples.*cis(-angle(H[1])))) .< Δϕ) ≈ level atol = 2.5e-3
        end
    end
end

@testset "FRF intervals - Coverage" begin
    # Static system with noise on the output, such that σ is equal to r|H|. About 2.2e4 estimates are computed, so that
    # the standard deviation of the coverage is about 0.15 %
    bs = 64
    lines = 4:25
    contains(interval, x) = mean(interval.lower .≤ x .≤ interval.upper)

    function simulate_siso(navg, gain, r)
        res = map(1:1000) do _
            x = randn(navg*bs)
            H, _, coh = tfestimate(x, gain*x .+ abs(gain)*r*sqrt(navg)*randn(navg*bs), bs, rect, H1Est(), overlap = 0.)
            H[lines], frf_variance(H, coh, navg)[lines]
        end

        return stack(first.(res)), stack(last.(res))
    end

    for navg in (5, 20)
        H, varH = simulate_siso(navg, -2., 0.1)
        (; magnitude, phase) = frf_interval(H, varH, dof = 2(navg - 1))
        @test contains(magnitude, 2.) ≈ 0.95 atol = 0.01

        # The exact phase is π
        half = (phase.upper .- phase.lower)./2
        @test mean(abs.(angle.(-H)) .≤ half) ≈ 0.95 atol = 0.01

        # The intervals are too narrow if the uncertainty on the variance is neglected
        navg == 5 && @test contains(frf_interval(H, varH).magnitude, 2.) < 0.93
    end

    # MIMO - Correlated inputs
    navg = 6
    G = [2. 1.; 0.5 -1.5]
    res = map(1:1000) do _
        x = randn(2, navg*bs) .+ 0.75randn(1, navg*bs)
        y = G*x .+ 0.2randn(2, navg*bs)
        H, _, coh = tfestimate(x, y, bs, rect, H1Est(MIMO()), overlap = 0.)
        Gxx = csd(x, x, bs, rect, overlap = 0.)[1][:, :, lines]
        H[:, :, lines], frf_variance(H[:, :, lines], coh[:, lines], Gxx, navg)
    end
    H, varH = stack(first.(res)), stack(last.(res))
    @test contains(frf_interval(H, varH, dof = 2(navg - 2)).magnitude, abs.(G)) ≈ 0.95 atol = 0.01
end

@testset "FRF intervals - Limits and invariances" begin
    z = 1.959963984540054

    # Small variance: linearized interval. The relative difference is of the order of σ/|H|
    H = [2.0*cis(0.3)]
    s = 1e-6
    (; magnitude, phase) = frf_interval(H, [2s^2])
    @test magnitude.lower[1] - 2 ≈ -z*s rtol = 1e-5
    @test magnitude.upper[1] - 2 ≈ z*s rtol = 1e-5
    @test phase.upper[1] - 0.3 ≈ z*s/2 rtol = 1e-5

    # Same with an estimated variance: quantile of the Student distribution with 8 degrees of freedom
    @test frf_interval(H, [2s^2], dof = 8).magnitude.upper[1] - 2 ≈ 2.306004135*s rtol = 1e-5

    # Zero signal: Rayleigh distribution and uniform phase
    (; magnitude, phase) = frf_interval([0.0im], [2.])
    @test magnitude.lower[1] ≈ sqrt(-2log(0.975)) rtol = 1e-5
    @test magnitude.upper[1] ≈ sqrt(-2log(0.025)) rtol = 1e-5
    @test phase.upper[1] ≈ 0.95π rtol = 1e-5

    H = randn(ComplexF64, 3, 2, 50)
    varH = abs2.(randn(3, 2, 50))
    ref = frf_interval(H, varH, dof = 10)
    @test size(ref.magnitude.lower) == size(ref.phase.upper) == size(H)
    @test all(0 .< ref.magnitude.lower .< ref.magnitude.upper)
    @test all(ref.phase.lower .< ref.phase.upper)

    # Large number of degrees of freedom
    for (a, b) in zip(frf_interval(H, varH, dof = 1e7).magnitude, frf_interval(H, varH).magnitude)
        @test a ≈ b rtol = 1e-5
    end

    # Scale factor and rotation
    res = frf_interval(1e-9cis(0.1)*H, 1e-18varH, dof = 10)
    @test res.magnitude.lower ≈ 1e-9ref.magnitude.lower
    @test res.magnitude.upper ≈ 1e-9ref.magnitude.upper
    @test res.phase.upper .- res.phase.lower ≈ ref.phase.upper .- ref.phase.lower

    # Zero, infinite and undefined variances
    (; magnitude, phase) = frf_interval(fill(1.0im, 3), [0., Inf, NaN])
    @test magnitude.lower == [1., 0., 0.]
    @test magnitude.upper == [1., Inf, Inf]
    @test phase.lower ≈ [π/2, -π/2, -π/2]
    @test phase.upper ≈ [π/2, 3π/2, 3π/2]

    # Element type
    res = @inferred frf_interval(ComplexF32.(H), Float32.(varH), dof = 10)
    @test eltype(res.magnitude.lower) == eltype(res.phase.upper) == Float32
    @test res.magnitude.upper ≈ ref.magnitude.upper

    @test_throws DimensionMismatch frf_interval(H, varH[:, 1, :])
    @test_throws ArgumentError frf_interval(H, -varH)
    @test_throws ArgumentError frf_interval(H, varH, level = 95)
    @test_throws ArgumentError frf_interval(H, varH, dof = 1)
end

@testset "FRF intervals - Interpolation" begin
    SV = StructuralVibration
    nodes, weights = SV.gausslegendre(1000)
    for dof in (Inf, 38., 7.3, 2.), level in (0.5, 0.95, 0.99)
        table = SV.IntervalTable(level, dof)
        for κ in (0., 0.03, 0.7, 1.9, 2.8, 5.1, 33., 700.)
            δl, δu, Δϕ = SV.reduced_bounds(table, κ, 1.)
            @test κ + δl ≈ SV.magnitude_quantile((1 - level)/2, κ, dof) rtol = 1e-5
            @test κ + δu ≈ SV.magnitude_quantile((1 + level)/2, κ, dof) rtol = 1e-5
            @test Δϕ ≈ SV.phase_halfwidth(level, κ, dof, nodes, weights) rtol = 1e-5
        end
    end
end

@testset "FRF samples" begin
    # Output 1: full covariance. Output 2: singular covariance (errors of the inputs 1 and 2 proportional)
    A = randn(ComplexF64, 3, 3)
    b = [1., 2.0im, 0.]
    covH = zeros(ComplexF64, 2, 3, 3, 1)
    covH[1, :, :, 1] = A*A'
    covH[2, :, :, 1] = b*b'
    H = randn(ComplexF64, 2, 3, 1)
    n = 400_000

    for dof in (Inf, 12, 7.5)
        δH = frf_samples(H, covH, n; dof, rng = Xoshiro(1)) .- H
        factor = isinf(dof) ? 1. : dof/(dof - 2)
        for o in 1:2
            δ = δH[o, :, 1, :]
            C = covH[o, :, :, 1]
            @test norm(δ*δ'/n - factor*C) < 0.02norm(C)
            @test norm(δ*transpose(δ)/n) < 0.02norm(C)     # Circular errors
        end
    end

    # The errors of an output share the same estimate of the noise: the squared magnitudes are correlated, even if the errors
    # are not. For a Student distribution, cov(|e1|², |e2|²) = 2ν²/((ν - 2)²(ν - 4)), divided here by E[|e1|²]E[|e2|²]
    covI = zeros(1, 2, 2, 1)
    covI[1, :, :, 1] = Matrix(1.0I, 2, 2)
    e2 = abs2.(frf_samples(zeros(ComplexF64, 1, 2, 1), covI, n, dof = 20)[1, :, 1, :])
    @test cov(e2[1, :], e2[2, :])/prod(mean(e2, dims = 2)) ≈ 2/16 atol = 0.01
    e2 = abs2.(frf_samples(zeros(ComplexF64, 2), ones(2), n, dof = 20))
    @test cov(e2[1, :], e2[2, :])/prod(mean(e2, dims = 2)) ≈ 0 atol = 0.01

    # Reproducibility, and special cases
    varH = [1. 0. Inf NaN]
    H = ComplexF64[1 2 3 4]
    s = frf_samples(H, varH, 5, rng = Xoshiro(2))
    @test size(s) == (1, 4, 5)
    @test isequal(s, frf_samples(H, varH, 5, rng = Xoshiro(2)))
    @test all(==(2), s[1, 2, :])
    @test all(isnan, s[1, 3:4, :])

    covinf = zeros(ComplexF64, 1, 2, 2, 2)
    covinf[1, 1, 1, 1] = Inf
    covinf[1, 2, 2, 1] = 1.
    covinf[1, :, :, 2] .= NaN
    s = frf_samples(ones(ComplexF64, 1, 2, 2), covinf, 5)
    @test all(isnan, s[1, 1, 1, :])
    @test all(isfinite, s[1, 2, 1, :])
    @test all(isnan, s[1, :, 2, :])

    @test_throws DimensionMismatch frf_samples(H, varH[:, 1:2], 5)
    @test_throws DimensionMismatch frf_samples(ones(ComplexF64, 1, 2, 2), covinf[:, :, :, 1:1], 5)
    @test_throws ArgumentError frf_samples(H, varH, 0)
    @test_throws ArgumentError frf_samples(H, varH, 5, dof = 0)
end
