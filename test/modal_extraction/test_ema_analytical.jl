using StructuralVibration, LinearAlgebra, Random, Statistics, Test

# Simply supported beam: the natural frequencies, damping ratios and mode shapes are known
@testset "EMA - Analytical beam" begin
    L, b, h = 1., 0.03, 0.01
    beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
    x = 0:0.05:L
    ξ = 0.01
    freq = 1.:0.1:500.

    # The modes above 500 Hz are kept in the FRFs, as in a real test
    ωn, kn = modefreq(beam, 1000.)
    Φ = modeshape(beam, kn, x)
    H = solve(ModalFRFProblem(ωn, ξ, freq, Φ[2:2, :], Φ)).u
    prob = EMAProblem(H, freq)

    nm = 4  # Number of modes below 500 Hz
    fn = ωn[1:nm]/2π
    Φref = Φ[:, 1:nm]
    dpi = [1, 2]

    # The accuracy of the Sdof methods is limited by the frequency resolution (5 lines in the
    # half-power bandwidth of the first mode), in particular for the half-bandwidth method
    @testset "Sdof - $(nameof(typeof(alg)))" for (alg, tol_fn, tol_ξ, tol_ms) in (
            (PeakPicking(), 5e-3, 0.2, 0.1), (CircleFit(), 1e-3, 0.05, 0.03), (LSFit(), 1e-3, 0.05, 0.03))

        poles = poles_extraction(prob, alg)
        @test length(poles) == nm
        f, ξe = poles2modal(poles)
        @test maximum(abs, f./fn .- 1) < tol_fn
        @test maximum(abs, ξe/ξ .- 1) < tol_ξ

        # Mass-normalized mode shapes, including their sign (positive at the driving point)
        ms = modeshape_extraction(prob, poles, alg, dpi = dpi)
        @test all(i -> norm(ms[:, i] - Φref[:, i]) < tol_ms*norm(Φref[:, i]), 1:nm)

        # Roving accelerometer test instead of a roving hammer test
        probt = EMAProblem(permutedims(H, (2, 1, 3)), freq)
        @test modeshape_extraction(probt, poles, alg, dpi = [2, 1]) ≈ ms
    end

    @testset "Mdof - $(nameof(typeof(alg)))" for alg in (LSCE(), LSCF(), pLSCF())
        sol = solve(prob, 20, alg, dpi = dpi)
        @test length(sol.poles) == nm
        f, ξe = poles2modal(sol.poles)
        @test maximum(abs, f./fn .- 1) < 1e-4
        @test maximum(abs, ξe/ξ .- 1) < 1e-3

        # Mass-normalized mode shapes, up to the sign
        @test all(diag(mac(sol.ms, Φref)) .> 0.9999)
        @test maximum(abs, abs.(sol.ms) - abs.(Φref)) < 0.02*maximum(abs, Φref)

        # Contribution of the modes out of the band represented by the residuals
        Hr = frf_reconstruction(sol.res, sol.poles, freq, lr = sol.lr, ur = sol.ur)
        @test norm(Hr - H) < 1e-2*norm(H)
    end

    @testset "Invariances - $(nameof(typeof(alg)))" for alg in (LSCE(), LSCF(), pLSCF())
        # Unit of the FRFs
        ref = poles_extraction(prob, 20, alg)
        @test poles_extraction(EMAProblem(1e6*H, freq), 20, alg) ≈ ref rtol = 1e-6

        # Type of FRF: mobility and accelerance are converted into admittance
        ω = reshape(2π*freq, 1, 1, :)
        @test poles_extraction(EMAProblem(1im*ω.*H, freq, quantity = Velocity()), 20, alg) ≈ ref rtol = 1e-6
        @test poles_extraction(EMAProblem(-ω.^2 .*H, freq, quantity = Acceleration()), 20, alg) ≈ ref rtol = 1e-6
    end

    # Frequency band that does not start at 0 Hz: the poles are shifted by the offset
    @testset "Frequency offset - $(nameof(typeof(alg)))" for alg in (LSCF(), pLSCF())
        f, ξe = poles2modal(poles_extraction(EMAProblem(H, freq, frange = [50., 450.]), 20, alg))
        @test length(f) == 3
        @test f ≈ fn[2:4] rtol = 1e-3
        @test ξe ≈ fill(ξ, 3) rtol = 2e-2
    end

    @testset "Stabilization" begin
        stab = stabilization(prob, 20, LSCF())
        stable = stab.mode_stabfn[:, end] .& stab.mode_stabdr[:, end]
        @test stab.modefn[stable, end] ≈ fn rtol = 1e-3
    end
end

# The poles do not depend on the sign of the residues, i.e. on the relative phase of the input and output points
@testset "EMA - Sdof - Sign of the residues" begin
    freq = 5.:0.1:40.
    fn, ξn = [15., 28.], [0.03, 0.02]
    frf(ms_m) = solve(ModalFRFProblem(2π*fn, ξn, freq, ms_m, [1. 1.])).u
    poles(H, alg) = poles_extraction(EMAProblem(H, freq), alg, pks_indices = [101, 231])

    H = frf([1. 0.8])
    for alg in (PeakPicking(), CircleFit(), LSFit())
        @test poles(-H, alg) == poles(H, alg)
        @test poles([H; -H], alg) ≈ poles(H, alg)
    end

    # Residues of opposite signs: no FRF is discarded
    for ms_m in ([1. -0.8], [-1. 0.8])
        f, ξ = poles2modal(poles(frf(ms_m), CircleFit()))
        @test f ≈ fn rtol = 5e-3
        @test ξ ≈ ξn rtol = 0.1
    end
end

@testset "EMA - frange is not modified" begin
    frange = [0., 100.]
    prob = EMAProblem(ones(ComplexF64, 1, 1, 101), 0.:100., frange = frange)
    @test frange == [0., 100.]
    @test prob.freq[1] == 1.
end

# The FRFs of the sensors close to a node of a mode only contain noise and the other modes around its natural frequency
@testset "EMA - Sdof - Sensors close to a node" begin
    L, b, h = 1., 0.03, 0.01
    beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
    ωn, kn = modefreq(beam, 4000.)
    freq = 1.:0.5:1000.
    H = solve(ModalFRFProblem(ωn, 0.01, freq, modeshape(beam, kn, 0.05:0.05:0.95), modeshape(beam, kn, [0.15])), quantity = Acceleration()).u
    σ = 1e-2*sqrt.(mean(abs2, H, dims = 3))
    fn = ωn[2:6]/2π    # The first mode is described by less than 1 line in its half-power bandwidth

    for seed in 1:5, alg in (PeakPicking(), CircleFit(), LSFit())
        rng = MersenneTwister(seed)
        prob = EMAProblem(H + σ.*randn(rng, ComplexF64, size(H)), freq, quantity = Acceleration())
        f, ξ = poles2modal(poles_extraction(prob, alg, min_prom = 5.))
        @test length(f) == 6
        @test maximum(abs, f[2:6]./fn .- 1) < 3e-3
        @test maximum(abs, ξ[2:6]/0.01 .- 1) < 0.15
    end

    # Weighted average, invalid poles and absence of valid poles
    average_pole = StructuralVibration.average_pole
    @test average_pole([1. + 2im, 3. + 4im, NaN + NaN*im], [1., 2im, 5.]) ≈ (1 + 2im + 4*(3 + 4im))/5
    @test isnan(average_pole(ComplexF64[NaN, NaN], [1., 1.]))
end
