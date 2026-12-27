using StructuralVibration, LinearAlgebra, Random, Test

Random.seed!(1)

@testset "OMA mode shapes - Noisy rank-1 residues" begin
    noise = 0.05    # Relative to the norm of the residue matrix
    poles = [-1. + 10im, -1. + 20im, -1. + 30im]

    for ns in (3, 4, 8, 20)
        # Mode shapes of a simply supported beam
        x = (1:ns)/(ns + 1)
        Φ = [sin(m*π*xi) for xi in x, m in 1:3]

        for _ in 1:20
            res = zeros(ComplexF64, 3, ns, ns)
            for m in 1:3
                R = Φ[:, m]*Φ[:, m]'
                E = randn(ComplexF64, ns, ns)
                res[m, :, :] .= R + noise*norm(R)/norm(E)*E
            end

            ms = modeshape_extraction(res, poles, LSCF(), modetype = OMAModes())[1]
            @test all(diag(mac(ms, Φ)) .> 0.95)
        end
    end
end

@testset "OMA mode shapes - Beam" begin
    # Simply supported beam excited by a swept sine. The levels of the modes in the response spectra
    # differ by several orders of magnitude.
    L, b, h = 1., 0.03, 0.01
    beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
    x = 0:0.05:L
    fs = 4096
    t = (0:fs-1)/fs

    ωn, kn = modefreq(beam, fs/2.56)
    Φ = modeshape(beam, kn, x)
    nx, nm = size(Φ)

    F = zeros(nx, length(t))
    F[2, :] .= excitation(SweptSine(10., 0., 0.8t[end], 0., fs/2.56, zero_end = true), t)
    prob = ForcedModalTimeProblem(ωn, Φ, 0.01*ones(nm), Φ'*F, (zeros(nm), zeros(nm)), t)
    y = solve(prob).u

    for sensors in (2:20, [2, 6, 10, 14], [3, 8, 13])
        prob_oma = OMAProblem(y[sensors, :], t, fs, fs, win = x -> tukey(x, 0.5), frange = [1., 1000.])
        poles = poles_extraction(prob_oma, 30, LSCF(), stabdiag = true)
        poles = poles[.!isnan.(poles)]
        fn = poles2modal(poles)[1]
        @test fn ≈ ωn[1:6]/2π rtol = 1e-2

        # Each residue matrix must be dominated by the contribution of its own mode
        res = mode_residues(prob_oma, poles)
        @test all(i -> (S = svdvals(res[i, :, :]); S[2] < 0.05S[1]), 1:6)

        ms = modeshape_extraction(res, poles, LSCF(), modetype = OMAModes())[1]
        @test all(diag(mac(ms, Φ[sensors, 1:6])) .> 0.99)
    end
end

@testset "EMA residues - Exact poles" begin
    # FRF synthesized from known poles and residues
    poles = [-1. + 100im, -2. + 250im, -3. + 420im]
    freq = 1.:0.1:100.
    res = randn(ComplexF64, 3, 4, 2)
    H = frf_reconstruction(res, poles, freq)

    @test mode_residues(EMAProblem(H, freq), poles) ≈ res rtol = 1e-8
end
