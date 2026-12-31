using StructuralVibration, LinearAlgebra, Random, Statistics, Test

@testset "EMA - Mode residues" begin
    # Simply supported beam with 5 modes
    beam = Beam(1., 3e-4, 2.5e-9, 2.1e11, 7850.)
    ωn, kn = modefreq(beam, 600.)
    @test length(ωn) == 5
    fn = ωn/2π
    Φ = modeshape(beam, kn, 0.1:0.1:0.9)
    ξ = 0.01
    idx_e = [1, 3]

    # Exact FRFs, poles and residues of the modes `modes`
    frf(freq) = solve(ModalFRFProblem(ωn, ξ, freq, Φ, Φ[idx_e, :])).u
    function reference(modes)
        poles = modal2poles(fn[modes], fill(ξ, length(modes)))
        return poles, mode2residues(Φ[:, modes], poles, 1:9, idx_e)[1]
    end
    errors(res, ref) = [norm(r - s)/norm(s) for (r, s) in zip(eachslice(res, dims = 1), eachslice(ref, dims = 1))]

    @testset "Exact model" begin
        # FRFs containing residuals: the residues and the residuals are recovered
        freq = 50.:0.5:250.
        poles, ref = reference(2:3)
        rng = MersenneTwister(1)
        lr = randn(rng, ComplexF64, 9, 2)
        ur = 1e-5randn(rng, ComplexF64, 9, 2)
        H = frf_reconstruction(ref, poles, freq; lr, ur)
        for varfrf in (zeros(0, 0, 0), rand(rng, size(H)...))
            prob = EMAProblem(H, freq; varfrf)
            res = mode_residues(prob, poles)
            @test res ≈ ref rtol = 1e-9
            lre, ure = compute_residuals(prob, res, poles)
            @test lre ≈ lr rtol = 1e-8
            @test ure ≈ ur rtol = 1e-8
        end

        # The invalid poles are ignored
        @test mode_residues(EMAProblem(H, freq), [poles[1], NaN + NaN*im, poles[2]]) ≈ ref rtol = 1e-9
    end

    @testset "Modes out of the band" begin
        for (modes, freq) in ((2:4, 80.:0.1:400.), (3:3, 190.:0.1:230.), (1:3, 5.:0.1:250.))
            H = frf(freq)
            poles, ref = reference(modes)
            prob = EMAProblem(H, freq)
            res = mode_residues(prob, poles)
            err = errors(res, ref)
            @test maximum(err) < 6e-4

            # Without residuals, the modes out of the band contaminate the residues
            p = [poles; conj(poles)]
            X = (1 ./(2im*π*freq .- transpose(p)))\reshape(permutedims(H, (3, 1, 2)), length(freq), :)
            @test all(3err .< errors(reshape(X[eachindex(modes), :], :, 9, 2), ref))

            # Reconstruction
            lr, ur = compute_residuals(prob, res, poles)
            @test norm(frf_reconstruction(res, poles, freq; lr, ur) - H) < 2e-3*norm(H)

            # Unit of the FRFs
            @test mode_residues(EMAProblem(1e9*H, freq), poles) ≈ 1e9*res
        end
    end

    @testset "Weighting by the variance of the FRFs" begin
        freq = 80.:0.5:400.
        H = frf(freq)
        poles, ref = reference(2:4)
        res = mode_residues(EMAProblem(H, freq), poles)

        # Constant variance: no effect
        @test mode_residues(EMAProblem(H, freq, varfrf = fill(1e-15, size(H))), poles) ≈ res

        # Noise whose variance depends on the frequency and on the FRF
        rng = MersenneTwister(1)
        varH = 1e-6maximum(abs2, H)*[10^(3sinpi(k/50 + i/9 + j/2)) for i in 1:9, j in 1:2, k in eachindex(freq)]
        err = map(1:50) do _
            Hn = H + sqrt.(varH).*randn(rng, ComplexF64, size(H))
            [sum(abs2, mode_residues(EMAProblem(Hn, freq; varfrf), poles) - ref) for varfrf in (zeros(0, 0, 0), varH)]
        end
        unweighted, weighted = mean(err)
        @test weighted < 0.2unweighted

        # Only the relative values of the variance matter, whatever the type of FRF
        ω = reshape(2π*freq, 1, 1, :)
        Hn = H + sqrt.(varH).*randn(rng, ComplexF64, size(H))
        ref_w = mode_residues(EMAProblem(Hn, freq, varfrf = varH), poles)
        @test mode_residues(EMAProblem(Hn, freq, varfrf = 1e6varH), poles) ≈ ref_w
        @test mode_residues(EMAProblem(-ω.^2 .*Hn, freq, quantity = Acceleration(), varfrf = ω.^4 .*varH), poles) ≈ ref_w

        # Outliers of infinite or undefined variance are ignored, and exact values are accepted
        Ho = copy(H)
        varo = fill(1e-15, size(H))
        Ho[:, :, 100] .*= 1e3
        varo[:, :, 100] .= Inf
        Ho[2, 1, 200] = 1.
        varo[2, 1, 200] = NaN
        varo[:, :, 300] .= 0.
        prob = EMAProblem(Ho, freq, varfrf = varo)
        reso = mode_residues(prob, poles)
        @test maximum(errors(reso, ref)) < 6e-4
        @test all(isfinite, reduce(vcat, compute_residuals(prob, reso, poles)))
        @test mode_residues(EMAProblem(H, freq, varfrf = zeros(size(H))), poles) ≈ res
    end
end
