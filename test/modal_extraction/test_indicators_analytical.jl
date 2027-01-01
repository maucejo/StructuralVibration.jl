using StructuralVibration, LinearAlgebra, Statistics, Test

@testset "Modal indicators" begin
    # Real mode shapes, orthogonal for this mesh
    n = 19
    Φ = [sin(m*π*i/(n + 1)) for i in 1:n, m in 1:4]

    # The same mode shapes with an arbitrary complex scaling
    α = [2cis(0.3), 0.5cis(1.2), 3cis(-2.), cis(3.)]
    Ψ = Φ.*transpose(α)

    @testset "Correlation" begin
        @test mac(Φ, Φ) ≈ I atol = 1e-12
        @test mac(Ψ, Φ) ≈ I atol = 1e-12
        @test msf(Ψ, Φ) ≈ 1 ./α
        @test only(mac(Φ[:, 1] + Φ[:, 2], Φ[:, 1])) ≈ 0.5

        # Independent of the scaling, either real or complex
        for ms in (Φ, -2Φ, Ψ), (a, b) in ((ms, Φ), (Φ, ms))
            @test comac(a, b) ≈ ones(n)
            @test maximum(ecomac(a, b)) < 1e-12
        end

        # A sensor of inverted polarity is detected by ecomac at its position
        Φd = copy(Φ)
        Φd[3, :] .*= -1
        @test argmax(vec(ecomac(Φd, Φ))) == 3
    end

    @testset "Complexity" begin
        # Real modes, up to a complex factor
        @test mpc(Ψ) ≈ ones(4)
        @test mcf(Ψ) ≈ zeros(4) atol = 1e-12
        @test mpd(Ψ) ≈ zeros(4) atol = 1e-6

        # Phases uniformly distributed over the unit circle
        θ = 2π*(0:15)/16
        circle = cis.(θ)
        @test only(mpc(circle)) ≈ 0 atol = 1e-12
        @test only(mcf(circle)) ≈ 1
        @test only(mpd(circle)) ≈ π/4

        # Single component
        @test mpd([1. 1. + 2im]) == zeros(2)

        ϕ = real_normalization(Ψ)
        @test diag(mac(ϕ, Φ)) ≈ ones(4)
        @test norm.(eachcol(ϕ)) ≈ norm.(eachcol(Ψ))
    end

    @testset "FRF" begin
        freq = 1.:0.5:100.
        poles = modal2poles([20., 50.], [0.01, 0.02])
        @test all(poles2modal(poles) .≈ ([20., 50.], [0.01, 0.02]))

        res = mode2residues(Φ[:, 1:2], poles, 1:n, 1:3)[1]
        H = frf_reconstruction(res, poles, freq)
        @test frac(2im*H, H) ≈ ones(n, 3)
        @test psif(H) ≈ [norm(H[:, :, f])^2 for f in eachindex(freq)]

        # One peak of the first singular value per mode
        cm = cmif(H)[1, :]
        pks = [i for i in 2:length(cm)-1 if cm[i-1] < cm[i] > cm[i+1]]
        @test freq[pks] ≈ [20., 50.]
    end
end
