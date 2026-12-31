using StructuralVibration, LinearAlgebra, Random, Test

# Simply supported beam excited by independent white noises: the assumptions of OMA are met, and the
# natural frequencies, damping ratios and mode shapes are known
@testset "OMA - Analytical beam" begin
    Random.seed!(1)

    L, b, h = 1., 0.03, 0.01
    beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
    x = 0.1:0.1:0.9
    ξ = 0.01
    fs = 4096
    t = (0:60fs-1)/fs

    ωn, kn = modefreq(beam, 1000.)
    Φ = modeshape(beam, kn, x)
    n = length(ωn)
    F = Φ'*randn(length(x), length(t))
    y = solve(ForcedModalTimeProblem(ωn, Φ, ξ*ones(n), F, (zeros(n), zeros(n)), t)).u

    nm = 4  # Number of modes below 500 Hz
    fn = ωn[1:nm]/2π
    Φref = Φ[:, 1:nm]
    frange = [1., 500.]
    prob = OMAProblem(y, t, fs, fs, frange = frange)

    # Tolerances: for a record of duration T, the standard deviation is about sqrt(ξ/(4π*fn*T)) for the
    # natural frequencies (0.08 % here) and 1/sqrt(2π*ξ*fn*T) for the damping ratios (11 % here),
    # in relative value and for the first mode, which is the worst case
    @testset "CovSSI" begin
        poles, ms = modes_extraction(prob, 2nm, CovSSI())
        @test length(poles) == nm
        f, ξe = poles2modal(poles)
        @test maximum(abs, f./fn .- 1) < 5e-3
        @test maximum(abs, ξe/ξ .- 1) < 0.35
        @test all(diag(mac(ms, Φref)) .> 0.999)
    end

    # Shorter record to limit the size of the projection matrix
    @testset "DataSSI" begin
        idx = 1:10fs
        prob_short = OMAProblem(y[:, idx], t[idx], fs, fs, frange = frange)
        poles, ms = modes_extraction(prob_short, 2nm, DataSSI())
        @test length(poles) == nm
        f, ξe = poles2modal(poles)
        @test maximum(abs, f./fn .- 1) < 1e-2
        @test maximum(abs, ξe/ξ .- 1) < 0.8
        @test all(diag(mac(ms, Φref)) .> 0.999)
    end

    # The damping ratios are not tested for the methods below: they are biased by the frequency
    # resolution (1 Hz) for the first mode, whose half-power bandwidth is 0.5 Hz
    @testset "LSCF" begin
        poles = poles_extraction(prob, 20, LSCF())
        @test length(poles) == nm
        @test maximum(abs, poles2modal(poles)[1]./fn .- 1) < 2e-2

        ms = modeshape_extraction(mode_residues(prob, poles), poles, LSCF(), modetype = OMAModes())[1]
        @test all(diag(mac(ms, Φref)) .> 0.99)
    end

    @testset "FSDD" begin
        pks_indices = [argmin(abs.(prob.freq .- f)) for f in fn]
        poles, ms = modes_extraction(prob, FSDD(), pks_indices = pks_indices)
        @test maximum(abs, poles2modal(poles)[1]./fn .- 1) < 2e-2
        @test all(diag(mac(ms, Φref)) .> 0.99)
    end
end

# The number of points of the Fourier transforms is rounded, which must not change the frequency lines of the half-spectrum
@testset "OMA - Half-spectrum of a spectral density" begin
    # Correlation function exp(-a|t|)cos(ω0 t): its half-spectrum and its spectral density are known
    a, ω0 = 2π*0.5, 2π*15.
    half(f) = (1/(a + 1im*(2π*f - ω0)) + 1/(a + 1im*(2π*f + ω0)))/2
    for nf in 150:165, (f0, Δf) in ((0., 0.25), (5., 0.25), (0.3, 1/3))
        freq = f0 .+ (0:nf-1)*Δf
        S = half.(freq)
        G = reshape(complex(2real(S)), 1, 1, :)
        H = vec(half_csd(G, freq))
        @test length(H) == nf

        # The maximum is at the frequency of the mode, up to the frequency resolution
        @test abs(freq[argmax(abs.(H))] - 15.) ≤ Δf

        prob = OMAProblem(G, freq)
        @test size(prob.halfspec, 3) == length(prob.freq)
    end
end

@testset "OMA - Half-spectrum of signals" begin
    # The block size and the sampling frequency are arbitrary integers
    for fs in (100, 128, 333, 1000), bs in (250, 256, 441, 600), frange in ([0., fs/2.56], [0.1fs, 0.3fs])
        t = (0:4bs-1)/fs

        # Signal whose frequency is that of a line
        line = round(Int, 0.2bs)
        y = reshape(cos.(2π*line/bs*(0:4bs-1)), 1, :)
        prob = OMAProblem(y, collect(t), fs, bs; frange)
        @test size(prob.halfspec, 3) == length(prob.freq)
        @test prob.freq[argmax(abs.(prob.halfspec[1, 1, :]))] ≈ line*fs/bs
    end
end
