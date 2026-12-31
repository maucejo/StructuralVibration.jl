using StructuralVibration, Random, Statistics, Test
import DSP

@testset "Steady blocks - Extraction" begin
    # Two groups of 3 blocks of 4 samples, and an incomplete group
    x = collect(1:31)
    @test steady_blocks(x, 4, 3) == [5:12; 17:24]
    @test steady_blocks(x, 4, 3, ndiscard = 2) == [9:12; 21:24]
    @test steady_blocks(x, 4, 3, ndiscard = 0) == 1:24
    @test steady_blocks(x, 4, 1, ndiscard = 0) == 1:28

    # Without nperiods, all the blocks form a single group, and the incomplete block is ignored
    for ndiscard in 0:3
        @test steady_blocks(x, 4; ndiscard) == steady_blocks(x, 4, 7; ndiscard) == 4ndiscard + 1:28
    end
    @test steady_blocks(x, 4) == 5:28

    # Each channel is processed as a vector
    X = randn(MersenneTwister(1), 3, 31)
    Xs = @inferred steady_blocks(X, 4, 3)
    @test size(Xs) == (3, 16)
    @test all(Xs[i, :] == steady_blocks(X[i, :], 4, 3) for i in 1:3)
    @test (@inferred steady_blocks(X, 4)) == X[:, 5:28]

    @test_throws ArgumentError steady_blocks(x, 4, 3, ndiscard = 3)
    @test_throws ArgumentError steady_blocks(x, 4, 3, ndiscard = -1)
    @test_throws ArgumentError steady_blocks(x, 4, 1)
    @test_throws ArgumentError steady_blocks(x, 0, 3)
    @test_throws ArgumentError steady_blocks(x, 11, 3)
    @test_throws ArgumentError steady_blocks(x, 0)
    @test_throws ArgumentError steady_blocks(x, 32)
    @test_throws ArgumentError steady_blocks(x, 4, ndiscard = 7)
    @test_throws ArgumentError steady_blocks(x, 4, ndiscard = -1)
end

# Digital second-order resonator, whose frequency response is known exactly. The error thus only comes from the transient response and the leakage.
const sb_fs, sb_bs, sb_ndraws = 1024, 2048, 20
const sb_f0, sb_ξ = 100., 0.005
const sb_T = sb_bs/sb_fs
const sb_a = let r = exp(-2π*sb_ξ*sb_f0/sb_fs), θ = 2π*sb_f0*sqrt(1 - sb_ξ^2)/sb_fs
    [1., -2r*cos(θ), r^2]
end

sb_frf(f) = 1/sum(sb_a[k + 1]*cispi(-2k*f/sb_fs) for k in 0:2)

# Relative error of the FRF and minimum coherence between 90 and 110 Hz, averaged over several realizations
function resonator_error(exc, np, ndiscard, window)
    n = sb_ndraws*np*sb_bs
    t = (0:n-1)/sb_fs

    res = map(1:10) do seed
        x = excitation(exc, t, rng = MersenneTwister(seed))
        signals = [x'; DSP.filt([1.], sb_a, x)']
        xs, ys = eachrow(np == 1 ? signals : steady_blocks(signals, sb_bs, np; ndiscard))
        H, freq, coh = tfestimate(xs, ys, sb_bs, window, fs = sb_fs)

        band = findall(90. .≤ freq .≤ 110.)
        Href = sb_frf.(freq[band])
        [sqrt(sum(abs2, H[band] - Href)/sum(abs2, Href)), 1 - minimum(coh[band])]
    end

    return mean(res)
end

@testset "Steady blocks - Leakage of the random excitations" begin
    burst(ratio) = BurstRandom(0., 0., sb_ndraws*sb_T, period = sb_T, ratio = ratio)
    periodic(np) = PeriodicRandom(0., 0., np*sb_ndraws*sb_T, period = sb_T, nperiods = np)

    # The continuous signal is longer than the measurement, because its last sample is set to zero
    e_white, c_white = resonator_error(ColoredNoise(0., 0., 2sb_ndraws*sb_T, color = :white), 1, 0, hanning)
    e_burst8, c_burst8 = resonator_error(burst(0.8), 1, 0, rect)
    e_burst5, c_burst5 = resonator_error(burst(0.5), 1, 0, rect)
    e_per0, c_per0 = resonator_error(periodic(1), 1, 0, rect)
    e_per1, c_per1 = resonator_error(periodic(2), 2, 1, rect)
    e_per2, c_per2 = resonator_error(periodic(3), 3, 2, rect)

    # Ranking, each signal being better than the previous one by a factor of at least 2
    @test e_white > 2e_burst8 > 4e_burst5 > 40e_per1 > 4000e_per2
    @test e_per0 > 2e_burst8

    # Orders of magnitude
    @test 0.05 < e_white < 0.5 && c_white > 0.1
    @test 0.05 < e_per0 < 0.5 && c_per0 > 0.1
    @test 0.01 < e_burst8 < 0.1 && c_burst8 < 0.05
    @test 2e-3 < e_burst5 < 0.03 && c_burst5 < 3e-3
    @test 5e-5 < e_per1 < 1e-3 && c_per1 < 1e-5
    @test 1e-7 < e_per2 < 2e-6 && c_per2 < 1e-10

    # Pseudorandom: the error of a single draw comes from the first kept block, and is divided by the number of averages
    pseudo(n) = PseudoRandom(0., 0., n*sb_T, period = sb_T)
    e_pseudo = resonator_error(pseudo(20sb_ndraws), 20, 1, rect)[1]
    @test e_pseudo < e_per1

    # The residual transient response decays as exp(-ξωT) for each discarded block. One block out of one is affected with 2 periods, and one block out of two with 3 periods.
    decay = exp(-2π*sb_ξ*sb_f0*sb_T)
    e_per31 = resonator_error(periodic(3), 3, 1, rect)[1]
    @test e_per2/e_per1 ≈ decay rtol = 0.2
    @test e_per31/e_per1 ≈ 1/2 rtol = 0.2
end

@testset "Steady blocks - Deterministic signals" begin
    function frf_error(x, lines, args...; window = rect, kwargs...)
        y = DSP.filt([1.], sb_a, x)
        H, freq, _ = tfestimate(steady_blocks(x, sb_bs, args...; kwargs...), steady_blocks(y, sb_bs, args...; kwargs...), sb_bs, window, fs = sb_fs)
        idx = [argmin(abs.(freq .- f)) for f in lines]
        Href = sb_frf.(freq[idx])

        return sqrt(sum(abs2, H[idx] - Href)/sum(abs2, Href))
    end
    decay = exp(-2π*sb_ξ*sb_f0*sb_T)

    # Swept sine from 50 to 150 Hz, repeated 6 times without any change
    sweep = excitation(SweptSine(1., 0., sb_T, 50., 150.), (0:sb_bs-1)/sb_fs)
    x = repeat(sweep, 6)
    band = 90.:1/sb_T:110.
    e = [frf_error(x, band; ndiscard) for ndiscard in 0:3]
    @test e[1] < 1e-2

    # The transient response decays as exp(-ξωT) for each discarded block, and is averaged over the 6 - ndiscard kept blocks
    transient = e.*(6:-1:3)
    @test transient[2:end]./transient[1:end-1] ≈ fill(decay, 3) rtol = 1e-2
    @test e[3] < 1e-7

    # A Hann window biases the FRF of a signal in steady state
    @test frf_error(x, band, window = hanning) > 1e3*e[2]

    # Stepped sine, with 3 blocks for each frequency. Only the excited lines are valid.
    lines = 95.:1.:105.
    t = (0:3sb_bs - 1)/sb_fs
    x = reduce(vcat, [sin.(2π*f*t) for f in lines])
    e = [frf_error(x, lines, 3; ndiscard) for ndiscard in 0:2]
    transient = e.*(3:-1:1)
    @test transient[2:end]./transient[1:end-1] ≈ fill(decay, 2) rtol = 1e-2
    @test e[3] < 1e-6
end

# The kept blocks of a draw share the same input, but not the same noise: the number of averages is that of the kept blocks. Static system: all the frequency lines have the same statistics.
@testset "Steady blocks - FRF variance" begin
    bs = 64
    rng = MersenneTwister(1)
    for (type, np, ndiscard, ndraws) in ((PeriodicRandom, 3, 1, 5), (PeriodicRandom, 4, 2, 10), (PseudoRandom, 11, 1, 1))
        n = np*ndraws*bs
        t = 0.:n-1
        exc = type(0., 0., n, period = bs, nperiods = np)
        navg = ndraws*(np - ndiscard)

        res = map(1:2000) do _
            x = excitation(exc, t; rng)
            y = 2x .+ randn(rng, n)
            xs, ys = steady_blocks(x, bs, np; ndiscard), steady_blocks(y, bs, np; ndiscard)
            @assert effective_averages(length(xs), bs, rect) == navg
            H, _, coh = tfestimate(xs, ys, bs, rect)
            (H[4:end], frf_variance(H, coh, navg)[4:end])
        end

        # The empirical variance is estimated from about 4e4 values, some of them being correlated by the common draws
        ratio = mean(stack(last.(res)))/mean(var(stack(first.(res)), dims = 2))
        @test ratio ≈ 1 atol = 0.05
    end
end
