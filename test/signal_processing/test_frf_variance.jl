using StructuralVibration, Random, Statistics, Test

Random.seed!(1)

# Static system: no leakage, and all the frequency lines have the same statistics. The empirical variance
# is computed from independent realizations and averaged over the frequency lines. The coherence is 0.64, for
# which the variances of the estimators differ by up to 25 %.
function frf_samples(alg; nblocks = 40, bs = 64, σx = 0.5, σy = 1., gain = 2., window = rect, overlap = 0., ntrials = 1000)
    nt = nblocks*bs
    navg = effective_averages(nt, bs, window, overlap = overlap)

    res = map(1:ntrials) do _
        u = randn(nt)
        H, _, coh = tfestimate(u .+ σx*randn(nt), gain*u .+ σy*randn(nt), bs, window, alg, overlap = overlap)
        (H, frf_variance(H, coh, navg, alg))
    end

    # The first lines are discarded because of the influence of the zero frequency
    H = stack(first.(res))[4:end, :]
    varH = stack(last.(res))[4:end, :]

    return H, varH
end

variance_ratio(H, varH) = mean(varH)/mean(var(H, dims = 2))

algs = (H1Est(), H2Est(), H3Est(), HvEst(), HsEst(), HsEst(0.5), HsEst(3.))

# The empirical variance is estimated from about 2e4 values, i.e. with a standard deviation of about 1 %.
# The rest of the tolerance accounts for the first-order approximation.
@testset "FRF variance - Monte Carlo" begin
    for alg in algs
        @test variance_ratio(frf_samples(alg)...) ≈ 1 atol = 0.06
    end

    # H1 with noise on the output only: the estimate is unbiased, even with few averages
    H, varH = frf_samples(H1Est(), nblocks = 5, σx = 0., σy = 2.)
    @test variance_ratio(H, varH) ≈ 1 atol = 0.06

    # Overlapping blocks
    for overlap in (0.5, 0.75)
        @test variance_ratio(frf_samples(H1Est(), window = hanning, overlap = overlap)...) ≈ 1 atol = 0.06
    end
end

@testset "FRF variance - Consistency" begin
    n = 4096
    x = randn(2, n)
    y = randn(3, 2)*x .+ 0.5randn(3, n)
    xn = x .+ 0.2randn(2, n)
    navg = effective_averages(n, 128, rect)

    for alg in algs
        H, _, coh = tfestimate(xn, y, 128, rect, alg)
        varH = frf_variance(H, coh, navg, alg)
        @test size(varH) == size(H)
        @test all(≥(0), varH)

        # Perfect coherence
        @test maximum(frf_variance(H, one.(coh), navg, alg)./abs2.(H)) < 1e-12
    end

    # Reference expression, and limits of Hs
    H, _, coh = tfestimate(xn, y, 128, rect, H1Est())
    ref = @. abs2(H)*(1 - coh)/(coh*(navg - 1))
    @test frf_variance(H, coh, navg) ≈ ref
    @test frf_variance(H, coh, navg, H2Est()) ≈ ref
    @test frf_variance(H, coh, navg, HsEst(1e-6)) ≈ ref rtol = 1e-6
    @test frf_variance(H, coh, navg, HsEst(1e6)) ≈ ref rtol = 1e-6

    # Independent of the units, Hs being given with s in the same units
    for (a1, a2) in ((H1Est(), H1Est()), (HsEst(), HsEst()), (HsEst(1.), HsEst(1e-6)))
        H = tfestimate(xn, y, 128, rect, a1)[1]
        @test frf_variance(1e6*H, coh, navg, a2) ≈ 1e12*frf_variance(H, coh, navg, a1)
    end

    @test_throws ArgumentError frf_variance(H, coh, navg, H1Est(MIMO()))
    @test_throws DimensionMismatch frf_variance(H, coh[:, 1, :], navg)
    @test_throws ArgumentError frf_variance(H, coh, 1)
end

@testset "Effective number of averages" begin
    @test effective_averages(1024, 128, rect) == 8
    @test effective_averages(1100, 128) == 8
    @test effective_averages(128, 128) == 1

    # Rectangular window with 50 % overlap: correlation of 1/2 between consecutive blocks
    @test effective_averages(1024, 128, rect, overlap = 0.5) ≈ 15/(1 + 2*(1 - 1/15)/4)

    # Different windows - Same symmetric role, and correlations of 1/2 (rect) and 1/6 (Hann)
    @test effective_averages(4096, 1024, hanning, hanning, overlap = 0.5) == effective_averages(4096, 1024, hanning, overlap = 0.5)
    @test effective_averages(4096, 1024, rect, hanning, overlap = 0.5) ≈ 7/(1 + 2*(1 - 1/7)/12) rtol = 1e-3

    # Variance of a FRF only made of errors
    decay(n) = exponential(n, 0.05)
    variance(overlap, nt) = mean(abs2, stack(tfestimate(randn(nt), randn(nt), 64, rect, decay, H1Est(), overlap = overlap)[1][4:end] for _ in 1:4000))
    navg(overlap, nt) = effective_averages(nt, 64, rect, decay, overlap = overlap)
    @test variance(0.75, 2560)/variance(0., 2560) ≈ navg(0., 2560)/navg(0.75, 2560) rtol = 0.05

    @test_throws ArgumentError effective_averages(100, 128)
    @test_throws DomainError effective_averages(1024, 128, overlap = 1.5)
end
