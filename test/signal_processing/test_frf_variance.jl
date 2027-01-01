using StructuralVibration, LinearAlgebra, Random, Statistics, Test

Random.seed!(1)

# Static system: no leakage, and all the frequency lines have the same statistics. The empirical variance
# is computed from independent realizations and averaged over the frequency lines. The coherence is 0.64, for
# which the variances of the estimators differ by up to 25 %.
function simulate_frf(alg; nblocks = 40, bs = 64, σx = 0.5, σy = 1., gain = 2., window = rect, overlap = 0., ntrials = 1000)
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
        @test variance_ratio(simulate_frf(alg)...) ≈ 1 atol = 0.06
    end

    # H1 with noise on the output only: the estimate is unbiased, even with few averages
    H, varH = simulate_frf(H1Est(), nblocks = 5, σx = 0., σy = 2.)
    @test variance_ratio(H, varH) ≈ 1 atol = 0.06

    # Overlapping blocks
    for overlap in (0.5, 0.75)
        @test variance_ratio(simulate_frf(H1Est(), window = hanning, overlap = overlap)...) ≈ 1 atol = 0.06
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

# Static system with 2 inputs of correlation coefficient ρ and 2 outputs. The empirical covariance is averaged over the frequency lines.
@testset "MIMO FRF covariance - Monte Carlo" begin
    bs = 64
    A = [2. -1.; 0.5 1.]
    for (nblocks, ρ, window, overlap) in ((20, 0., rect, 0.), (20, 0.8, rect, 0.), (10, 0.8, rect, 0.), (20, 0.8, hanning, 0.5))
        nt = nblocks*bs
        navg = effective_averages(nt, bs, window, overlap = overlap)
        res = map(1:1000) do _
            x = [1. 0.; ρ sqrt(1 - ρ^2)]*randn(2, nt)
            y = A*x .+ [1., 2.].*randn(2, nt)
            H, _, coh = tfestimate(x, y, bs, window, H1Est(MIMO()), overlap = overlap)
            Gxx = csd(x, x, bs, window, overlap = overlap)[1]
            (H[:, :, 4:end], frf_covariance(H, coh, Gxx, navg)[:, :, :, 4:end])
        end
        δH = stack(first.(res)) .- A
        covH = mean(last.(res))

        for o in 1:2
            emp = [mean(δH[o, i, :, :].*conj.(δH[o, j, :, :])) for i in 1:2, j in 1:2]
            C = dropdims(mean(covH[o, :, :, :], dims = 3), dims = 3)
            @test real(diag(C)) ≈ real(diag(emp)) rtol = 0.06
            @test C[1, 2]/sqrt(real(C[1, 1]*C[2, 2])) ≈ -ρ atol = 0.03
            @test emp[1, 2]/sqrt(real(emp[1, 1]*emp[2, 2])) ≈ -ρ atol = 0.03
        end
    end
end

@testset "MIMO FRF covariance - Consistency" begin
    n, bs = 4096, 128
    navg = n ÷ bs
    alg = H1Est(MIMO())
    x = [1. 0. 0.; 0.7 0.5 0.; 0.2 -0.4 1.]*randn(3, n)
    x[2, 2:end] .+= 0.5x[1, 1:end-1]    # Complex cross-spectra
    y = randn(2, 3)*x .+ 0.5randn(2, n)
    H, _, coh = tfestimate(x, y, bs, rect, alg)
    Gxx = csd(x, x, bs, rect, overlap = 0.)[1]
    covH = frf_covariance(H, coh, Gxx, navg)
    varH = frf_variance(H, coh, Gxx, navg)

    # One input: same result as the SISO estimator
    H1, _, coh1 = tfestimate(x[1:1, :], y, bs, rect)
    @test frf_variance(H1, coh1[:, 1, :], Gxx[1:1, 1:1, :], navg) ≈ frf_variance(H1, coh1, navg)

    # Hermitian positive semidefinite matrices, whose diagonal is the variance
    @test size(covH) == (2, 3, 3, size(H, 3))
    @test all(varH[o, i, f] == real(covH[o, i, i, f]) for o in 1:2, i in 1:3, f in axes(H, 3))
    @test maximum(abs ∘ imag, covH) > 1e-2*maximum(abs, covH)
    for C in eachslice(covH, dims = (1, 4))
        @test C ≈ C'
        @test minimum(eigvals(Hermitian(Matrix(C)))) ≥ -1e-12*real(tr(C))
    end

    # Weighted sum of the inputs: the variance of the FRFs of new inputs x' = Tx is given by the covariance, since H' = H T⁻¹
    T = [1. 0.5 0.; -0.3 1. 0.2; 0. 0. 2.]
    Ht, _, coht = tfestimate(T*x, y, bs, rect, alg)
    covt = frf_covariance(Ht, coht, csd(T*x, T*x, bs, rect, overlap = 0.)[1], navg)
    @test all(covt[o, :, :, f] ≈ transpose(inv(T))*covH[o, :, :, f]*inv(T) for o in 1:2, f in axes(H, 3))

    # Units of the inputs and outputs, and scale of Gxx
    a = [1e6, 1., -1e-3]
    Hs, _, cohs = tfestimate(a.*x, 1e-4y, bs, rect, alg)
    Gs = csd(a.*x, a.*x, bs, rect, overlap = 0.)[1]
    @test frf_variance(Hs, cohs, Gs, navg).*reshape(abs2.(a), 1, 3, 1) ≈ 1e-8varH
    @test frf_covariance(H, coh, 1e9Gxx, navg) ≈ covH

    # Fully correlated inputs
    xc = [x[1:1, :]; 2x[1:1, :]]
    Hc, _, cohc = @test_logs (:warn,) match_mode = :any tfestimate(xc, y, bs, rect, alg)
    covc = @test_logs (:warn,) frf_covariance(Hc, cohc, csd(xc, xc, bs, rect, overlap = 0.)[1], navg)
    @test all(isinf, real([covc[:, 1, 1, :]; covc[:, 2, 2, :]]))
    @test all(iszero, covc[:, 1, 2, :])

    # Perfect coherence
    @test all(iszero, frf_covariance(H, one.(coh), Gxx, navg))

    for est in (H2Est(MIMO()), H3Est(MIMO()), HvEst(MIMO()), HsEst(MIMO()), H1Est())
        @test_throws ArgumentError frf_covariance(H, coh, Gxx, navg, est)
        @test_throws ArgumentError frf_variance(H, coh, Gxx, navg, est)
    end
    @test_throws ArgumentError frf_covariance(H, coh, Gxx, 3)
    @test_throws DimensionMismatch frf_covariance(H, coh[:, 2:end], Gxx, navg)
    @test_throws DimensionMismatch frf_covariance(H, coh, Gxx[1:2, 1:2, :], navg)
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
