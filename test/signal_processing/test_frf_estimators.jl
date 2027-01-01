using StructuralVibration, FFTW, LinearAlgebra, Random, Test

## FRF estimators and cross-spectrum convention (Allemang): Gyx = E[Y X*]
Random.seed!(2)
n = 2^14
bs = 256
f = randn(n)                                                 # Input
x = [sum(0.5^k*f[max(i - k, 1)] for k in 0:5) for i in 1:n]  # Output
fm = f .+ 0.3randn(n)                                        # Noisy input
xm = x .+ 0.3randn(n)                                        # Noisy output

# Reference spectra computed with the UC definitions (rectangular window, no overlap)
segs(s) = [rfft(s[i:i+bs-1]) for i in 1:bs:n-bs+1]
F = segs(fm)
X = segs(xm)
GFF = sum(abs2.(Fk) for Fk in F)
GXX = sum(abs2.(Xk) for Xk in X)
GXF = sum(Xk.*conj.(Fk) for (Xk, Fk) in zip(X, F))

H1, freq, coh = tfestimate(fm, xm, bs, rect, H1Est())
m = length(H1)
GFF, GXX, GXF = GFF[1:m], GXX[1:m], GXF[1:m]

@testset "FRF estimators - UC definitions" begin
    @test H1 ≈ GXF./GFF
    @test tfestimate(fm, xm, bs, rect, H2Est())[1] ≈ GXX./conj.(GXF)
    @test tfestimate(fm, xm, bs, rect, H3Est())[1] ≈ (GXF./GFF .+ GXX./conj.(GXF))/2
    @test coh ≈ abs2.(GXF)./(GFF.*GXX)

    # Hv: eigenvector of the smallest eigenvalue of [Gxx Gxy; Gyx Gyy]
    Hv_eig = map(eachindex(GFF)) do k
        v = eigen(Hermitian([GFF[k] conj(GXF[k]); GXF[k] GXX[k]])).vectors[:, 1]
        -conj(v[1]/v[2])
    end
    Hv = tfestimate(fm, xm, bs, rect, HvEst())[1]
    @test Hv ≈ Hv_eig
    @test Hv ≈ tfestimate(fm, xm, bs, rect, HsEst(1.))[1]

    # |H1| ≤ |Hv| ≤ |H2|
    H2 = tfestimate(fm, xm, bs, rect, H2Est())[1]
    @test all(abs.(H1) .≤ abs.(Hv) .* (1 + 1e-12))
    @test all(abs.(Hv) .≤ abs.(H2) .* (1 + 1e-12))
end

@testset "FRF estimators - Hs" begin
    H2 = tfestimate(fm, xm, bs, rect, H2Est())[1]

    # Limits s → 0 (H1) and s → ∞ (H2)
    @test tfestimate(fm, xm, bs, rect, HsEst(1e-6))[1] ≈ H1 rtol = 1e-8
    @test tfestimate(fm, xm, bs, rect, HsEst(1e6))[1] ≈ H2 rtol = 1e-8

    # Hs with a fixed s: TLS on the input scaled by 1/s
    for s in (0.1, 3.)
        Hs_eig = map(eachindex(GFF)) do k
            v = eigen(Hermitian([GFF[k]/s^2 conj(GXF[k])/s; GXF[k]/s GXX[k]])).vectors[:, 1]
            -conj(v[1]/v[2])/s
        end
        @test tfestimate(fm, xm, bs, rect, HsEst(s))[1] ≈ Hs_eig
    end

    # Default: geometric mean of the magnitudes, phase of H1, independent of the units
    Hs = tfestimate(fm, xm, bs, rect, HsEst())[1]
    @test abs.(Hs) ≈ sqrt.(abs.(H1).*abs.(H2))
    @test angle.(Hs) ≈ angle.(H1)
    @test 1e3*tfestimate(1e3fm, xm, bs, rect, HsEst())[1] ≈ Hs

    @test_throws DomainError HsEst(0.)
end

@testset "Cross-spectrum convention" begin
    # csd(x, y) = E[X Y*], so that H1 = csd(y, x)/welch(x)
    @test csd(xm, fm, bs, rect, overlap = 0.)[1][1:m]./welch(fm, bs, rect, overlap = 0.)[1][1:m] ≈ H1

    # Matrix form: pxy[i, j, :] = csd(x[i, :], y[j, :]), csd(y, y) is Hermitian
    Y = [fm'; xm']
    G = csd(Y, Y, bs, rect, overlap = 0.)[1]
    @test G[2, 1, :] ≈ csd(xm, fm, bs, rect, overlap = 0.)[1]
    @test G ≈ conj.(permutedims(G, (2, 1, 3)))
    @test size(csd(Y, reshape(fm, 1, :), bs)[1])[1:2] == (2, 1)

    # Correlation: R[i, j, k] = E[y_i(t + (k-1)dt) yref_j(t)]
    R = xcorr(reshape(xm, 1, :), reshape(fm, 1, :), 3)
    @test R[1, 1, 2] ≈ sum(xm[2:end].*fm[1:end-1])/(n - 1)
end

## MIMO estimation
# System with 2 inputs and 3 outputs. The response is computed by circular convolution in each block, so that the FRFs are known exactly with a rectangular window (no leakage)
function mimo_signals(nblocks, bs, Href; ρ = 0.7)
    no, ni, _ = size(Href)
    u = randn(ni, nblocks*bs)
    e = randn(1, nblocks*bs)
    x = (1 - ρ)*u .+ ρ*e        # Partially correlated inputs
    y = zeros(no, nblocks*bs)
    for b in 1:nblocks
        id = (b - 1)*bs .+ (1:bs)
        Xb = rfft(x[:, id], 2)
        Yb = zeros(ComplexF64, no, size(Xb, 2))
        for f in axes(Xb, 2)
            Yb[:, f] .= Href[:, :, f]*Xb[:, f]
        end
        y[:, id] .= irfft(Yb, bs, 2)
    end

    return x, y
end

bsm = 128
Href = rfft([randn()*0.8^k for i in 1:3, j in 1:2, k in 0:bsm-1], 3)
xi, yo = mimo_signals(200, bsm, Href)
mimo_algs = (H1Est(MIMO()), H2Est(MIMO()), H3Est(MIMO()), HvEst(MIMO()), HsEst(MIMO()), HsEst(0.5, MIMO()))
mimo_frf(x, y, alg) = tfestimate(x, y, bsm, rect, alg)[1]
relerr(H, Hr) = norm(H - Hr)/norm(Hr)

nfm = size(mimo_frf(xi, yo, H1Est()), 3)
Hr = Href[:, :, 1:nfm]

@testset "MIMO - Noise-free signals" begin
    for alg in mimo_algs
        H, _, coh = tfestimate(xi, yo, bsm, rect, alg)
        @test size(H) == (3, 2, nfm)
        @test H ≈ Hr rtol = 1e-6
        @test size(coh) == (3, nfm)
        @test coh ≈ ones(3, nfm)
    end

    # The SISO estimate is biased by the correlation between the inputs
    @test relerr(mimo_frf(xi, yo, H1Est()), Hr) > 0.2

    # Other windows, overlap and zero-padding are supported
    @test size(tfestimate(xi, yo, bsm, H1Est(MIMO()), overlap = 0.5, nfft = 2bsm)[1])[1:2] == (3, 2)
end

@testset "MIMO - Noisy signals" begin
    xn = xi .+ 0.2randn(size(xi))
    yn = yo .+ 0.2randn(size(yo))

    # Direct computation from the cross-spectral matrices
    G(a, b) = csd(a, b, bsm, rect, overlap = 0.)[1]
    Gxx, Gyx, Gyy, Gxy = G(xn, xn), G(yn, xn), G(yn, yn), G(xn, yn)
    H1ref = stack(Gyx[:, :, f]/Gxx[:, :, f] for f in 1:nfm)
    @test mimo_frf(xn, yn, H1Est(MIMO())) ≈ H1ref

    coh = tfestimate(xn, yn, bsm, rect, H1Est(MIMO()))[3]
    @test all(0 .≤ coh .≤ 1)
    @test coh ≈ [real(transpose(H1ref[p, :, f])*Gxx[:, :, f]*conj(H1ref[p, :, f]))/real(Gyy[p, p, f]) for p in 1:3, f in 1:nfm]

    # H2 - As many outputs as inputs
    H2ref = stack(Gyy[1:2, 1:2, f]/Gxy[:, 1:2, f] for f in 1:nfm)
    @test mimo_frf(xn, yn[1:2, :], H2Est(MIMO())) ≈ H2ref
    @test mimo_frf(xn, yn[1:2, :], H3Est(MIMO())) ≈ (H1ref[1:2, :, :] .+ H2ref)/2

    # Hv and Hs - Eigenvector associated with the smallest eigenvalue
    for (alg, s) in ((HvEst(MIMO()), 1.), (HsEst(0.5, MIMO()), 0.5))
        Href_tls = similar(H1ref)
        for f in 1:nfm, p in 1:3
            A = [Gxx[:, :, f]/s^2 Gxy[:, p:p, f]/s; Gyx[p:p, :, f]/s Gyy[p, p, f]]
            v = eigen(Hermitian(A)).vectors[:, 1]
            Href_tls[p, :, f] .= -conj.(v[1:2]./v[3])/s
        end
        @test mimo_frf(xn, yn, alg) ≈ Href_tls
    end

    @test mimo_frf(xn, yn, HsEst(1., MIMO())) ≈ mimo_frf(xn, yn, HvEst(MIMO()))
    @test mimo_frf(xn, yn, HsEst(1e-5, MIMO())) ≈ H1ref rtol = 1e-6

    # HsEst(MIMO()) does not depend on the units of the signals
    ax, ay = [1e3, 1e-2], [1e-6, 1., 1e2]
    Hs = mimo_frf(xn, yn, HsEst(MIMO()))
    @test mimo_frf(ax.*xn, ay.*yn, HsEst(MIMO())) ≈ ay.*Hs./ax'
    @test relerr(Hs, Hr) < relerr(H1ref, Hr)
end

@testset "MIMO - Asymptotic bias" begin
    xl, yl = mimo_signals(5000, bsm, Href)

    # Noise on the output: H1 is unbiased - Noise on the input: H2 is unbiased, but not H1
    yn = yl .+ 0.3randn(size(yl))
    xn = xl .+ 0.3randn(size(xl))
    @test relerr(mimo_frf(xl, yn, H1Est(MIMO())), Hr) < 0.02
    @test relerr(mimo_frf(xn, yl, H2Est(MIMO())), Hr) < 0.05
    @test relerr(mimo_frf(xn, yl, H1Est(MIMO())), Hr) > 0.2

    # Same noise level on the inputs and outputs: Hv is unbiased
    @test relerr(mimo_frf(xn, yn, HvEst(MIMO())), Hr) < 0.05
end

@testset "MIMO - Consistency with SISO" begin
    xs = xi[1:1, :] .+ 0.2randn(1, size(xi, 2))

    # Single input
    for (siso, mimo) in ((H1Est(), H1Est(MIMO())), (HvEst(), HvEst(MIMO())), (HsEst(), HsEst(MIMO())), (HsEst(2.), HsEst(2., MIMO())))
        Hsi, _, cohs = tfestimate(xs, yo, bsm, rect, siso)
        Hmi, _, cohm = tfestimate(xs, yo, bsm, rect, mimo)
        @test Hmi ≈ Hsi
        @test cohm ≈ cohs[:, 1, :]
    end

    # Single input and single output, as matrices or vectors
    for (siso, mimo) in ((H2Est(), H2Est(MIMO())), (H3Est(), H3Est(MIMO())))
        @test mimo_frf(xs, yo[1:1, :], mimo) ≈ mimo_frf(xs, yo[1:1, :], siso)
        @test mimo_frf(xs[1, :], yo[1, :], mimo) == mimo_frf(xs[1, :], yo[1, :], siso)
    end

    # SISO is the default type
    @test H1Est() === H1Est(SISO())
    @test HsEst() === HsEst(nothing, SISO())
end

@testset "MIMO - Rank deficiency" begin
    # Fewer outputs than inputs
    @test_throws ArgumentError mimo_frf(xi, yo[1:1, :], H2Est(MIMO()))
    @test_throws ArgumentError mimo_frf(xi, yo[1:1, :], H3Est(MIMO()))
    @test size(mimo_frf(xi, yo[1:1, :], HvEst(MIMO()))) == (1, 2, nfm)

    # Fewer blocks than inputs
    @test_throws ArgumentError mimo_frf(xi[:, 1:bsm], yo[:, 1:bsm], H1Est(MIMO()))

    # Fully correlated inputs: minimum-norm solution and warning
    xc = [xi[1:1, :]; xi[1:1, :]]
    yc = mimo_frf(xi[1:1, :], yo, H1Est())
    for alg in mimo_algs
        H = @test_logs (:warn, r"rank deficient") mimo_frf(xc, yo, alg)
        @test all(isfinite, H)
        @test H[:, 1, :] ≈ H[:, 2, :]
    end
    H = @test_logs (:warn, r"rank deficient") mimo_frf(xc, yo, H1Est(MIMO()))
    @test sum(H, dims = 2) ≈ yc

    # Signals without energy
    H = @test_logs (:warn, r"rank deficient") mimo_frf(zero(xi), yo, HvEst(MIMO()))
    @test iszero(H)
end

@testset "Separate tests - Roving hammer" begin
    # One test per input, with a single active input
    nt = 20bsm
    xr = zeros(2, nt)
    yr = zeros(3, 2, nt)
    for i in 1:2
        xs, ys = mimo_signals(20, bsm, Href[:, i:i, :])
        xr[i, :] .= vec(xs)
        yr[:, i, :] .= ys
    end

    for alg in (H1Est(), H2Est(), H3Est(), HvEst(), HsEst())
        H, _, coh = tfestimate(xr, yr, bsm, rect, alg)
        @test size(H) == size(coh) == (3, 2, nfm)
        @test H ≈ Hr
        @test coh ≈ ones(3, 2, nfm)
    end

    # Noisy signals: same results as test by test
    yn = yr .+ 0.2randn(size(yr))
    H, freqs, coh = tfestimate(xr, yn, bsm, HvEst(), fs = 256, overlap = 0.5)
    for i in 1:2
        Hi, freqi, cohi = tfestimate(xr[i:i, :], yn[:, i, :], bsm, HvEst(), fs = 256, overlap = 0.5)
        @test H[:, i:i, :] == Hi
        @test coh[:, i:i, :] == cohi
        @test freqs == freqi
    end

    @test_throws ArgumentError tfestimate(xr, yr, bsm, rect, H1Est(MIMO()))
    @test_throws DimensionMismatch tfestimate(xr[1:1, :], yr, bsm, rect)
    @test_throws DimensionMismatch tfestimate(xr[:, 1:end-1], yr, bsm, rect)
end

@testset "Different windows" begin
    fs, nb = 256, 1024
    win_in(n) = force(n, 0.1, 0.05)
    win_out(n) = exponential(n, 0.05)

    # Impact at the beginning of the block and impulse response of a system of known poles
    t = (0:nb-1)/fs
    poles = modal2poles([15., 28.], [0.005, 0.004])
    x = [1.; zeros(nb - 1)]
    y = sum(real(exp.(p*t)/1im) for p in poles)

    # The gain is not modified by the windows
    @test tfestimate(x, 2x, nb, win_in, win_out, H1Est())[1] ≈ fill(2, 400) rtol = 1e-10

    # The damping added by the exponential window is removed from the identified poles
    H, freq = tfestimate(x, y, nb, win_in, win_out, H1Est(), fs = fs)
    prob = EMAProblem(reshape(H, 1, 1, :), freq, frange = [5., 50.])
    poles_id = poles_extraction(prob, 12, LSCF())
    poles_id = [poles_id[argmin(abs.(poles_id .- p))] for p in poles]
    σ = -log(0.05)*fs/(nb - 1)
    @test poles2modal(poles_id)[2][1] > 2*0.005
    @test all(isapprox.(poles2modal(poles_id .+ σ)[1], [15., 28.], rtol = 1e-3))
    @test all(isapprox.(poles2modal(poles_id .+ σ)[2], [0.005, 0.004], rtol = 0.05))

    # Random excitation: H1 is multiplied by Σ wx wy/Σ wx²
    u = randn(400nb)
    H, _, cohw = tfestimate(u, u, nb, rect, hanning, H1Est())
    @test sum(H)/length(H) ≈ 1/2 rtol = 0.02
    @test sum(cohw)/length(cohw) ≈ 2/3 rtol = 0.02
end

@testset "FRF estimation - Default parameters" begin
    # The FRFs and the spectra are estimated from the same blocks
    x = randn(MersenneTwister(1), 2000)
    y = x + randn(MersenneTwister(2), 2000)
    H, freq, coh = tfestimate(x, y, 256)
    Gyx, freqs = csd(y, x, 256)
    Gxx = welch(x, 256)[1]
    nf = length(freq)
    @test freqs[1:nf] ≈ freq
    @test H ≈ Gyx[1:nf]./Gxx[1:nf]
    @test coh ≈ abs2.(Gyx[1:nf])./(Gxx[1:nf].*welch(y, 256)[1][1:nf])
    @test effective_averages(2000, 256) == 2000 ÷ 256

    # No overlap
    @test spectrum(x, 256)[1] == spectrum(x, 256, overlap = 0.)[1]
    t = (0:1999)/256
    Y = [x'; y']
    @test OMAProblem(Y, t, 256, 256).fullspec == OMAProblem(Y, t, 256, 256, overlap = 0.).fullspec
end
