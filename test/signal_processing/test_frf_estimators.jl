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
