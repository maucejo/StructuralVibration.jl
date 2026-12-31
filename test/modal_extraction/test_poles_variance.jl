using StructuralVibration, FFTW, LinearAlgebra, Random, Statistics, Test

Random.seed!(1)

# FRFs of a system with 3 modes, whose variance depends on the FRF and on the frequency
function noisy_frf(no, ni, freq; noise = 1e-2)
    poles = modal2poles([20., 42., 47.], [0.02, 0.01, 0.015])
    ms = randn(max(no, ni), 3)
    H = frf_reconstruction(mode2residues(ms, poles, 1:no, 1:ni)[1], poles, freq)
    varH = noise^2*mean(abs2, H)*(0.5 .+ rand(no, ni, length(freq)))

    return H, varH
end

circular_noise(varH) = sqrt.(varH/2).*complex.(randn(size(varH)), randn(size(varH)))
modal_vector(prob, order, alg) = reduce(vcat, poles2modal(poles_extraction(prob, order, alg)))

# Periodic response to the input x (1 x nt)
circular_response(H, x) = irfft(H.*rfft(x, 2), size(x, 2), 2)

# The linearization must be exact, even if the FRFs do not fit the model
@testset "Pole variance - Finite differences" begin
    freq = 5.:1.:60.
    for (alg, no, ni, order) in ((LSCF(), 2, 2, 8), (LSCF(), 1, 1, 7), (pLSCF(), 3, 2, 5), (pLSCF(), 2, 3, 5), (LSCE(), 2, 2, 5), (LSCE(), 1, 1, 4))
        H, varH = noisy_frf(no, ni, freq)
        H .+= circular_noise(varH)
        prob = EMAProblem(H, freq, varfrf = varH)

        poles, varfn, varξn = poles_variance(prob, order, alg, window_input = rect)
        @test poles == poles_extraction(prob, order, alg)
        @test length(poles) ≥ 3

        # Central differences w.r.t. the real and imaginary parts of each value of the FRFs
        h = 1e-6*maximum(abs, H)
        ref = zeros(2length(poles))
        for idx in eachindex(H), dir in (h, 1im*h)
            Hp, Hm = copy(H), copy(H)
            Hp[idx] += dir
            Hm[idx] -= dir
            d = (modal_vector(EMAProblem(Hp, freq), order, alg) - modal_vector(EMAProblem(Hm, freq), order, alg))/2h
            ref .+= abs2.(d)*varH[idx]/2
        end
        @test [varfn; varξn] ≈ ref rtol = 1e-4
        @test varξn ≈ ref[length(poles)+1:end] rtol = 1e-4
    end
end

@testset "Pole variance - Invariances" begin
    # The tolerance accounts for the conditioning of the normal equations for noise-free FRFs
    freq = 5.:0.5:60.
    H, varH = noisy_frf(3, 2, freq)
    ω = reshape(2π*freq, 1, 1, :)

    for alg in (LSCF(), pLSCF())
        _, varfn, varξn = poles_variance(EMAProblem(H, freq, varfrf = varH), 10, alg)

        # Unit of the FRFs, type of FRF and frequency range
        for prob in (EMAProblem(1e6H, freq, varfrf = 1e12varH),
                     EMAProblem(-ω.^2 .*H, freq, quantity = Acceleration(), varfrf = ω.^4 .*varH))
            _, vf, vξ = poles_variance(prob, 10, alg)
            @test vf ≈ varfn rtol = 1e-4
            @test vξ ≈ varξn rtol = 1e-4
        end

        # Proportional to the variance of the FRFs
        @test poles_variance(EMAProblem(H, freq, varfrf = 4varH), 10, alg)[2] ≈ 4varfn
    end

    # The errors at neighboring lines are correlated by the window
    @test StructuralVibration.line_correlation(rect, rect, 256) ≈ [1.]
    @test StructuralVibration.line_correlation(hanning, hanning, 4096) ≈ [1., 4/9, 1/36] rtol = 1e-3
    prob = EMAProblem(H, freq, varfrf = varH)
    @test all(poles_variance(prob, 10, window_input = rect)[2] .< poles_variance(prob, 10)[2])

    # The two methods are identical with one reference
    a = poles_variance(EMAProblem(H[:, 1:1, :], freq, varfrf = varH[:, 1:1, :]), 10, LSCF())
    b = poles_variance(EMAProblem(H[:, 1:1, :], freq, varfrf = varH[:, 1:1, :]), 10, pLSCF())
    @test a[2] ≈ b[2] rtol = 1e-4

    idx = 11:91
    prob = EMAProblem(H, freq, frange = [10., 50.], varfrf = varH)
    @test prob.varfrf == varH[:, :, idx]

    @test_throws ArgumentError poles_variance(EMAProblem(H, freq), 10, LSCF())
    @test_throws DimensionMismatch EMAProblem(H, freq, varfrf = varH[:, :, 2:end])
end

# Errors correlated between the inputs, for an arbitrary covariance
function random_covariance(varH)
    no, ni, nf = size(varH)
    covH = zeros(ComplexF64, no, ni, ni, nf)
    for f in 1:nf, o in 1:no
        A = randn(ComplexF64, ni, ni) + 2ones(ni, ni)
        covH[o, :, :, f] .= varH[o, 1, f]*A*A'/tr(A*A')
    end

    return covH
end

@testset "Pole variance - Covariance between the inputs" begin
    freq = 5.:1.:60.
    extraction = ((prob, a...) -> reduce(vcat, poles2modal(poles_extraction(prob, a...))))
    for (alg, no, ni, args) in ((LSCF(), 2, 2, (8,)), (LSCF(), 1, 3, (8,)), (pLSCF(), 3, 2, (5,)), (pLSCF(), 2, 3, (5,)), (pLSCF(), 1, 2, (5,)))
        H, varH = noisy_frf(no, ni, freq)
        H .+= circular_noise(varH)
        covH = random_covariance(varH)
        prob = EMAProblem(H, freq, covfrf = covH)
        poles, varfn, varξn = poles_variance(prob, args..., alg, window_input = rect)

        # Var(Re Σ b_i δH_i) = Re(Σ b_i C_ij b_j*)/2, where b is obtained by central differences
        h = 1e-6*maximum(abs, H)
        b = zeros(ComplexF64, 2length(poles), size(H)...)
        for idx in CartesianIndices(H), (dir, c) in ((h, 1.), (1im*h, -1im))
            Hp, Hm = copy(H), copy(H)
            Hp[idx] += dir
            Hm[idx] -= dir
            b[:, idx] .+= c*(extraction(EMAProblem(Hp, freq), args..., alg) - extraction(EMAProblem(Hm, freq), args..., alg))/2h
        end
        ref = [sum(real(transpose(b[k, o, :, f])*covH[o, :, :, f]*conj(b[k, o, :, f]))/2 for o in 1:no, f in eachindex(freq)) for k in axes(b, 1)]
        @test varfn ≈ ref[1:length(poles)] rtol = 1e-4
        @test varξn ≈ ref[length(poles)+1:end] rtol = 1e-4
    end

    # Diagonal covariance: same result as with the variance
    H, varH = noisy_frf(2, 3, freq)
    diagonal(varH) = [i == j ? complex(varH[o, i, f]) : 0im for o in axes(varH, 1), i in axes(varH, 2), j in axes(varH, 2), f in axes(varH, 3)]
    for (args, kw) in (((8, LSCF()), (;)), ((5, pLSCF()), (;)), ((LSFit(),), (; pks_indices = [16, 38])), ((CircleFit(),), (; pks_indices = [16, 38])), ((PeakPicking(),), (; pks_indices = [16, 38])))
        a = poles_variance(EMAProblem(H, freq, varfrf = varH), args...; kw...)
        b = poles_variance(EMAProblem(H, freq, covfrf = diagonal(varH)), args...; kw...)
        @test isequal(a[1], b[1])
        @test all(isapprox.(a[2], b[2], rtol = 1e-8, nans = true)) && all(isapprox.(a[3], b[3], rtol = 1e-8, nans = true))
    end

    # Factor of the covariance: singular matrices, zero and infinite variances
    v = [1., 2im, -1.]
    C = zeros(ComplexF64, 4, 3, 3, 1)
    C[1, :, :, 1] = v*v'
    C[2, :, :, 1] = [1. 0. 0.5; 0. 0. 0.; 0.5 0. 1.]
    C[3, :, :, 1] = Diagonal([1., Inf, 2.])
    L = StructuralVibration.error_factor(EMAProblem(ones(ComplexF64, 4, 3, 1), [1.], covfrf = C./abs2(1.)))
    @test L[1, :, :, 1]*L[1, :, :, 1]' ≈ C[1, :, :, 1]
    @test L[2, :, :, 1]*L[2, :, :, 1]' ≈ C[2, :, :, 1]
    @test L[3, :, :, 1] ≈ Diagonal([1., Inf, √2])
    @test iszero(L[4, :, :, 1])
    C[1, 1, 2, 1] = C[1, 2, 1, 1] = 5.
    @test_throws ArgumentError StructuralVibration.error_factor(EMAProblem(ones(ComplexF64, 4, 3, 1), [1.], covfrf = C))

    # Definition of the problem: conversion to admittance and frequency range
    covH = random_covariance(varH)
    ω = reshape(2π*freq, 1, 1, 1, :)
    prob = EMAProblem(H, freq, covfrf = covH)
    proba = EMAProblem(-reshape(ω, 1, 1, :).^2 .*H, freq, frange = [10., 50.], quantity = Acceleration(), covfrf = ω.^4 .*covH)
    @test proba.covfrf ≈ covH[:, :, :, 6:46]
    @test prob.varfrf == [real(covH[o, i, i, f]) for o in 1:2, i in 1:3, f in eachindex(freq)]
    @test proba.varfrf ≈ prob.varfrf[:, :, 6:46]
    @test_throws ArgumentError EMAProblem(H, freq, varfrf = varH, covfrf = covH)
    @test_throws DimensionMismatch EMAProblem(H, freq, covfrf = covH[:, :, :, 2:end])
end

# Complete chain with two simultaneous inputs. The orders are the lowest ones for 2 modes: the poles in excess make the
# normal equations almost singular, so that the first-order propagation overestimates the variances for low noise levels.
@testset "Pole variance - Correlated inputs" begin
    fs, bs, nblocks = 128, 512, 20
    ms = [1. 0.8; 0.7 -1.; -0.4 0.6]
    freq = (0:bs÷2)*fs/bs
    H = solve(ModalFRFProblem(2π*[15., 28.], [0.03, 0.02], freq, ms, ms[1:2, :])).u
    nt = nblocks*bs
    ρ = 0.9
    methods = ((4, LSCF()), (2, pLSCF()))
    res = map(1:300) do _
        # Periodic response in each block: no leakage
        x = [1. 0.; ρ sqrt(1 - ρ^2)]*randn(2, nt)
        y = reduce(hcat, map(1:nblocks) do b
            X = rfft(x[:, (b - 1)*bs .+ (1:bs)], 2)
            irfft(stack(H[:, :, f]*X[:, f] for f in axes(X, 2)), bs, 2)
        end)
        y .+= 0.03std(y, dims = 2).*randn(size(y))

        Hest, f, coh = tfestimate(x, y, bs, rect, H1Est(MIMO()), fs = fs)
        Gxx = csd(x, x, bs, rect, fs = fs, overlap = 0.)[1]
        covH = frf_covariance(Hest, coh, Gxx, nblocks)
        varH = frf_variance(Hest, coh, Gxx, nblocks)

        map(methods) do m
            sols = map((EMAProblem(Hest, f, frange = [5., 40.], covfrf = covH), EMAProblem(Hest, f, frange = [5., 40.], varfrf = varH))) do prob
                poles, varfn, varξn = poles_variance(prob, m..., window_input = rect)
                fn, ξn = poles2modal(poles)
                idx = [argmin(abs.(fn .- f0)) for f0 in (15., 28.)]
                ([fn[idx]; ξn[idx]], [varfn[idx]; varξn[idx]])
            end
            (sols[1][1], sols[1][2], sols[2][2])
        end
    end

    for k in eachindex(methods)
        emp = var([r[k][1] for r in res])
        full, diagonal = mean(r[k][2] for r in res)./emp, mean(r[k][3] for r in res)./emp
        @test all(0.7 .< full .< 1.4)
        @test maximum(diagonal) > 2     # The covariance cannot be neglected
    end
end

# Complete chain, from the signals to the poles. The response is computed by circular convolution, so
# that the noise is the main source of error, and the variances are obtained from independent tests. The
# block size is chosen so that the leakage is negligible with the Hann window.
@testset "Pole variance - Different windows" begin
    # The input and the noise on the output are independent white noises, so that the FRF is only made of errors.
    # The relation is asymptotic: the number of averages must be large enough.
    bs = 256
    decay(n) = exponential(n, 0.05)
    short(n) = force(n, 0.1, 0.05)
    for (win_in, win_out) in ((hanning, hanning), (hanning, rect), (short, decay), (decay, hanning))
        corr = StructuralVibration.line_correlation(win_in, win_out, bs)
        δH = stack(tfestimate(randn(50bs), randn(50bs), bs, win_in, win_out, H1Est())[1][4:end] for _ in 1:2000)
        for l in 1:min(4, length(corr) - 1)
            emp = mean(δH[1+l:end, :].*conj.(δH[1:end-l, :]))/mean(abs2, δH)
            @test emp ≈ corr[l + 1] atol = 0.02
        end
    end
    @test maximum(abs ∘ imag, StructuralVibration.line_correlation(short, decay, bs)) > 0.1

    # Same expression as a double sum over the lines, with a Hermitian correlation matrix
    corr = StructuralVibration.line_correlation(short, decay, bs)
    nf, nl = 30, length(corr)
    b, σ = randn(ComplexF64, 2, 1, nf), rand(2, 1, nf)
    ρ(l) = abs(l) ≥ nl ? 0im : l ≥ 0 ? corr[l + 1] : conj(corr[1 - l])
    ref = sum(real(σ[i, 1, f]*σ[i, 1, g]*b[i, 1, f]*conj(b[i, 1, g])*ρ(f - g))/2 for i in 1:2, f in 1:nf, g in 1:nf)
    @test StructuralVibration.propagate_variance(1., b, zero(b), σ, corr) ≈ ref
end

@testset "Pole variance - Monte Carlo" begin
    fs, nblocks = 128, 20
    ms = [1. 0.8; 0.7 -1.]
    frf(f) = solve(ModalFRFProblem(2π*[15., 28.], [0.03, 0.02], f, ms, ms[1:1, :])).u[:, 1, :]

    for (win, overlap, bs) in ((rect, 0., 512), (hanning, 0.5, 2048))
        nt = nblocks*bs
        navg = effective_averages(nt, bs, win, overlap = overlap)
        H = frf((0:bs÷2)*fs/bs)
        Hr = frf((0:nt÷2)*fs/nt)

        res = map(1:300) do _
            if win === rect
                # Periodic response in each block: no leakage
                x = randn(1, nt)
                y = reduce(hcat, [circular_response(H, x[:, (b - 1)*bs .+ (1:bs)]) for b in 1:nblocks])
            else
                x = randn(1, nt)
                y = circular_response(Hr, x)
            end
            y .+= 0.5std(y)*randn(size(y))

            Hest, freq, coh = tfestimate(x, y, bs, win, H1Est(), fs = fs, overlap = overlap)
            prob = EMAProblem(Hest, freq, frange = [5., 40.], varfrf = frf_variance(Hest, coh, navg))
            poles, varfn, varξn = poles_variance(prob, 12, LSCF(), window_input = win)
            fn, ξn = poles2modal(poles)
            idx = [argmin(abs.(fn .- f0)) for f0 in (15., 28.)]

            ([fn[idx]; ξn[idx]], [varfn[idx]; varξn[idx]])
        end

        ratio = mean(last.(res))./var(first.(res))
        # Standard deviation of the empirical variance: sqrt(2/300) = 8 %
        @test all(0.7 .< ratio .< 1.4)
    end
end

@testset "Pole variance - LSCE" begin
    ms = [1. 0.8; 0.7 -1.; -0.4 0.6]
    fn, ξn = [15., 28.], [0.03, 0.02]
    exact = modal2poles(fn, ξn)
    closest(p) = [argmin(abs.(p .- p0)) for p0 in exact]
    frf(freq) = solve(ModalFRFProblem(2π*fn, ξn, freq, ms, ms[1:2, :])).u

    # The number of points of the inverse Fourier transform is an integer, which must not shift the natural frequencies
    for Δf in (0.1, 0.25, 0.3, 0.5), f0 in (1., 5.)
        freq = f0:Δf:40.
        p = poles_extraction(EMAProblem(frf(freq), freq), 8, LSCE())
        @test poles2modal(p[closest(p)])[1] ≈ fn rtol = 1e-5
    end

    for (Δf, order, noise) in ((0.25, 4, 1e-3), (0.25, 8, 5e-3), (0.1, 8, 1e-3))
        freq = 5.:Δf:40.
        H = frf(freq)
        varH = fill((noise*maximum(abs, H))^2, size(H))
        res = map(1:1000) do _
            prob = EMAProblem(H .+ circular_noise(varH), freq, varfrf = varH)
            poles, varfn, varξn = poles_variance(prob, order, LSCE(), window_input = rect)
            idx = closest(poles)
            (reduce(vcat, poles2modal(poles[idx])), [varfn[idx]; varξn[idx]])
        end
        ratio = mean(last.(res))./var(first.(res))
        @test all(0.8 .< ratio .< 1.4)
    end
end

## Sdof methods
# FRFs of a system with 2 modes
sdof_freq = 5.:0.1:40.
sdof_idx = [101, 231]
function sdof_frf(ms_m, ms_e)
    return solve(ModalFRFProblem(2π*[15., 28.], [0.03, 0.02], sdof_freq, ms_m, ms_e)).u
end

# Independent implementation of the half-bandwidth method, for one FRF and one peak
function half_bandwidth(H, freq, idx)
    Habs = abs.(H)
    Hc = Habs[idx]/√2
    l = findlast(<(Hc), Habs[1:idx])
    r = idx - 1 + findfirst(<(Hc), Habs[idx:end])
    crossing(i) = freq[i] + (Hc - Habs[i])/(Habs[i+1] - Habs[i])*(freq[i+1] - freq[i])

    return (crossing(r - 1)^2 - crossing(l)^2)/4freq[idx]^2
end

# Variance obtained by central differences w.r.t. the real and imaginary parts of each value of the FRFs
function fd_variance(fun, H, varH)
    h = 1e-7*maximum(abs, H)
    return sum(Iterators.product(eachindex(H), (h, 1im*h))) do (idx, dir)
        Hp, Hm = copy(H), copy(H)
        Hp[idx] += dir
        Hm[idx] -= dir
        abs2.((fun(Hp) .- fun(Hm))/2h)*varH[idx]/2
    end
end

@testset "Pole variance - Sdof - Finite differences" begin
    H = sdof_frf([1. 0.8; 0.7 1.], [1. 0.8])
    varH = 1e-6*mean(abs2, H)*(0.5 .+ rand(size(H)...))
    H .+= circular_noise(varH)
    kw = (window_input = rect, pks_indices = sdof_idx)

    # The frequency band used by LSFit changes with the FRFs
    for alg in (CircleFit(), LSFit())
        poles, varfn, varξn = poles_variance(EMAProblem(H, sdof_freq, varfrf = 1e-8varH), alg; kw...)
        ref = fd_variance(H, 1e-8varH) do X
            reduce(vcat, poles2modal(poles_extraction(EMAProblem(X, sdof_freq), alg, pks_indices = sdof_idx)))
        end
        @test varfn ≈ ref[1:2] rtol = 1e-3
        @test varξn ≈ ref[3:4] rtol = 1e-3
    end

    # PeakPicking: the half-power frequencies are continuous functions of the FRF
    H1, varH1 = H[1:1, :, :], varH[1:1, :, :]
    poles, varfn, varξn = poles_variance(EMAProblem(H1, sdof_freq, varfrf = varH1), PeakPicking(); kw...)
    @test poles2modal(poles)[2] ≈ [half_bandwidth(H1[1, 1, :], sdof_freq, i) for i in sdof_idx]
    ref = fd_variance(X -> [half_bandwidth(X[1, 1, :], sdof_freq, i) for i in sdof_idx], H1, varH1)
    @test varξn ≈ ref rtol = 1e-3
    @test varfn ≈ fill(0.1^2/12, 2) rtol = 1e-2
end

@testset "Pole variance - Sdof - Covariance between the inputs" begin
    H = sdof_frf([1. 0.8; 0.7 -1.], [1. 0.8; -0.4 0.6])
    covH = random_covariance(fill((1e-6*maximum(abs, H))^2, size(H)))
    b = zeros(ComplexF64, 4, size(H)...)
    params(H) = reduce(vcat, poles2modal(poles_extraction(EMAProblem(H, sdof_freq), CircleFit(), pks_indices = sdof_idx)))
    h = 1e-7*maximum(abs, H)
    for idx in CartesianIndices(H), (dir, c) in ((h, 1.), (1im*h, -1im))
        Hp, Hm = copy(H), copy(H)
        Hp[idx] += dir
        Hm[idx] -= dir
        b[:, idx] .+= c*(params(Hp) - params(Hm))/2h
    end
    ref = [sum(real(transpose(b[k, o, :, f])*covH[o, :, :, f]*conj(b[k, o, :, f]))/2 for o in 1:2, f in eachindex(sdof_freq)) for k in 1:4]
    _, varfn, varξn = poles_variance(EMAProblem(H, sdof_freq, covfrf = covH), CircleFit(), window_input = rect, pks_indices = sdof_idx)
    @test [varfn; varξn] ≈ ref rtol = 1e-3
    @test varξn ≈ ref[3:4] rtol = 1e-3
end

@testset "Pole variance - Sdof - Properties" begin
    H = sdof_frf([1. 0.8; 0.7 1.; 0.5 0.6], [1. 0.8; 0.5 0.3])
    varH = 1e-14*mean(abs2, H)*(0.5 .+ rand(size(H)...))
    ω = reshape(2π*sdof_freq, 1, 1, :)

    for alg in (PeakPicking(), CircleFit(), LSFit())
        poles, varfn, varξn = poles_variance(EMAProblem(H, sdof_freq, varfrf = varH), alg)
        @test poles == poles_extraction(EMAProblem(H, sdof_freq), alg)
        @test length(varfn) == length(varξn) == length(poles) == 2

        for prob in (EMAProblem(1e6H, sdof_freq, varfrf = 1e12varH),
                     EMAProblem(-ω.^2 .*H, sdof_freq, quantity = Acceleration(), varfrf = ω.^4 .*varH))
            _, vf, vξ = poles_variance(prob, alg)
            @test vf ≈ varfn rtol = 1e-6
            @test vξ ≈ varξn rtol = 1e-6
        end
        @test poles_variance(EMAProblem(H, sdof_freq, varfrf = 4varH), alg)[3] ≈ 4varξn

        # The sign of the residues has no influence
        _, vf, vξ = poles_variance(EMAProblem(-H, sdof_freq, varfrf = varH), alg)
        @test vf ≈ varfn
        @test vξ ≈ varξn

        # The variance is divided by the number of FRFs, and the flat ones are discarded
        H1, varH1 = H[1:1, 1:1, :], varH[1:1, 1:1, :]
        v1 = poles_variance(EMAProblem(H1, sdof_freq, varfrf = varH1), alg)[3]
        @test poles_variance(EMAProblem([H1; H1], sdof_freq, varfrf = [varH1; varH1]), alg)[3] ≈ v1/2
        flat = fill(1e-3*mean(H1), size(H1))
        H2, varH2 = [H1; flat], [varH1; varH1]
        v2 = poles_variance(EMAProblem(H2, sdof_freq, varfrf = varH2), alg, window_input = rect, pks_indices = sdof_idx)[3]
        if alg isa LSFit
            # The frequency band is defined by the average magnitude of all the FRFs, including the flat ones
            ref = fd_variance(X -> poles2modal(poles_extraction(EMAProblem(X, sdof_freq), alg, pks_indices = sdof_idx))[2], H2, varH2)
            @test v2 ≈ ref rtol = 1e-3
        else
            @test v2 ≈ poles_variance(EMAProblem(H1, sdof_freq, varfrf = varH1), alg, window_input = rect, pks_indices = sdof_idx)[3]
        end

        @test_throws ArgumentError poles_variance(EMAProblem(H, sdof_freq), alg)
    end
end

@testset "Pole variance - Sdof - Monte Carlo" begin
    H = sdof_frf([1. 0.8; 0.7 1.; 0.5 0.6], [1. 0.8])

    varH = fill(0.01^2*mean(abs2, H), size(H))

    for alg in (PeakPicking(), CircleFit(), LSFit())
        res = map(1:500) do _
            prob = EMAProblem(H .+ circular_noise(varH), sdof_freq, varfrf = varH)
            poles, varfn, varξn = poles_variance(prob, alg, window_input = rect, pks_indices = sdof_idx)
            (reduce(vcat, poles2modal(poles)), [varfn; varξn])
        end
        typical = [median(getindex.(last.(res), i)) for i in 1:4]
        ratio = sqrt.(typical./var(first.(res)))

        # The natural frequency given by PeakPicking is that of a line
        # With LSFit, the scatter of the second mode is mainly due to the selection of the frequency band
        @test all(0.8 .< ratio[alg isa PeakPicking ? (3:4) : (1:4)] .< 1.25)
        alg isa PeakPicking && @test all(first.(last.(res)) .≥ 0.1^2/12*(1 - 1e-10))
    end
end

# The poles must be a continuous function of the FRFs, even for errors much smaller than the frequency resolution
@testset "Pole variance - CircleFit - Points of the circle" begin
    # One mode: the interpolated FRF passes through the points of angles ±π/2, for any band around the peak
    circle_point = StructuralVibration.circle_point
    freq = 5.:0.25:40.
    H = solve(ModalFRFProblem(2π*[15.], [0.03], freq, [1.;;], [1.;;])).u[1, 1, :]
    idmax = argmax(abs.(H))
    for τ0 in (1, -1)
        (; f, τ, j, t) = circle_point(H, freq, idmax, τ0)
        h = (1 - t)*H[j] + t*H[j+1]
        @test τ == τ0
        @test freq[j] ≤ f ≤ freq[j+1]
        @test π + 2angle(h) ≈ τ0*π/2
        @test circle_point(H[idmax-6:idmax+6], freq[idmax-6:idmax+6], 7, τ0).f ≈ f
    end

    # Sensitivities, including when the band does not contain one or both points
    for lines in (idmax-6:idmax+6, idmax-1:idmax+6, idmax-6:idmax+1, idmax-1:idmax+1)
        params(X) = collect(StructuralVibration.sdof_sensitivity(CircleFit(), X, freq[lines], idmax - lines[1] + 1)[1:2])
        X = H[lines]
        _, _, df, dξ = StructuralVibration.sdof_sensitivity(CircleFit(), X, freq[lines], idmax - lines[1] + 1)
        h = 1e-6*maximum(abs, X)
        for i in eachindex(X), dir in (1, 1im)
            Xp, Xm = copy(X), copy(X)
            Xp[i] += h*dir
            Xm[i] -= h*dir
            @test (params(Xp) - params(Xm))/2h ≈ real([df[i], dξ[i]]*dir) atol = 1e-5*norm([df; dξ])
        end
    end
end

# The variances must be accurate for errors much smaller than the frequency resolution
@testset "Pole variance - Sdof - Low noise" begin
    ms = [1. 0.8; 0.7 -1.; -0.4 0.6]
    for (Δf, noise) in ((0.25, 1e-3), (0.25, 1e-4), (0.1, 1e-3)), alg in (CircleFit(), PeakPicking(), LSFit())
        freq = 5.:Δf:40.
        idx = [argmin(abs.(freq .- f)) for f in (15., 28.)]
        H = solve(ModalFRFProblem(2π*[15., 28.], [0.03, 0.02], freq, ms, ms[1:2, :])).u
        varH = fill((noise*maximum(abs, H))^2, size(H))
        res = map(1:1000) do _
            prob = EMAProblem(H .+ circular_noise(varH), freq, varfrf = varH)
            poles, varfn, varξn = poles_variance(prob, alg, window_input = rect, pks_indices = idx)
            (reduce(vcat, poles2modal(poles)), [varfn; varξn])
        end

        # Standard deviation of the empirical variance: sqrt(2/1000) = 4.5 %
        # The natural frequency given by PeakPicking is that of a line
        ratio = mean(last.(res))./var(first.(res))
        @test all(0.8 .< ratio[alg isa PeakPicking ? (3:4) : (1:4)] .< 1.25)
    end
end

# If the residues have the same sign, the poles given by LSFit strongly depend on the band, whose reference level is the
# minimum of a flat valley between the two modes
@testset "Pole variance - LSFit - Selection of the band" begin
    # Weights of the lines of the valley: probability of being the minimum
    weights(Hm, σm, idmin) = StructuralVibration.minimum_weights(Hm, σm, idmin, 1:length(Hm))
    valley, w = weights([1., 0., 0., 0., 1.], fill(1e-3, 5), 3)
    @test valley == 2:4
    @test w ≈ fill(1/3, 3) rtol = 1e-3
    @test weights([0., 0., 0.], fill(1., 3), 2)[2] ≈ fill(1/3, 3) rtol = 1e-3
    @test weights([1., 0., 1.], zeros(3), 2) == (2:2, [1.])
    Hm, σm = [0.5, 0., 0.3, 1.], [0.5, 0.4, 0.8, 0.3]
    emp = [count(==(i), argmin(Hm .+ σm.*randn(4)) for _ in 1:10^5)/10^5 for i in 1:4]
    @test weights(Hm, σm, 2)[2] ≈ emp atol = 0.01

    ms = [1. 0.8; 0.7 1.; 0.5 0.6]
    for (Δf, noise) in ((0.25, 3e-3), (0.25, 1e-3), (0.25, 1e-4), (0.1, 1e-3))
        freq = 5.:Δf:40.
        idx = [argmin(abs.(freq .- f)) for f in (15., 28.)]
        H = solve(ModalFRFProblem(2π*[15., 28.], [0.03, 0.02], freq, ms, ms[1:1, :])).u
        varH = fill((noise*maximum(abs, H))^2, size(H))
        res = map(1:1000) do _
            prob = EMAProblem(H .+ circular_noise(varH), freq, varfrf = varH)
            poles, varfn, varξn = poles_variance(prob, LSFit(), window_input = rect, pks_indices = idx)
            (reduce(vcat, poles2modal(poles)), [varfn; varξn])
        end
        ratio = mean(last.(res))./var(first.(res))
        @test all(0.8 .< ratio .< 1.25)
    end
end
