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
    for (alg, no, ni, order) in ((LSCF(), 2, 2, 8), (LSCF(), 1, 1, 7), (pLSCF(), 3, 2, 5), (pLSCF(), 2, 3, 5))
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
    @test_throws ArgumentError poles_variance(prob, 10, LSCE())
    @test_throws DimensionMismatch EMAProblem(H, freq, varfrf = varH[:, :, 2:end])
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

## Sdof methods
# FRFs of a system with 2 modes
sdof_freq = 5.:0.1:40.
sdof_idx = [101, 231]
function sdof_frf(ms_m, ms_e)
    return solve(ModalFRFProblem(2π*[15., 28.], [0.03, 0.02], sdof_freq, ms_m, ms_e)).u
end

# Half-bandwidth method without the discretization of the half-power frequencies, for one FRF and one peak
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

    # The variance is small enough for the frequency band around the peaks to remain the same
    for alg in (CircleFit(), LSFit())
        poles, varfn, varξn = poles_variance(EMAProblem(H, sdof_freq, varfrf = 1e-8varH), alg; kw...)
        ref = fd_variance(H, 1e-8varH) do X
            reduce(vcat, poles2modal(poles_extraction(EMAProblem(X, sdof_freq), alg, pks_indices = sdof_idx)))
        end
        @test varfn ≈ ref[1:2] rtol = 1e-3
        @test varξn ≈ ref[3:4] rtol = 1e-3
    end

    # PeakPicking: the discretization of the half-power frequencies has a small influence on the sensitivities
    H1, varH1 = H[1:1, :, :], varH[1:1, :, :]
    _, varfn, varξn = poles_variance(EMAProblem(H1, sdof_freq, varfrf = varH1), PeakPicking(); kw...)
    ref = fd_variance(X -> [half_bandwidth(X[1, 1, :], sdof_freq, i) for i in sdof_idx], H1, varH1)
    @test varξn ≈ ref rtol = 0.05
    @test varfn ≈ fill(0.1^2/12, 2) rtol = 1e-2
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
        @test poles_variance(EMAProblem([H1; flat], sdof_freq, varfrf = [varH1; varH1]), alg, pks_indices = sdof_idx)[3] ≈
              poles_variance(EMAProblem(H1, sdof_freq, varfrf = varH1), alg, pks_indices = sdof_idx)[3]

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
        # With LSFit, the scatter of the second mode is mainly due to the selection of the frequency band (the ratio is
        # 0.35 if it is neglected). This effect is estimated in an approximate and conservative way.
        upper = alg isa LSFit ? 1.5 : 1.25
        @test all(0.8 .< ratio[alg isa PeakPicking ? (3:4) : (1:4)] .< upper)
        alg isa PeakPicking && @test all(first.(last.(res)) .≥ 0.1^2/12*(1 - 1e-10))
    end
end
