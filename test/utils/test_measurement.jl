using StructuralVibration, Random, Statistics, Test
import StructuralVibration as SV

Random.seed!(1)

relative_error(r) = abs.(r.H .- r.H_exact)./abs.(r.H_exact)
setup(; kw...) = SV.MeasurementSetup(; kw...)
coverage(r) = mean(r.lower .≤ abs.(r.H_exact) .≤ r.upper)

@testset "Measurement - Ideal chain" begin
    # Exact accelerance of the 2-DOF system: inverse of the dynamic stiffness of two masses of 1 kg, connected to the
    # ground by the same spring k, and to each other by a spring kc
    fn, ξ = [20., 60.], 0.02
    ω1, ω2 = 2π*fn
    k, kc = ω1^2, (ω2^2 - ω1^2)/2
    c, cc = 2ξ*ω1, ξ*(ω2 - ω1)
    for f in (3., 20., 45., 90.)
        ω = 2π*f
        Z = [k + kc -kc; -kc k + kc] - ω^2*[1. 0.; 0. 1.] + im*ω*[c + cc -cc; -cc c + cc]
        @test SV.driving_point_accelerance(fn, ξ, [f])[1] ≈ -ω^2*inv(Z)[1, 1]
    end

    # Without leakage or noise, the FRF is equal to the exact one, apart from the residual aliasing. The components at
    # fa = k fs ± f are attenuated by the filter with respect to that at f by a factor b, and folded onto it in the force and in
    # the response. To the first order, the relative error is thus at most Σ b(1 + |H(fa)/H(f)|), if the amplitudes of the force
    # are uniform
    fs, fc = 256, 64.
    gain(f) = 1/sqrt(1 + (f/fc)^16)
    r = SV.simulate_measurement(setup(; fn, ξ, excitation = PseudoRandom, filter = ButterworthFilter(fc), nbits = 32))
    bound = zero(r.freq)
    for k in 1:3, fa in (k*fs .- r.freq, k*fs .+ r.freq)
        @. bound += gain(fa)/gain(r.freq)*(1 + abs($(SV.driving_point_accelerance(fn, ξ, fa))/r.H_exact))
    end
    band = r.freq .≥ 5
    @test all((relative_error(r) .≤ 1.05bound .+ 1e-4)[band])
    @test maximum(bound[5 .≤ r.freq .≤ fc]) < 2e-3

    # The linear-phase filter removes the aliasing, but slightly anticipates the response
    for excitation in (PeriodicRandom, PseudoRandom)
        r = SV.simulate_measurement(setup(; fn, ξ, excitation, nbits = 32))
        @test r.H ≈ r.H_exact rtol = 0.01
        @test minimum(r.coh[band]) > 0.95
        @test r.navg ≈ 20
        @test r.overload == (false, false)
    end

    # Dimensions, and effective number of averages with overlap
    r = SV.simulate_measurement(setup(excitation = ColoredNoise, window = hanning, overlap = 0.5, bs = 512, navg = 10))
    @test length(r.t) == length(r.force) == length(r.acc) == 512
    @test length(r.freq) == length(r.H) == length(r.coh) == length(r.lower) == length(r.upper) == length(r.H_exact)
    @test r.freq[1] ≈ 0.5
    @test 10 < r.navg < 20

    # All the estimators
    for estimator in (H1Est(), H2Est(), H3Est(), HvEst(), HsEst())
        @test median(relative_error(SV.simulate_measurement(setup(; estimator)))) < 0.01
    end
end

@testset "Measurement - Intervals" begin
    # Noise on the acceleration only: 95 % of the intervals contain the exact value. The standard deviation of the rate is about 1 %
    # The lines where the accelerance is lower than the noise are discarded (see `frf_interval`)
    r = SV.simulate_measurement(setup(acc_noise = 0.1, bs = 4096))
    high = r.coh .> 0.5
    @test mean((r.lower .≤ abs.(r.H_exact) .≤ r.upper)[high]) ≈ 0.95 atol = 0.03
end

@testset "Measurement - Scenarios" begin
    scenarios = Dict(name => setup for (name, setup, _) in SV.measurement_scenarios())
    modified(s; kw...) = SV.MeasurementSetup(; (name => getfield(s, name) for name in fieldnames(typeof(s)))..., kw...)
    run(s; kw...) = SV.simulate_measurement(modified(s; kw...))
    peak(r, f) = argmin(abs.(r.freq .- f))

    r = run(scenarios["Reference"])
    @test median(relative_error(r)) < 0.01

    # Leakage: underestimated peak and low coherence at the resonance. A periodic random excitation is
    # not sufficient if the transient response lasts longer than one block: the block size must also be increased
    s = scenarios["Leakage"]
    r = run(s)
    i = peak(r, s.fn[1])
    @test abs(r.H[i]) < 0.9abs(r.H_exact[i])
    @test r.coh[i] < 0.9
    r = run(s, excitation = PeriodicRandom)
    @test relative_error(r)[i] > 0.05
    r = run(s, excitation = PeriodicRandom, bs = 4096)
    @test relative_error(r)[peak(r, s.fn[1])] < 0.01

    # Aliasing: peak at fs - f2, to within the half-bandwidth of the mode. It is corrected by the filter
    s = scenarios["Aliasing"]
    r = run(s, navg = 100)
    band = 40 .< r.freq .< 80
    @test r.freq[band][argmax(abs.(r.H[band]))] ≈ s.fs - s.fn[2] atol = s.ξ*s.fn[2]
    r = run(s, filter = LinearPhaseFilter())
    @test median(relative_error(r)) < 0.01

    # Overload, corrected by a wider range
    s = scenarios["Overload"]
    r = run(s)
    @test r.overload == (true, true)
    @test maximum(abs, r.acc) ≤ r.limits[2]*(1 + 1e-12)
    @test coverage(r) < 0.8
    r = run(s, range = 10.)
    @test r.overload == (false, false)
    @test median(relative_error(r)) < 0.01

    # Quantization, corrected by a narrower range
    s = scenarios["Quantization"]
    r = run(s)
    @test median(r.coh) < 0.9
    @test median(run(s, range = 0.1).coh) > 0.99

    # Noise on the input: theoretical bias of H1, equal to Gxx/(Gxx + Gnn). H2 is unbiased
    s = scenarios["Input noise"]
    Gxx = s.force^2/(s.oversampling*s.fs/2)
    ratio(r) = median(abs.(r.H)./abs.(r.H_exact))
    @test ratio(run(s)) ≈ Gxx/(Gxx + s.force_noise^2) rtol = 0.05
    @test ratio(run(s, estimator = H2Est())) ≈ 1 rtol = 0.05

    # Frequencies proportional to the sampling rate
    @test all(maximum(s2.fn) ≈ 4maximum(s1.fn) for ((_, s1, _), (_, s2, _)) in zip(SV.measurement_scenarios(256), SV.measurement_scenarios(1024)))
end
