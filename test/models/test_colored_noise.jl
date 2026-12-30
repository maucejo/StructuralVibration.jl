using StructuralVibration, Random, Statistics, Test

@testset "Colored noise" begin
    fs = 4096
    t = (0:2^18 - 1)/fs
    σ = 2.

    # Slope of the PSD [dB/octave], by linear regression. The standard error is about 0.01 dB/octave here.
    function slope(x, fmin, fmax)
        pxx, freq = welch(x, 1024, fs = fs)
        idx = findall(fmin .≤ freq .≤ fmax)

        return ([ones(length(idx)) log2.(freq[idx])]\to_dB(pxx[idx], type = :power))[2]
    end

    for (color, ref) in ((:white, 0.), (:pink, -3.), (:blue, 3.), (:brown, -6.), (:purple, 6.))
        noise = ColoredNoise(0., 0., t[end] + 1., σ; color)
        x = excitation(noise, t, rng = MersenneTwister(1))
        @test slope(x, 60., 1500.) ≈ ref atol = 0.1
        @test std(x) ≈ σ rtol = 1e-2

        # Same slope in the passband of the filter
        noise = ColoredNoise(0., 0., t[end] + 1., σ; color, frange = [20., 1800.])
        @test slope(excitation(noise, t, rng = MersenneTwister(1)), 60., 1000.) ≈ ref atol = 0.1

        # The filter changes neither the standard deviation nor the mean value
        for frange in ([50., 1000.], [50., fs], [0., 1000.])
            x = excitation(ColoredNoise(5., 0., t[end] + 1., σ; color, frange), t, rng = MersenneTwister(1))
            @test std(x) ≈ σ rtol = 1e-2
            @test mean(x) ≈ 5. atol = 0.1
        end

        # Additive noise
        s = sin.(2π*5t)
        y = acn(s, 10., fs, color)
        @test slope(y - s, 60., 1500.) ≈ ref atol = 0.1
        @test 10log10(sum(abs2, s)/sum(abs2, y - s)) ≈ 10. atol = 0.1

        # The SNR takes the filter into account, for each channel
        y = acn([s'; 3s'], 10., fs, color, frange = [50., 1000.])
        for (si, yi) in zip((s, 3s), eachrow(y))
            @test 10log10(sum(abs2, si)/sum(abs2, yi - si)) ≈ 10. atol = 0.1
        end
    end

    @test_throws ArgumentError excitation(ColoredNoise(0., 0., 1., color = :green), t)
end
