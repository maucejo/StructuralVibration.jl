using StructuralVibration, Test, Random

# The amplitude F may be an integer or a floating-point number: the signal must be the same
const EXCITATIONS = [
    "Rectangle" => F -> Rectangle(F, 0.1, 0.5),
    "Triangle" => F -> Triangle(F, 0.1, 0.5),
    "Hammer" => F -> Hammer(F, 0.1, 8.7, 6e-3),
    "SmoothRect" => F -> SmoothRect(F, 0.1, 0.5, 0.1),
    "SineWave" => F -> SineWave(F, 0.1, 0.5, 10.),
    "HalfSine" => F -> HalfSine(F, 0.1, 0.5),
    "HaverSine" => F -> HaverSine(F, 0.1, 0.5),
    "SweptSine" => F -> SweptSine(F, 0.1, 0.5, 5., 50.),
    "GaussianPulse" => F -> GaussianPulse(F, 0.1, 0.5, 10.),
    "ColoredNoise" => F -> ColoredNoise(F, 0.1, 0.5, 0.2)
]

function seeded_excitation(type, t)
    Random.seed!(1)
    return excitation(type, t)
end

@testset "Excitation - Type of the amplitude" begin
    t = 0.:1e-3:1.

    @testset "$name" for (name, exc) in EXCITATIONS
        for F in (1, 3)
            Fint = seeded_excitation(exc(F), t)
            Ffloat = seeded_excitation(exc(float(F)), t)

            @test eltype(Fint) == Float64
            @test Fint == Ffloat
            @test any(!iszero, Fint)
        end

        # Other types of amplitude and time vectors
        @test eltype(excitation(exc(1//2), t)) == Float64
        @test seeded_excitation(exc(1), collect(t)) ≈ seeded_excitation(exc(1), t)    # Ranges are computed with an extended precision
        @test eltype(excitation(exc(1f0), Float32.(t))) == Float32
        @test eltype(excitation(exc(1f0), t)) == Float64
    end
end

@testset "Excitation - Analytical values with an integer amplitude" begin
    t = 0.:1e-3:1.
    tc = t .- 0.1
    on = 101:601

    @test excitation(HalfSine(2, 0.1, 0.5), t)[on] ≈ @.(2sin(2π*tc[on])) atol = 1e-12
    @test excitation(HaverSine(2, 0.1, 0.5), t)[on] ≈ @.(1 - cos(4π*tc[on]))
    @test excitation(Triangle(2, 0.1, 0.5), t)[on] ≈ @.(2(1 - abs(tc[on] - 0.25)/0.25)) atol = 1e-12

    # The maximum of the hammer impact is F, at t = tstart + pθ
    Fh = excitation(Hammer(2, 0.1, 5, 0.01), t)
    @test maximum(Fh) ≈ 2.
    @test argmax(Fh) == 151

    # Silence outside the excitation
    for exc in (HalfSine(2, 0.1, 0.5), HaverSine(2, 0.1, 0.5), Triangle(2, 0.1, 0.5), SmoothRect(2, 0.1, 0.5, 0.1))
        F = excitation(exc, t)
        @test all(iszero, F[1:100]) && all(iszero, F[602:end])
    end
end

@testset "Excitation - Burst random" begin
    fs = 1024
    n = 1000                    # Samples per period
    np = 50                     # Number of periods
    t = (0:np*n-1)/fs
    period = n/fs

    for ratio in (0.3, 0.5, 1.)
        exc = BurstRandom(2., 0., np*period, 0.5; period, ratio)
        F = reshape(excitation(exc, t, rng = MersenneTwister(1)), n, np)
        na = round(Int, ratio*n)

        # Exact zeros between the bursts
        @test all(iszero, F[na+1:end, :])
        @test count(!iszero, F) == na*np

        # Mean and standard deviation of the active part: 5 standard errors
        x = vec(F[1:na, :])
        @test sum(x)/length(x) ≈ 2. atol = 5*0.5/sqrt(length(x))
        @test sqrt(sum(abs2, x .- 2.)/length(x)) ≈ 0.5 rtol = 5/sqrt(2length(x))

        # A new signal is drawn for each burst
        @test allunique(eachcol(F[1:na, :]))
    end
end

@testset "Excitation - Periodic random" begin
    fs = 1024
    n = 1000
    np, nd = 3, 20              # Periods per draw, number of draws
    t = (0:np*nd*n-1)/fs
    period = n/fs
    freq = (0:n÷2)*fs/n

    # DFT of one period, without FFTW
    dft(x, k) = sum(x[j]*cispi(-2*mod(k*(j - 1), n)/n) for j in eachindex(x))

    for color in (:white, :pink, :blue), frange in (Float64[], [50., 200.])
        exc = PeriodicRandom(2., 0., np*nd*period, 0.5; period, nperiods = np, color, frange)
        F = reshape(excitation(exc, t, rng = MersenneTwister(1)), n, np, nd)

        # Strict periodicity, and different draws
        @test F[:, 1, :] == F[:, 2, :] == F[:, 3, :]
        @test allunique(eachcol(F[:, 1, :]))

        # The number of independent values of a draw is lower than n, because of the color and the frequency range: sum(S)²/sum(S²), S: PSD
        S = color == :white ? one.(freq) : color == :pink ? 1 ./max.(freq, freq[2]) : freq
        S = isempty(frange) ? S : S.*(frange[1] .≤ freq .≤ frange[2])
        nind = 2nd*sum(S)^2/sum(abs2, S)
        x = vec(F[:, 1, :]) .- 2.
        @test sqrt(sum(abs2, x)/length(x)) ≈ 0.5 rtol = 5/sqrt(2nind)

        if !isempty(frange)
            # No component outside the frequency range, hence an exact mean
            @test sum(x)/length(x) ≈ 0. atol = 1e-12
            for k in (0, 1, 10, 48, 196, 300, 500)
                @test abs(dft(F[:, 1, 1] .- 2., k)) < 1e-9
            end
            @test all(k -> abs(dft(F[:, 1, 1], k)) > 1e-3, (49, 100, 195))
        end
    end

    # Color: ratio of the mean powers in the bands 50-100 Hz and 200-400 Hz, for a PSD proportional to 1/f (2/n lines per band)
    F = reshape(excitation(PeriodicRandom(0., 0., np*nd*period; period, nperiods = np, color = :pink), t, rng = MersenneTwister(1)), n, np, nd)
    band(f1, f2) = findall(f -> f1 ≤ f < f2, freq) .- 1
    P(ks) = sum(abs2(dft(F[:, 1, d], k)) for d in 1:nd, k in ks)/sum(1/freq[k + 1] for k in ks)
    k1, k2 = band(50, 100), band(200, 400)
    @test P(k1)/P(k2) ≈ 1. rtol = 5*sqrt(1/(nd*length(k1)) + 1/(nd*length(k2)))
end

@testset "Excitation - Random signals" begin
    Δt = 1e-3
    t = 0.:Δt:10.
    period = 0.5

    types = [
        ColoredNoise(1., 0., 10.),
        ColoredNoise(1., 0., 10., color = :white),
        BurstRandom(1., 1., 5.; period),
        PeriodicRandom(1., 1., 5.; period),
        PseudoRandom(1., 1., 5.; period),
        PseudoRandom(1., 1., 5.; period, nperiods = 3)
    ]
    for exc in types
        # Reproducibility
        F = excitation(exc, t, rng = MersenneTwister(3))
        @test F == excitation(exc, t, rng = MersenneTwister(3))
        rng = MersenneTwister(3)
        @test F == excitation(exc, t; rng) != excitation(exc, t; rng)

        # Global generator by default
        Random.seed!(3)
        G = excitation(exc, t)
        Random.seed!(3)
        @test G == excitation(exc, t)

        @test eltype(@inferred excitation(exc, t)) == Float64
    end

    # Time support: tstart ≤ t < tstart + duration, i.e. 10 whole periods here
    for exc in types[3:6]
        F = excitation(exc, t)
        @test all(iszero, F[1:1000]) && !iszero(F[1001])
        @test all(iszero, F[6001:end])
    end
    @test all(!iszero(excitation(exc, t)[6000]) for exc in types[4:6])

    # The last sample is excited if the signal lasts until the end of t, whatever the definition of the duration
    tb = (0:999)*Δt
    for duration in (tb[end], 1., 2.)
        F = excitation(PeriodicRandom(0., 0., duration; period), tb)
        @test F[1:500] == F[501:1000] && !iszero(F[end])
    end

    # No excited sample
    @test all(iszero, excitation(PeriodicRandom(1., 20., 5.; period), t))
    @test all(iszero, excitation(PeriodicRandom(1., -20., 5.; period), t))

    # Types of the amplitude and of the time vector
    for exc in (BurstRandom, PeriodicRandom, PseudoRandom)
        ex(F, σ) = exc(F, 0., 10., σ; period)
        @test excitation(ex(1, 1), t, rng = MersenneTwister(1)) == excitation(ex(1., 1.), t, rng = MersenneTwister(1))
        @test eltype(excitation(ex(1f0, 1f0), Float32.(t))) == Float32
    end

    # Invalid parameters
    for exc in (BurstRandom, PeriodicRandom, PseudoRandom)
        @test_throws ArgumentError excitation(exc(0., 0., 10., period = 0.5004), t)
        @test_throws ArgumentError excitation(exc(0., 0., 10., period = Δt), t)
        @test_throws ArgumentError excitation(exc(0., 0., 10.; period, color = :red), t)
        @test_throws ArgumentError excitation(exc(0., 0., 10.; period, frange = [100.1, 100.9]), t)
        @test_throws ArgumentError exc(0., 0., 10., period = 0.)
        @test_throws ArgumentError exc(0., 0., 10., -1.; period)
        @test_throws ArgumentError exc(0., 0., 10.; period, frange = [20., 10.])
        @test_throws ArgumentError exc(0., 0., 10.; period, frange = [20.])
    end
    @test_throws ArgumentError BurstRandom(0., 0., 10.; period, ratio = 0.)
    @test_throws ArgumentError BurstRandom(0., 0., 10.; period, ratio = 1.1)
    @test_throws ArgumentError PeriodicRandom(0., 0., 10.; period, nperiods = 0)
    @test_throws ArgumentError PseudoRandom(0., 0., 10.; period, nperiods = 0)
end

@testset "Excitation - Pseudorandom" begin
    fs = 1024
    np = 6
    seeded(exc, t) = excitation(exc, t, rng = MersenneTwister(1))

    # DFT of one period, without FFTW
    dft(x, k) = sum(x[j]*cispi(-2*mod(k*(j - 1), length(x))/length(x)) for j in eachindex(x))

    # Even and odd numbers of samples per period
    for n in (500, 501)
        t = (0:np*n-1)/fs
        period = n/fs
        freq = (0:n÷2)*fs/n

        # The same period is repeated. The deviation from the mean is exact, since the amplitude is not random
        F = reshape(seeded(PseudoRandom(2., 0., np*period, 0.5; period), t), n, np)
        @test all(==(F[:, 1]), eachcol(F))
        @test sum(abs2, F[:, 1] .- 2.)/n ≈ 0.5^2

        # Constant amplitude, random phase
        X = [dft(F[:, 1] .- 2., k) for k in 0:n÷2]
        @test abs.(X) ≈ fill(0.5*sqrt(n), length(X))
        φ = angle.(X[2:200])
        @test abs(sum(cis, φ))/length(φ) < 4/sqrt(length(φ))

        # New phases every 2 periods, with the same amplitude
        F = reshape(seeded(PseudoRandom(2., 0., np*period, 0.5; period, nperiods = 2), t), n, 2, np÷2)
        @test F[:, 1, :] == F[:, 2, :]
        @test allunique(eachcol(F[:, 1, :]))
        @test abs(dft(F[:, 1, 1], 10)) ≈ abs(dft(F[:, 1, 2], 10))

        # Frequency range and color: PSD proportional to 1/f
        F = seeded(PseudoRandom(2., 0., np*period, 0.5; period, color = :pink, frange = [50., 200.]), t)[1:n] .- 2.
        X = [abs(dft(F, k)) for k in 0:n÷2]
        inside = 50. .≤ freq .≤ 200.
        @test all(<(1e-9), X[.!inside])
        @test all(≈(X[inside][1]^2*freq[inside][1]), @. X[inside]^2*freq[inside])
        @test sum(F)/n ≈ 0. atol = 1e-12
        @test sum(abs2, F)/n ≈ 0.5^2
    end
end
