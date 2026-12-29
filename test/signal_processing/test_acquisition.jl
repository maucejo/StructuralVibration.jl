using StructuralVibration, Random, Statistics, Test

# Ideal acquisition system, with neither filter nor converter
ideal(fs; kw...) = AcquisitionSystem(fs; filter = NoFilter(), range = Inf, kw...)

# Complex amplitude of a sine wave of frequency f, such that x(t) = Re(A exp(iωt)), by least squares
function sine_amplitude(x, t, f)
    a, b = [cospi.(2f*t) -sinpi.(2f*t)]\x
    return complex(a, b)
end

@testset "Acquisition - Ideal chain" begin
    Random.seed!(1)
    fs = 1000.
    t = 2 .+ (0:4999)/fs
    x = randn(3, length(t))

    data = acquire(x, t, Sensor(sensitivity = 0.01), ideal(fs))
    @test data.signals ≈ x
    @test data.t ≈ t
    @test !any(data.overload)

    # Integer decimation, and single channel
    data = acquire(x[1, :], t, Sensor(), ideal(fs/4))
    @test data.signals ≈ x[1:1, 1:4:end]
    @test data.t ≈ t[1:4:end]

    # Calibration error
    @test acquire(x, t, Sensor(gain_error = 0.05), ideal(fs)).signals ≈ 1.05x
end

@testset "Acquisition - Frequency responses" begin
    fsim, fs = 20000., 5000.
    t = (0:1/fsim:4)
    steady(data) = (idx = data.t .> 2; (data.signals[1, idx], data.t[idx]))
    response(sensor, daq, f) = sine_amplitude(steady(acquire(cospi.(2f*t), t, sensor, daq))..., f)

    for f in (3., 40., 700.)
        # High-pass filter and resonance: definitions from the time constant and from the sdof system
        H = 1/(1 + 2/(1im*f))/(1 - (f/2000)^2 + 2im*0.03*f/2000)
        @test response(Sensor(fmin = 2., fres = 2000., ξres = 0.03), ideal(fs), f) ≈ H rtol = 1e-3

        # Magnitude of a Butterworth filter. Its phase is that of a delay at low frequencies.
        H = response(Sensor(), ideal(fs, ), f)
        @test H ≈ 1 rtol = 1e-6
        Hb = response(Sensor(), AcquisitionSystem(fs, filter = ButterworthFilter(600., 4), range = Inf), f)
        @test abs(Hb) ≈ 1/√(1 + (f/600)^8) rtol = 1e-3
        @test imag(Hb) < 0 || f > 600
        @test response(Sensor(), AcquisitionSystem(fs, range = Inf), f) ≈ 1 rtol = 1e-3
    end

    # Phase of a Butterworth filter of order 2: H = 1/(1 - r² + i√2 r)
    r = 0.5
    @test response(Sensor(), AcquisitionSystem(fs, filter = ButterworthFilter(600., 2), range = Inf), 600r) ≈ 1/(1 - r^2 + 1im*√2*r) rtol = 1e-3

    # Aliasing: a component at fs - 300 Hz appears at 300 Hz, unless it is filtered
    x = cospi.(2(fs - 300)*t)
    @test abs(sine_amplitude(steady(acquire(x, t, Sensor(), ideal(fs)))..., 300.)) ≈ 1 rtol = 1e-6
    @test abs(sine_amplitude(steady(acquire(x, t, Sensor(), AcquisitionSystem(fs)))..., 300.)) < 1e-4
end

@testset "Acquisition - Sampling instants" begin
    fsim, fs = 8000., 2000.
    t = 0:1/fsim:2
    f = 200.
    x = cospi.(2f*t)
    X = [x x]'

    # Delay of the second channel, which is not a multiple of the time step
    τ = 1.234e-4
    data = acquire(X, t, Sensor(), ideal(fs, delay = [0., τ]))
    idx = 0.1 .< data.t .< 1.9
    @test data.signals[1, :] ≈ x[1:4:end]
    @test data.signals[2, idx] ≈ cospi.(2f*(data.t[idx] .- τ)) atol = 1e-4

    # Clock error, and sampling rate that is not a divider of the simulated one
    ϵ = 1e-4
    data = acquire(X, t, Sensor(), ideal(1700., clock_error = [0., ϵ]))
    idx = 0.1 .< data.t .< 1.9
    @test data.signals[1, idx] ≈ cospi.(2f*data.t[idx]) atol = 1e-4
    @test data.signals[2, idx] ≈ cospi.(2f*data.t[idx]/(1 + ϵ)) atol = 1e-4
    @test maximum(data.t)/(1 - ϵ) ≤ 2.001

    # The interpolation error remains small up to 80 % of the Nyquist frequency
    xh = cospi.(2*0.8*fsim/2*t)
    data = acquire(xh, t, Sensor(), ideal(fs, delay = τ))
    idx = 0.1 .< data.t .< 1.9
    @test data.signals[1, idx] ≈ cospi.(0.8fsim*(data.t[idx] .- τ)) atol = 1e-3

    # Jitter: the variance of the error is that of the derivative of the signal multiplied by the jitter
    σ = 1e-5
    data = acquire(x, t, Sensor(), ideal(fs, jitter = σ))
    idx = 0.1 .< data.t .< 1.9
    @test std(data.signals[1, idx] - cospi.(2f*data.t[idx])) ≈ 2π*f*σ/√2 rtol = 0.1
end

@testset "Acquisition - Noise" begin
    # The spectral density does not depend on the sampling rates
    for fsim in (4096., 16384.)
        t = 0:1/fsim:60
        data = acquire(zeros(length(t)), t, Sensor(noise = 2e-3, sensitivity = 0.1), AcquisitionSystem(2048.))
        S, f = welch(data.signals[1, :], 1024, fs = 2048)
        @test mean(S[20 .< f .< 700]) ≈ (2e-3)^2 rtol = 0.05
    end

    # The generator is reset by default
    t = 0:1e-3:1
    f(; kw...) = acquire(zeros(2, length(t)), t, Sensor(noise = 1.), ideal(1000.); kw...).signals
    @test f() == f()
    @test f(rst = false) != f(rst = false)
    @test abs(cor(f()[1, :], f()[2, :])) < 0.2
end

@testset "Acquisition - Converter" begin
    fs = 1000.
    t = 0:1/fs:20
    x = sin.(2π*12.3456*t)
    converter(; kw...) = AcquisitionSystem(fs; filter = NoFilter(), kw...)

    for nbits in (8, 12)
        # The sensitivity is such that the full scale is used. The theoretical SNR is 6.02 N + 1.76 dB.
        data = acquire(x, t, Sensor(sensitivity = 5*(1 - 2.0^(1-nbits))), converter(range = 5., nbits = nbits))
        err = data.signals[1, :] - x
        @test 10log10(var(x)/var(err)) ≈ 6.02nbits + 1.76 atol = 0.3
        @test maximum(abs, err) ≤ only(data.resolution)/2*(1 + 1e-8)
        @test !only(data.overload)
    end

    # Saturation of the converter at 0.5 V, i.e. 5 units
    data = acquire([10x x]', t, Sensor(sensitivity = 0.1), converter(range = 0.5, nbits = 16))
    @test data.overload == [true, false]
    @test maximum(abs, data.signals[1, :]) ≈ 5 rtol = 1e-4

    # Saturation of the sensor
    data = acquire(10x, t, Sensor(range = 4.), ideal(fs))
    @test data.overload == [true]
    @test data.signals[1, :] ≈ clamp.(10x, -4, 4)
end

@testset "Acquisition - Consistency" begin
    # Independence from the unit of the signal
    Random.seed!(2)
    t = 0:1e-4:1
    x = randn(length(t))
    daq = AcquisitionSystem(2500., nbits = 16, delay = 1e-4, jitter = 1e-6)
    ref = acquire(x, t, Sensor(noise = 1e-3, fmin = 1., fres = 4000., range = 3.), daq)
    data = acquire(1e3x, t, Sensor(noise = 1., fmin = 1., fres = 4000., range = 3e3, sensitivity = 1e-3), daq)
    @test data.signals ≈ 1e3ref.signals
    @test data.resolution ≈ 1e3ref.resolution

    @test_throws DimensionMismatch acquire(x, t[1:end-1], Sensor(), daq)
    @test_throws DimensionMismatch acquire([x x]', t, [Sensor()], daq)
    @test_throws DimensionMismatch acquire([x x]', t, Sensor(), AcquisitionSystem(2500., delay = zeros(3)))
    @test_throws ArgumentError acquire(x, t.^2, Sensor(), daq)
    @test_throws ArgumentError Sensor(sensitivity = 0.)
    @test_throws ArgumentError Sensor(fmin = 10., fres = 5.)
    @test_throws ArgumentError AcquisitionSystem(0.)
    @test_throws ArgumentError AcquisitionSystem(100., nbits = 0)
    @test_throws ArgumentError AcquisitionSystem(100., delay = -1.)
    @test_throws ArgumentError ButterworthFilter(0.)
end
