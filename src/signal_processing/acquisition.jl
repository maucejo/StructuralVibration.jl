"""
    Sensor(; sensitivity = 1., gain_error = 0., fmin = 0., fres = Inf, ξres = 0.05, range = Inf, noise = 0.)

Structure containing the characteristics of a sensor and of its conditioner

**Fields**
* `sensitivity::Real`: Nominal sensitivity (V/unit), used to convert the voltages into physical quantities (default: 1)
* `gain_error::Real`: Relative error of the nominal sensitivity, i.e. the actual sensitivity is `sensitivity*(1 + gain_error)` (default: 0)
* `fmin::Real`: Cut-off frequency at -3 dB of the high-pass filter of an IEPE sensor or of an AC coupling (Hz) (default: 0 - No filter)
* `fres::Real`: Resonance frequency of the mounted sensor (Hz) (default: Inf - No resonance)
* `ξres::Real`: Damping ratio of the resonance (default: 0.05)
* `range::Real`: Largest magnitude that can be measured, in the unit of the signal (default: Inf)
* `noise::Real`: Amplitude spectral density (one-sided) of the electronic noise (unit/√Hz) (default: 0)
"""
@show_data struct Sensor{T <: Real}
    sensitivity::T
    gain_error::T
    fmin::T
    fres::T
    ξres::T
    range::T
    noise::T

    function Sensor(; sensitivity = 1., gain_error = 0., fmin = 0., fres = Inf, ξres = 0.05, range = Inf, noise = 0.)
        if !(0 < sensitivity < Inf)
            throw(ArgumentError("The sensitivity must be positive"))
        elseif !(gain_error > -1)
            throw(ArgumentError("The gain error must be greater than -1"))
        elseif !(0 ≤ fmin < fres)
            throw(ArgumentError("The frequencies must be such that 0 ≤ fmin < fres"))
        elseif !(ξres > 0 && range > 0 && noise ≥ 0)
            throw(ArgumentError("ξres and range must be positive, and noise must be positive or equal to zero"))
        end

        args = float.(promote(sensitivity, gain_error, fmin, fres, ξres, range, noise))
        return new{eltype(args)}(args...)
    end
end

"""
    AntiAliasing

Abstract type of the anti-aliasing filters of an `AcquisitionSystem`
"""
abstract type AntiAliasing end

"""
    NoFilter()

No anti-aliasing filter
"""
struct NoFilter <: AntiAliasing end

"""
    LinearPhaseFilter()

Anti-aliasing filter of a delta-sigma converter, whose constant delay is compensated. The gain is equal to 1 up to `fs/2.56` and to 0 from `fs - fs/2.56`, where `fs` is the sampling rate. The signals are thus free of aliasing up to `fs/2.56`.
"""
struct LinearPhaseFilter <: AntiAliasing end

"""
    ButterworthFilter(fc, order = 8)

Analog low-pass Butterworth filter

**Fields**
* `fc::Real`: Cut-off frequency at -3 dB (Hz)
* `order::Int`: Order of the filter (default: 8)
"""
struct ButterworthFilter{T <: Real} <: AntiAliasing
    fc::T
    order::Int

    function ButterworthFilter(fc::T, order::Int = 8) where {T <: Real}
        if !(fc > 0) || order < 1
            throw(ArgumentError("The cut-off frequency and the order must be positive"))
        end

        return new{T}(fc, order)
    end
end

"""
    AcquisitionSystem(fs; filter = LinearPhaseFilter(), range = 10., nbits = 24, delay = 0., clock_error = 0., jitter = 0.)

Structure containing the characteristics of an acquisition system

**Fields**
* `fs::Real`: Sampling rate (Hz)
* `filter::AntiAliasing`: Anti-aliasing filter
    * `LinearPhaseFilter()`: Filter of a delta-sigma converter (default)
    * `ButterworthFilter(fc, order)`: Analog low-pass filter
    * `NoFilter()`: No filter
* `range::Real`: Full scale of the converter (V), the input being limited to ±`range` (default: 10). If it is infinite, the signals are neither limited nor quantized.
* `nbits::Int`: Number of bits of the converter (default: 24)
* `delay`: Delay of the channels (s), either a number or a vector with one value per channel (default: 0)
* `clock_error`: Relative error of the sampling rate, the actual one being `fs*(1 + clock_error)`, either a number or a vector with one value per channel (default: 0)
* `jitter::Real`: Standard deviation of the random error of the sampling instants (s) (default: 0)
"""
@show_data struct AcquisitionSystem{T <: Real, F <: AntiAliasing}
    fs::T
    filter::F
    range::T
    nbits::Int
    delay::Vector{T}
    clock_error::Vector{T}
    jitter::T

    function AcquisitionSystem(fs::Real; filter::F = LinearPhaseFilter(), range = 10., nbits::Int = 24, delay = 0., clock_error = 0., jitter = 0.) where {F <: AntiAliasing}
        if !(0 < fs < Inf)
            throw(ArgumentError("The sampling rate must be positive"))
        elseif !(range > 0)
            throw(ArgumentError("The range must be positive"))
        elseif !(1 ≤ nbits ≤ 52)
            throw(ArgumentError("The number of bits must be between 1 and 52"))
        elseif any(<(0), delay) || any(ϵ -> !(abs(ϵ) < 0.1), clock_error) || !(jitter ≥ 0)
            throw(ArgumentError("The delays and the jitter must be positive or equal to zero, and the relative clock errors lower than 0.1"))
        end

        T = float(promote_type(typeof(fs), typeof(range), eltype(delay), eltype(clock_error), typeof(jitter)))
        return new{T, F}(fs, filter, range, nbits, T[delay...], T[clock_error...], jitter)
    end
end

"""
    AcquiredSignals(signals, t, fs, resolution, overload)

Data structure containing the signals given by a simulated measurement chain

**Fields**
* `signals::Matrix{Real}`: Signals in physical units (matrix nc x nt)
* `t::Vector{Real}`: Nominal time vector (s)
* `fs::Real`: Nominal sampling rate (Hz)
* `resolution::Vector{Real}`: Quantization step of each channel, in physical units
* `overload::BitVector`: Channels whose sensor or converter has been saturated

**Note**

This structure is returned by `acquire`.
"""
@show_data struct AcquiredSignals{T <: Real}
    signals::Matrix{T}
    t::Vector{T}
    fs::T
    resolution::Vector{T}
    overload::BitVector
end

"""
    acquire(x, t, sensors, daq::AcquisitionSystem; rst = true)

Simulate the measurement of signals by sensors connected to an acquisition system

**Inputs**
* `x`: Physical signals, one row per channel (matrix nc x nt), or a vector for a single channel
* `t`: Time vector, evenly spaced
* `sensors`: Sensor of each channel (vector of `Sensor`), or a `Sensor` used for all the channels
* `daq::AcquisitionSystem`: Acquisition system
* `rst::Bool`: Reset the random number generator (default: true)

**Output**
* `data::AcquiredSignals`: Measured signals, in physical units

**Notes**
* The following steps are applied successively: dynamics and gain of the sensor, saturation of the sensor, electronic noise, anti-aliasing filter, sampling, saturation and quantization by the converter, division by the nominal sensitivity.
* The physical signals are assumed to be equal to zero before `t[1]`. The filters thus have a transient response at the beginning of the signals.
* The physical signals must be simulated with a sampling rate greater than that of the acquisition system to reproduce the aliasing. They must not contain any significant component above 80 % of their Nyquist frequency. Otherwise, their interpolation is inaccurate if the sampling instants differ from the simulated ones.
* To average several blocks, use `rst = false` so that the noise differs from one block to another.
"""
function acquire(x::AbstractMatrix{<:Real}, t::AbstractVector{<:Real}, sensors::AbstractVector{<:Sensor}, daq::AcquisitionSystem; rst = true)
    (; fs, filter, range, nbits, delay, clock_error, jitter) = daq
    nc, nt = size(x)
    if length(t) != nt
        throw(DimensionMismatch("The number of columns of x must be equal to the length of t"))
    elseif length(sensors) != nc
        throw(DimensionMismatch("The number of sensors must be equal to the number of channels"))
    elseif any(v -> length(v) ∉ (1, nc), (delay, clock_error))
        throw(DimensionMismatch("The delays and clock errors must contain one value, or one value per channel"))
    elseif nt < 2
        throw(ArgumentError("The signals must contain at least two samples"))
    end

    # Sampling rate of the physical signals
    Δt = (t[end] - t[1])/(nt - 1)
    if !(Δt > 0) || any(k -> abs(t[k] - t[1] - (k - 1)*Δt) > 1e-3Δt, 1:nt)
        throw(ArgumentError("The time vector must be increasing and evenly spaced"))
    end
    fsim = 1/Δt

    rng = rst ? MersenneTwister(1000) : Random.default_rng()

    # The sampling instants of all the channels must be lower than the duration of the signals
    ϵmin = min(minimum(clock_error), 0.)
    ns = floor(Int, (nt - 1)*Δt*fs*(1 + ϵmin) + 1e-6) + 1

    T = float(promote_type(eltype(x), typeof(fs), eltype(t)))
    signals = Matrix{T}(undef, nc, ns)
    resolution = zeros(T, nc)
    overload = falses(nc)
    instants = Vector{T}(undef, ns)
    for (c, sensor) in enumerate(sensors)
        (; sensitivity, gain_error, noise) = sensor

        # Zero-padding to avoid the circular effects of the filters, including the transient of the high-pass filter
        npad = max(nt, 256) + (sensor.fmin > 0 ? ceil(Int, 8fsim/(2π*sensor.fmin)) : 0)
        n = nextprod((2, 3, 5), nt + npad)
        f = rfftfreq(n, fsim)
        y = zeros(T, n)
        y[1:nt] .= @view x[c, :]

        # Sensor
        y = apply_response(y, sensor_response.(Ref(sensor), f))
        overload[c] = any(v -> abs(v) > sensor.range, @view y[1:nt])
        clamp!(y, -sensor.range, sensor.range)
        if noise > 0
            y .+= noise*√(fsim/2).*randn(rng, T, n)
        end

        # Conversion to volts and anti-aliasing filter
        y .*= sensitivity
        y = apply_response(y, filter_response.(Ref(filter), f, fs))

        # Sampling
        τ, ϵ = delay[min(c, end)], clock_error[min(c, end)]
        @. instants = (0:ns-1)/(fs*(1 + ϵ)) - τ
        if jitter > 0
            instants .+= jitter.*randn(rng, T, ns)
        end
        ys = @view signals[c, :]
        interpolate!(ys, y, instants, fsim)

        # Analog-to-digital converter
        if isfinite(range)
            q = 2range/2^nbits
            overload[c] |= any(v -> abs(v) > range, ys)
            @. ys = q*clamp(round(ys/q), -exp2(nbits - 1), exp2(nbits - 1) - 1)
            resolution[c] = q/sensitivity
        end
        ys ./= sensitivity
    end

    return AcquiredSignals{T}(signals, collect(T, t[1] .+ (0:ns-1)/fs), fs, resolution, overload)
end

acquire(x::AbstractMatrix{<:Real}, t::AbstractVector{<:Real}, sensor::Sensor, daq::AcquisitionSystem; rst = true) = acquire(x, t, fill(sensor, size(x, 1)), daq, rst = rst)
acquire(x::AbstractVector{<:Real}, t::AbstractVector{<:Real}, sensor::Sensor, daq::AcquisitionSystem; rst = true) = acquire(reshape(x, 1, :), t, [sensor], daq, rst = rst)

"""
    sensor_response(sensor::Sensor, f)

Frequency response of a sensor at the frequency `f`, normalized by its nominal sensitivity

Note: This function is not intended to be used directly
"""
function sensor_response(sensor::Sensor, f)
    (; gain_error, fmin, fres, ξres) = sensor

    # High-pass filter of order 1
    Hmin = iszero(fmin) ? complex(one(f)) : 1im*f/(fmin + 1im*f)

    # Seismic sensor or force sensor below its resonance
    r = f/fres
    return (1 + gain_error)*Hmin/(1 - r^2 + 2im*ξres*r)
end

"""
    filter_response(filter::AntiAliasing, f, fs)

Frequency response of an anti-aliasing filter at the frequency `f`, for a sampling rate `fs`

Note: This function is not intended to be used directly
"""
filter_response(::NoFilter, f, fs) = complex(one(f))

function filter_response(::LinearPhaseFilter, f, fs)
    # Raised cosine between the pass band and the stop band
    fp = fs/2.56
    x = clamp((f - fp)/(fs - 2fp), 0, 1)

    return complex((1 + cospi(x))/2)
end

function filter_response(filter::ButterworthFilter, f, fs)
    (; fc, order) = filter

    # Poles of the normalized filter in the left half-plane
    return prod(1/(1im*f/fc - cispi((2k + order - 1)/2order)) for k in 1:order)*(-1)^order*prod(cispi((2k + order - 1)/2order) for k in 1:order)
end

# Response of a linear system to a real periodic signal
function apply_response(y, H)
    all(isone, H) && return y

    return irfft(rfft(y).*H, length(y))
end

"""
    interpolate!(ys, y, instants, fs)

Band-limited interpolation of the periodic signal `y`, sampled at the rate `fs` from t = 0, at given instants

The interpolation kernel is a cardinal sine multiplied by the window exp(β(√(1 - x²) - 1)). The values are exact if the instants are those of the samples.

Note: This function is not intended to be used directly
"""
function interpolate!(ys, y, instants, fs)
    n = length(y)
    L, β = 32, 14.

    for (k, instant) in enumerate(instants)
        u = instant*fs
        i = round(Int, u)
        δ = u - i
        if abs(δ) < 1e-6
            ys[k] = y[mod(i, n) + 1]
            continue
        end

        # sin(π(δ - l)) = (-1)^l sin(πδ)
        s = zero(eltype(y))
        for l in -L+1:L-1
            d = δ - l
            w = exp(β*(√(1 - (d/L)^2) - 1))
            s += (iseven(l) ? w : -w)/d*y[mod(i + l, n) + 1]
        end
        ys[k] = sinpi(δ)/π*s
    end

    return ys
end
