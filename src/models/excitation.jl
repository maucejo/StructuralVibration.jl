abstract type ArbitraryExc end

"""
    Rectangle(F, tstart, duration)

Struct to define a rectangular excitation signal

**Fields**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
"""
@show_data struct Rectangle{Tf <: Real, Tt <: Real, Td <: Real} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
end

"""
    Triangle(F, tstart, duration)

Struct to define a triangular excitation signal

**Fields**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
"""
@show_data struct Triangle{Tf <: Real, Tt <: Real, Td <: Real} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
end

"""
    Hammer(F, tstart, k, θ)

Struct to define a hammer impact excitation signal

**Fields**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `p::Real`: Shape parameter
* `θ::Real`: Intensity parameter [s]
"""
@show_data struct Hammer{Tf <: Real, Tt <: Real, Tp <: Real} <: ArbitraryExc
    F::Tf
    tstart::Tt
    p::Tp
    θ::Tp
end

Hammer(F::Real, tstart::Real, p::Real, θ::Real) = Hammer(F, tstart, promote(p, θ)...)

"""
    SmoothRect(F, tstart, tr, duration)

Struct to define a smooth rectangular excitation signal

**Fields**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
* `trise::Real`: Rise time from 0 to F [s]

*Note: `SmoothRect` is actually a custom Tukey window for which the coefficient α is computed to satisfy the `trise` given by the user*
"""
@show_data struct SmoothRect{Tf <: Real, Tt <: Real, Td <: Real, Tr <: Real} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
    trise::Tr
end

"""
    SineWave(F, tstart, duration, freq; zero_end = true)

Struct to define a sine wave excitation signal

**Constructor parameters**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
* `freq::Real`: Frequency of the excitation [Hz]
* `zero_end::Bool`: Boolean to set the excitation to 0 at the end of the duration (default = true)

**Fields**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
* `ω::Real`: Frequency of the excitation [Hz]
* `zero_end::Bool`: Boolean to set the excitation to 0 at the end of the duration (default = true)
"""
@show_data struct SineWave{Tf <: Real, Tt <: Real, Td <: Real, Tw <: Real} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
    ω::Tw
    ϕ::Tw
    zero_end::Bool

    function SineWave(F::Tf, tstart::Tt, duration::Td, freq::Real, ϕ::Real = 0.; zero_end = true) where {Tf, Tt, Td}
        ω, ϕ = promote(2π*freq, ϕ)
        return new{Tf, Tt, Td, typeof(ω)}(F, tstart, duration, ω, ϕ, zero_end)
    end
end

"""
    HalfSine(F, tstart, duration)

Struct to define a half sine excitation signal

**Fields**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
"""
@show_data struct HalfSine{Tf <: Real, Tt <: Real, Td <: Real} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
end

"""
    HaverSine(F, tstart, duration)

Struct to define a Haversine (or versed sine) excitation signal

**Fields**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
"""
@show_data struct HaverSine{Tf <: Real, Tt <: Real, Td <: Real} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
end

"""
    SweptSine(F, tstart, duration, fstart, fend, type_swept = :lin; zero_end = true)

Struct to define a swept sine excitation signal

**Fields**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
* `fstart::Real`: Starting frequency [Hz]
* `fend::Real`: Ending frequency [Hz]
* `type_swept::Symbol`: Type of sweep
    * `:lin` - linear (default)
    * `:quad` - quadratic
    * `:log` - logarithmic
* `zero_end::Bool`: Boolean to set the excitation to 0 at the end of the duration (default = true)
"""
@show_data struct SweptSine{Tf <: Real, Tt <: Real, Td <: Real, Tr <: Real} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
    fstart::Tr
    fend::Tr
    type_swept::Symbol
    zero_end::Bool

    SweptSine(F::Tf, tstart::Tt, duration::Td, fstart::Tr, fend::Tr, type_swept::Symbol = :lin; zero_end::Bool = true) where {Tf, Tt, Td, Tr} = new{Tf, Tt, Td, Tr}(F, tstart, duration, fstart, fend, type_swept, zero_end)
end

"""
    GaussianPulse(F, tstart, duration, fc)

Struct to define a Gaussian pulse excitation signal

**Fields**
* `F::Real`: Amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
* `fc::Real`: Center frequency of the pulse [Hz]
* `precision::Real`: Precision of the pulse (default = 4.)

**Note**

The precision parameter calibrates the standard deviation of the pulse, so that the duration = n x σ, within some precision. If n = 1.96 then the confidence interval of the Gaussian distribution is 95%. To do so, we compute n so that at t = duration = n x σ , the amplitude of F x exp(-0.5*(t - duration/2)^2/sigma^2) = 10^(-precision)
"""
@show_data struct GaussianPulse{Tf <: Real, Tt <: Real, Td <: Real, Tc <: Real, Tp <: Real} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
    fc::Tc
    precision::Tp

    GaussianPulse(F::Tf, tstart::Tt, duration::Td, fc::Tc; precision::Tp = 4.) where {Tf, Tt, Td, Tc, Tp} = new{Tf, Tt, Td, Tc, Tp}(F, tstart, duration, fc, precision)
end

"""
    ColoredNoise(F, tstart, duration, σ = 1.; color = :pink, frange = [])

Struct to define a colored noise excitation signal

**Fields**
* `F::Real`: Mean amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
* `σ::Real`: Standard deviation of the colored noise, after the filtering defined by `frange`
* `color::Symbol`: Color of the noise
    * `:white`
    * `:pink` (default)
    * `:blue`
    * `:brown`
    * `:purple`
* `frange::AbstractVector`: Frequencies used to defined the bandpass filter applied to the colored noise
"""
@show_data struct ColoredNoise{Tf <: Real, Tt <: Real, Td <: Real, Ts <: Real, Tb <: AbstractVector} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
    σ::Ts
    color::Symbol
    frange::Tb

    ColoredNoise(F::Tf, tstart::Tt, duration::Td, σ::Ts = 1.; color::Symbol = :pink, frange::Tb = Tf[]) where {Tf, Tt, Td, Ts, Tb} = new{Tf, Tt, Td, Ts, Tb}(F, tstart, duration, σ, color, frange)
end

"""
    BurstRandom(F, tstart, duration, σ = 1.; period, ratio = 0.5, color = :white, frange = [])

Struct to define a burst random excitation signal, i.e. a random signal truncated to zero after a fraction of each period

**Constructor parameters**
* `F::Real`: Mean amplitude of the force during the bursts [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
* `σ::Real`: Standard deviation of the force during the bursts [N] (default: 1)
* `period::Real`: Time between the beginning of two bursts [s]. It must be a whole number of samples, and is generally equal to the duration of the blocks used to estimate the FRFs.
* `ratio::Real`: Duration of a burst divided by the period, `0 < ratio ≤ 1` (default: 0.5). It must be chosen so that the response vanishes before the end of the period. Usual values are between 0.5 and 0.8, and lower ones for very lightly damped systems.
* `color::Symbol`: Color of the noise, see `ColoredNoise` (default: `:white`)
* `frange::AbstractVector`: Lower and upper frequencies of the noise [Hz] (default: no limitation)

**Notes**
* A new random signal is drawn at each period, then the excitation is equal to zero until the next one.
* The color and the frequency range are applied to each burst, before its truncation. The spectrum of a burst thus slightly spreads outside `frange`.

**Reference**

[1] A. W. Phillips and R. J. Allemang, "An overview of MIMO-FRF excitation/averaging/processing techniques", Journal of Sound and Vibration, 262(3), 651-675, 2003.
"""
@show_data struct BurstRandom{Tf <: Real, Tt <: Real, Td <: Real, Ts <: Real, Tp <: Real, Tr <: Real, Tb <: AbstractVector} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
    σ::Ts
    period::Tp
    ratio::Tr
    color::Symbol
    frange::Tb

    function BurstRandom(F::Tf, tstart::Tt, duration::Td, σ::Ts = 1.; period::Tp, ratio::Tr = 0.5, color::Symbol = :white, frange::Tb = Float64[]) where {Tf, Tt, Td, Ts, Tp, Tr, Tb}
        check_random(σ, period, frange)
        0 < ratio ≤ 1 || throw(ArgumentError("The ratio must be greater than 0 and lower than or equal to 1"))

        return new{Tf, Tt, Td, Ts, Tp, Tr, Tb}(F, tstart, duration, σ, period, ratio, color, frange)
    end
end

"""
    PeriodicRandom(F, tstart, duration, σ = 1.; period, nperiods = 2, color = :white, frange = [])

Struct to define a periodic random excitation signal, i.e. a random signal, whose spectrum has a random amplitude and a random phase, repeated identically several times before a new one is drawn

**Constructor parameters**
* `F::Real`: Mean amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
* `σ::Real`: Standard deviation of the force [N] (default: 1)
* `period::Real`: Period of the signal [s]. It must be a whole number of samples, and is generally equal to the duration of the blocks used to estimate the FRFs.
* `nperiods::Int`: Number of identical periods before a new random signal is drawn (default: 2). It is the sum of the numbers of delay blocks, discarded by `steady_blocks`, and of capture blocks. The default value corresponds to one block of each type.
* `color::Symbol`: Color of the noise, see `ColoredNoise` (default: `:white`)
* `frange::AbstractVector`: Lower and upper frequencies of the noise [Hz] (default: no limitation)

**Note**

The color and the frequency range are applied in the frequency domain to one period, so that the signal is exactly periodic. The frequency lines outside `frange` are not excited at all: the FRFs cannot be estimated at these frequencies.

**Reference**

[1] A. W. Phillips and R. J. Allemang, "An overview of MIMO-FRF excitation/averaging/processing techniques", Journal of Sound and Vibration, 262(3), 651-675, 2003.
"""
@show_data struct PeriodicRandom{Tf <: Real, Tt <: Real, Td <: Real, Ts <: Real, Tp <: Real, Tb <: AbstractVector} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
    σ::Ts
    period::Tp
    nperiods::Int
    color::Symbol
    frange::Tb

    function PeriodicRandom(F::Tf, tstart::Tt, duration::Td, σ::Ts = 1.; period::Tp, nperiods::Integer = 2, color::Symbol = :white, frange::Tb = Float64[]) where {Tf, Tt, Td, Ts, Tp, Tb}
        check_random(σ, period, frange)
        nperiods ≥ 1 || throw(ArgumentError("The number of periods must be at least equal to 1"))

        return new{Tf, Tt, Td, Ts, Tp, Tb}(F, tstart, duration, σ, period, nperiods, color, frange)
    end
end

"""
    PseudoRandom(F, tstart, duration, σ = 1.; period, nperiods = nothing, color = :white, frange = [])

Struct to define a pseudorandom excitation signal, i.e. a periodic signal whose spectrum has a prescribed amplitude and a random phase

**Constructor parameters**
* `F::Real`: Mean amplitude of the force [N]
* `tstart::Real`: Starting time of the excitation [s]
* `duration::Real`: Duration of the excitation [s]
* `σ::Real`: Standard deviation of the force [N] (default: 1)
* `period::Real`: Period of the signal [s]. It must be a whole number of samples, and is generally equal to the duration of the blocks used to estimate the FRFs.
* `nperiods`: Number of identical periods before new random phases are drawn. By default (`nothing`), the same period is repeated during the whole excitation.
* `color::Symbol`: Shape of the amplitude spectrum, see `ColoredNoise`. The amplitude is constant for `:white` (default).
* `frange::AbstractVector`: Lower and upper frequencies of the signal [Hz] (default: no limitation)

**Notes**
* Contrary to `PeriodicRandom`, all the frequency lines are excited with a known amplitude, so that averages are only required to reduce the effect of the noise.
* If the same period is repeated, only the first blocks are affected by the transient response. They are discarded with `steady_blocks(x, bs, nblocks)`, where `nblocks` is the number of blocks of the signals.
* For several simultaneous inputs, `nperiods` must be given: the inputs are fully correlated at each frequency if their phases are not drawn again. At least as many draws as inputs are required.
* The frequency lines outside `frange` are not excited at all: the FRFs cannot be estimated at these frequencies. Without `frange`, the line at 0 Hz is excited as the others.

**Reference**

[1] A. W. Phillips and R. J. Allemang, "An overview of MIMO-FRF excitation/averaging/processing techniques", Journal of Sound and Vibration, 262(3), 651-675, 2003.
"""
@show_data struct PseudoRandom{Tf <: Real, Tt <: Real, Td <: Real, Ts <: Real, Tp <: Real, Tn <: Union{Nothing, Int}, Tb <: AbstractVector} <: ArbitraryExc
    F::Tf
    tstart::Tt
    duration::Td
    σ::Ts
    period::Tp
    nperiods::Tn
    color::Symbol
    frange::Tb

    function PseudoRandom(F::Tf, tstart::Tt, duration::Td, σ::Ts = 1.; period::Tp, nperiods::Tn = nothing, color::Symbol = :white, frange::Tb = Float64[]) where {Tf, Tt, Td, Ts, Tp, Tn <: Union{Nothing, Int}, Tb}
        check_random(σ, period, frange)
        isnothing(nperiods) || nperiods ≥ 1 || throw(ArgumentError("The number of periods must be at least equal to 1"))

        return new{Tf, Tt, Td, Ts, Tp, Tn, Tb}(F, tstart, duration, σ, period, nperiods, color, frange)
    end
end

# Parameters shared by BurstRandom, PeriodicRandom and PseudoRandom
function check_random(σ, period, frange)
    σ ≥ 0 || throw(ArgumentError("The standard deviation must be positive"))
    period > 0 || throw(ArgumentError("The period must be greater than 0"))
    if !isempty(frange) && !(length(frange) == 2 && frange[1] < frange[2])
        throw(ArgumentError("The frequency range must contain two increasing frequencies"))
    end

    return nothing
end

"""
    excitation(type, t)
    excitation(type, t; rng = Random.default_rng())    # Random signals

Computes different types of excitation signals

**Inputs**
* type : Excitation type
    1. `Triangle`
    2. `Rectangle`
    3. `Hammer`
    4. `SmoothRect`
    5. `SineWave`
    6. `HalfSine`
    7. `HaverSine`
    8. `SweptSine`
    9. `GaussianPulse`
    10. `ColoredNoise`
    11. `BurstRandom`
    12. `PeriodicRandom`
    13. `PseudoRandom`
* `t`: Time vector, evenly spaced
* `rng::AbstractRNG`: Random number generator, for `ColoredNoise`, `BurstRandom`, `PeriodicRandom` and `PseudoRandom` only (default: `Random.default_rng()`)

**Output**
* `F`: Excitation signal (floating-point numbers, whatever the type of the amplitude)
"""
function excitation(type::Rectangle, t)

    (; F, tstart, duration) = type
    Ft = zero_signal(F, t)

    tb = tstart
    te = tstart + duration

    Ft[@. tb ≤ t ≤ te] .= F

    return Ft
end

# Signal of zeros, whose type is always a floating-point type, even if the amplitude is an integer
zero_signal(F, t) = zeros(float(promote_type(typeof(F), eltype(t))), length(t))

# Triangle excitation
function excitation(type::Triangle, t)

    (; F, tstart, duration) = type

    Ft = zero_signal(F, t)

    # trise = (tbegin + tend)/2
    trise = (2tstart + duration)/2.

    pos_start = argmin(@. (t .- tstart)^2.)
    pos_middle = argmin(@. (t - trise)^2.)
    pos_end = argmin(@. (t - tstart - duration)^2.)
    amp = 2F/duration

    @. Ft[pos_start:pos_middle] = amp*(t[pos_start:pos_middle] - tstart)
    @. Ft[pos_middle + 1:pos_end] = F - amp*(t[pos_middle + 1:pos_end] - trise)

    return Ft
end

# Hammer excitation
function excitation(type::Hammer, t)

    (; F, tstart, p, θ) = type

    Ft = zero_signal(F, t)

    # Check the type of t
    !isa(t, Array) ? t = collect(t) : nothing

    # First sample at or after tstart (the closest sample may lie before tstart, which would lead to a negative time raised to a non-integer power)
    pos_start = findfirst(≥(tstart), t)
    isnothing(pos_start) && return Ft

    t_hammer = @. t[pos_start:end] - tstart

    @. Ft[pos_start:end] = F*(t_hammer/p/θ)^p*exp(-t_hammer/θ + p)

    return Ft
end

# Smooth rectangular excitation
function excitation(type::SmoothRect, t)

    (; F, tstart, trise, duration) = type

    Ft = zero_signal(F, t)

    pos_start = argmin(@. (t - tstart)^2.)
    pos_end = argmin(@. (t - tstart - duration)^2.)

    # Check duration
    Trect = duration - 2trise
    Trect < 0. ? throw(DomainError("duration must >= 2trise")) : nothing

    pos_rect_start = argmin(@. (t - tstart - trise)^2.)
    pos_rect_end = argmin(@. (t - tstart - duration + trise).^2.)

    α = 2trise/duration

    t_rise = t[pos_start:pos_rect_start] .- tstart
    Frise = @. 0.5*F*(1. - cos(2π*t_rise/α/duration))

    t_desc = @. t[pos_rect_end:pos_end] - tstart - duration
    Fdesc = @. 0.5*F*(1. - cos(2π*t_desc/α/duration))

    Ft[pos_start:pos_rect_start] .= Frise
    Ft[pos_rect_start:pos_rect_end] .= F
    Ft[pos_rect_end:pos_end] .= Fdesc

    return Ft
end

# Sine wave excitation
function excitation(type::SineWave, t)

    (; F, tstart, duration, ω, ϕ, zero_end) = type

    nt = length(t)
    Ft = zero_signal(F, t)

    pos_start = argmin(@. (t - tstart)^2.)

    tsw = tstart + duration

    if tsw ≥ t[end]
        pos_end = nt
    else
        if zero_end
            n = round(Int, (ω*duration + ϕ)/2π)
            duration = (2π*n - ϕ)/ω
            pos_end = argmin(@. (t - tstart - duration)^2.)

            # Check duration
            tstart + duration ≥ t[end] ? throw(DomainError("The duration of the sine wave is too long to performed zero-end operation.")) : nothing
        else
            pos_end = argmin(@. (t - tsw)^2.)
        end
    end

    pos_exc_t = findall(@. t[pos_start] ≤ t ≤ t[pos_end])

    @. Ft[pos_exc_t] = F*sin(ω*(t[pos_exc_t] - tstart) + ϕ)

    return Ft
end

# Half sine excitation
function excitation(type::HalfSine, t)

    (; F, tstart, duration) = type

    Ft = zero_signal(F, t)

    pos_start = argmin(@. (t - tstart)^2.)
    pos_end = argmin(@. (t - tstart - duration)^2.)
    pos_exc_t = findall(@. t[pos_start] ≤ t ≤ t[pos_end])

    @. Ft[pos_exc_t] = F*sin(π*(t[pos_exc_t] - tstart)/duration)

    return Ft
end

# Haversine excitation
function excitation(type::HaverSine, t)

    (; F, tstart, duration) = type

    Ft = zero_signal(F, t)

    pos_start = argmin(@. (t - tstart)^2.)
    pos_end = argmin(@. (t - tstart - duration)^2.)
    pos_exc_t = findall(@. t[pos_start] ≤ t ≤ t[pos_end])

    @. Ft[pos_exc_t] = F*(1. - cos(2π*(t[pos_exc_t] - tstart)/duration))/2

    return Ft
end

# Swept sine excitation
function excitation(type::SweptSine, t)

    (; F, tstart, duration, fstart, fend, type_swept, zero_end) = type

    Ft = zero_signal(F, t)

    pos_start = argmin(@. (t - tstart)^2.)
    pos_end = argmin(@. (t - tstart - duration)^2.)
    pos_exc_t = findall(@. t[pos_start] ≤ t ≤ t[pos_end])

    if fstart == fend
        ϕ = @. 2π*fstart*(t[pos_exc_t] - tstart)
    else
        if type_swept == :lin
            if zero_end
                n = round((fstart + fend)*duration/2)
                duration = 2n/(fstart + fend)

                pos_end = argmin(@. (t - tstart - duration)^2.)
                pos_exc_t = findall(@. t[pos_start] ≤ t ≤ t[pos_end])
            end

            β = (fend - fstart)/duration
            ϕ = @. 2π*(fstart*(t[pos_exc_t] - tstart) + 0.5*β*(t[pos_exc_t] - tstart)^2)

        elseif type_swept == :quad
            if zero_end
                n = round((2fstart + fend)*duration/3)
                duration = 3n/(2fstart + fend)

                pos_end = argmin(@. (t - tstart - duration)^2.)
                pos_exc_t = findall(@. t[pos_start] ≤ t ≤ t[pos_end])
            end

            β = (fend - fstart)/duration^2
            ϕ = @. 2π*(fstart*(t[pos_exc_t] - tstart) + β*(t[pos_exc_t] - tstart)^3/3)

        elseif type_swept == :log
            # Check frequency condition
            fstart*fend ≤ 0. ? throw(DomainError("fstart and fend must have the same sign and be different from 0.")) : nothing

            if zero_end
                n = round((fend - fstart)*duration/log(fend/fstart))
                duration = n*log(fend/fstart)/(fend - fstart)

                # Check duration
                tstart + duration ≥ t[end] ? throw(DomainError("The duration of the swept sine is too long to performed zero-end operation.")) : nothing

                pos_end = argmin(@. (t - tstart - duration)^2.)
                pos_exc_t = findall(@. t[pos_start] ≤ t ≤ t[pos_end])
            end

            β = (fend/fstart)^(1/duration)

            ϕ = @. 2π*fstart*(β^(t[pos_exc_t] - tstart) - 1)/log(β)
        else
            throw(ArgumentError("The type of swept sine is not defined."))
        end
    end

    @. Ft[pos_exc_t] = F*sin(ϕ)

    return Ft
end

# Gaussian pulse excitation
function excitation(type::GaussianPulse, t)
    (; F, tstart, duration, fc, precision) = type

    Ft = zero_signal(F, t)

    pos_start = argmin((t .- tstart).^2.)
    tpulse = t[pos_start:end] .- tstart .- duration/2

    # The precision parameter calibrates the standard deviation of the pulse, so that the duration = n*σ, within some precision. If n = 1.96 then the confidence interval of the Gaussian distribution is 95%. To do so, we compute n so that at t = duration = n*σ , the amplitude of F*exp(-0.5*(t - duration/2)^2/sigma^2) = 10^(-precision)
    n = 2sqrt(2(precision*log(10) + log(abs(F))))
    σ = duration/n

    @. Ft[pos_start:end] = F*exp(-0.5*(tpulse/σ)^2)*cos(2π*fc*tpulse)

    return Ft
end

# Colored noise excitation
function excitation(type::ColoredNoise, t; rng::AbstractRNG = Random.default_rng())

    (; F, tstart, duration, σ, color, frange) = type
    N = length(t)
    Ft = zero_signal(F, t)

    # Sampling frequency
    fs = 1/(t[2] - t[1])

    # Zero-mean noise of the given color
    freq = rfftfreq(N, fs)
    noise = randn(rng, N)
    if color != :white
        scale = ones(length(freq))
        noise_scale!(scale, color, freq)
        noise = irfft(rfft(noise).*scale, N)
    end

    filter_type = noise_filter(frange, freq)
    if !isnothing(filter_type)
        df = DSP.digitalfilter(filter_type, DSP.Butterworth(4); fs)
        noise = DSP.filtfilt(df, noise)
    end

    # The variance is scaled after the filtering, and the mean amplitude is not filtered
    if color != :white || !isnothing(filter_type)
        noise .*= σ/std(noise)
        @. Ft = F + noise
    else
        @. Ft = F + σ*noise
    end

    pos_start = argmin(@. (t - tstart)^2.)
    pos_end = argmin(@. (t - tstart - duration).^2.)

    Ft[1:pos_start] .= 0.
    Ft[pos_end:end] .= 0.

    return Ft
end

# Burst random excitation
function excitation(type::BurstRandom, t; rng::AbstractRNG = Random.default_rng())

    (; F, σ, period, ratio, color, frange) = type
    Ft = zero_signal(F, t)
    fs = sampling_rate(t)
    n = samples_per_period(period, fs)
    active = excited_samples(type, t)

    nburst = max(round(Int, ratio*n), 1)
    scale = random_spectrum(nburst, fs, σ, color, frange)
    for i in first(active):n:last(active)
        burst = i:min(i + nburst - 1, last(active))
        Ft[burst] .= F .+ view(random_block(rng, eltype(Ft), nburst, scale), eachindex(burst))
    end

    return Ft
end

# Periodic random and pseudorandom excitations. They only differ by the signal of one period, computed by `draw_period`: random amplitudes and phases for `PeriodicRandom` (see `random_block`), prescribed amplitudes and random phases for `PseudoRandom` (see `random_phase_block`).
function excitation(type::Union{PeriodicRandom, PseudoRandom}, t; rng::AbstractRNG = Random.default_rng())

    (; F, σ, period, color, frange) = type
    Ft = zero_signal(F, t)
    fs = sampling_rate(t)
    n = samples_per_period(period, fs)
    active = excited_samples(type, t)

    scale = random_spectrum(n, fs, σ, color, frange)
    ndraw = samples_per_draw(type.nperiods, n, active)
    for i in first(active):ndraw:last(active)
        block = draw_period(type, rng, eltype(Ft), n, scale)
        for k in i:min(i + ndraw - 1, last(active))
            Ft[k] = F + block[mod1(k - i + 1, n)]
        end
    end

    return Ft
end

## Internal functions for the random excitations defined by periods
function sampling_rate(t)
    length(t) < 2 && throw(ArgumentError("The time vector must contain at least two samples"))

    return (length(t) - 1)/(t[end] - t[1])
end

function samples_per_period(period, fs)
    n = round(Int, period*fs)
    if n < 2 || abs(period*fs - n) > 1e-3
        throw(ArgumentError("The period must be a whole number of samples (at least 2), i.e. a multiple of $(1/fs) s. It is here equal to $(period*fs) samples"))
    end

    return n
end

# Samples such that tstart ≤ t < tstart + duration, and until the last one if the excitation lasts until the end of the time vector
function excited_samples(type, t)
    (; tstart, duration) = type
    Δt = 1/sampling_rate(t)
    nt = length(t)

    # The tolerance avoids shifting the signal by one sample because of round-off errors
    pos_start = max(ceil(Int, (tstart - t[1])/Δt - 1e-3) + 1, 1)
    pos_end = ceil(Int, (tstart + duration - t[1])/Δt - 1e-3)

    return pos_start:(pos_end ≥ nt - 1 ? nt : pos_end)
end

# Amplitude spectrum applied to a white noise of n samples, for its standard deviation to be equal to σ after the coloration and the limitation to the frequency range
function random_spectrum(n, fs, σ, color, frange)
    freq = rfftfreq(n, fs)
    scale = ones(length(freq))
    noise_scale!(scale, color, freq)

    if !isempty(frange)
        tol = 1e-6*fs/n
        scale[@. !(frange[1] - tol ≤ freq ≤ frange[2] + tol)] .= 0.
    end

    # The components other than 0 Hz and the Nyquist frequency are counted twice
    energy = 2sum(abs2, scale) - scale[1]^2 - (iseven(n) ? scale[end]^2 : 0.)
    energy > 0. || throw(ArgumentError("The random signal does not contain any frequency line: its duration ($(n/fs) s) is too short for the color and the frequency range"))

    return scale .*= σ*sqrt(n/energy)
end

# Random amplitudes and phases: the spectrum of a white noise is multiplied by `scale`, which is thus proportional to the RMS value of the amplitudes
random_block(rng, T, n, scale) = irfft(rfft(randn(rng, T, n)).*T.(scale), n)

# Prescribed amplitudes and random phases: the amplitudes are equal to those given by `scale`, and only the phases are drawn
function random_phase_block(rng, T, n, scale)
    spec = [T(√n*s)*cispi(2rand(rng, T)) for s in scale]

    # The components at 0 Hz and at the Nyquist frequency are real: only their sign is random
    spec[1] = copysign(abs(spec[1]), real(spec[1]))
    if iseven(n)
        spec[end] = copysign(abs(spec[end]), real(spec[end]))
    end

    return irfft(spec, n)
end

draw_period(::PeriodicRandom, rng, T, n, scale) = random_block(rng, T, n, scale)
draw_period(::PseudoRandom, rng, T, n, scale) = random_phase_block(rng, T, n, scale)

# Number of samples before a new draw
samples_per_draw(nperiods::Int, n, active) = n*nperiods
samples_per_draw(::Nothing, n, active) = max(length(active), 1)
