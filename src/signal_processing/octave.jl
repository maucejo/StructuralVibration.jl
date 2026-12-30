abstract type OctaveBandwidth end

"""
    Octave()

Octave bands
"""
struct Octave <: OctaveBandwidth end

"""
    ThirdOctave()

One-third-octave bands
"""
struct ThirdOctave <: OctaveBandwidth end

"""
    FractionalOctave(b)

Fractional-octave bands, whose width is 1/b octave

**Field**
* `b::Int`: Bandwidth designator, e.g. 12 for one-twelfth-octave bands. `FractionalOctave(1)` and `FractionalOctave(3)` are equivalent to `Octave()` and `ThirdOctave()`.
"""
struct FractionalOctave <: OctaveBandwidth
    b::Int

    function FractionalOctave(b::Int)
        b ≥ 1 || throw(ArgumentError("The bandwidth designator must be at least equal to 1"))

        return new(b)
    end
end

"""
    OctaveBands

Struct containing the frequencies of a set of fractional-octave bands

**Fields**
* `fc`: Exact mid-band frequencies [Hz]
* `fl`: Lower band-edge frequencies [Hz]
* `fu`: Upper band-edge frequencies [Hz]
* `fnom`: Nominal mid-band frequencies [Hz], only used as labels
"""
@show_data struct OctaveBands{T <: Real}
    fc::Vector{T}
    fl::Vector{T}
    fu::Vector{T}
    fnom::Vector{T}
end

"""
    octave_bands(type::OctaveBandwidth, fmin, fmax)

Compute the frequencies of the fractional-octave bands covering a frequency range, according to IEC 61260-1

**Inputs**
* `type::OctaveBandwidth`: Width of the bands
    * `Octave()`
    * `ThirdOctave()`
    * `FractionalOctave(b)`: 1/b octave
* `fmin`: Lower frequency [Hz]. The first band is the one that contains `fmin`.
* `fmax`: Upper frequency [Hz]. The last band is the one that contains `fmax`.

**Output**
* `bands::OctaveBands`: Mid-band frequencies `fc`, band-edge frequencies `fl` and `fu`, and nominal frequencies `fnom`

**Notes**
* The octave ratio is `G = 10^(3/10)`, and the reference frequency is 1000 Hz. The mid-band frequencies are `fc = 1000G^(k/b)` if `b` is odd, and `fc = 1000G^((2k + 1)/(2b))` if `b` is even, where `k` is an integer. The band-edge frequencies are `fl = fc*G^(-1/(2b))` and `fu = fc*G^(1/(2b))`.
* The nominal frequencies are the preferred frequencies (31.5, 63, 125 Hz...) for the octave and one-third-octave bands. For the other bands, they are here the exact frequencies rounded to three significant digits, which may differ from those of the standard.

**Reference**

[1] IEC 61260-1:2014, "Electroacoustics - Octave-band and fractional-octave-band filters - Part 1: Specifications".
"""
function octave_bands(type::OctaveBandwidth, fmin::Real, fmax::Real)
    0 < fmin < fmax || throw(ArgumentError("The frequencies must verify 0 < fmin < fmax"))

    # The band k covers the positions k to k + 1. The tolerance accounts for the round-off errors.
    kmin = floor(Int, band_position(type, fmin) + 1e-9)
    kmax = ceil(Int, band_position(type, fmax) - 1e-9) - 1

    return octave_bands(type, kmin:kmax)
end

"""
    octave_spectrum(x, freq, type = ThirdOctave(); scaling = :psd, window = rect, frange = [])

Compute the mean square value of a signal in fractional-octave bands, from its spectrum

**Inputs**
* `x::AbstractArray`: One-sided spectrum, whose last dimension corresponds to the frequencies, e.g. (nf) or (nc, nf)
* `freq::AbstractVector`: Frequencies of `x`, evenly spaced [Hz]
* `type::OctaveBandwidth`: Width of the bands
    * `Octave()`
    * `ThirdOctave()` (default)
    * `FractionalOctave(b)`: 1/b octave
* `scaling::Symbol`: Quantity contained in `x`. The first four values are those of `welch`.
    * `:psd`: Power spectral density (default)
    * `:esd`: Energy spectral density
    * `:spectrum`: Mean square value of each frequency line (autopower spectrum)
    * `:linear`: RMS value of each frequency line
    * `:amplitude`: Peak amplitude of each frequency line, real or complex, e.g. computed by `spectrum` or by a frequency-domain solver
* `window`: Window function used to compute `x` (default: `rect`, i.e. no window). It is only used if `scaling` is `:spectrum`, `:linear` or `:amplitude`.
* `frange`: Lower and upper frequencies [Hz]. The first and last bands are those that contain these frequencies (default: all the available bands).

**Outputs**
* `p`: Mean square value in each band (energy if `scaling = :esd`), of size (nband) or (nc, nband). The RMS value is `sqrt.(p)`.
* `bands::OctaveBands`: Frequencies of the bands (see `octave_bands`)

**Notes**
* The result is a power quantity. Its level is `to_dB(p, ref_dB(:acceleration, type = :power), type = :power)`.
* The spectral densities are integrated over the bands, while the contributions of the lines of the other spectra are summed. For the quantities that must be averaged and not summed, e.g. a FRF or an absorption coefficient, see `octave_average`.
* A frequency line represents the interval [f - Δf/2, f + Δf/2]. The lines located at the limit between two bands are shared in proportion to their width in each band.
* If a window `w` of `N` samples is applied to the signal, the spectra `:spectrum`, `:linear` and `:amplitude` are divided by `sum(w)`, for the amplitude of a sine wave to be correct. The sum of the mean square values of their lines is then equal to the mean square value of the signal multiplied by the equivalent noise bandwidth of the window, `B = N*sum(abs2, w)/sum(w)^2`. The sum over each band is thus divided by `B`, equal to 1 for `rect` and 1.5 for `hanning`. The spectral densities are already normalized by `sum(abs2, w)`: they do not need this correction.
* The size of the blocks being unknown, `B` is computed with 4096 samples. The relative error is about `1/N` for `hanning`, i.e. 0.004 dB for `N = 1024`. The spectra must not be computed with zero-padding, which increases the number of lines without changing `B`.
* `spectrum` averages the complex spectra of the blocks: the components whose phase varies from one block to another, e.g. noise, vanish. For such signals, use `welch` instead.
* Only the bands that are entirely covered by the frequencies are returned. The line at 0 Hz is excluded.
* A warning is displayed if some bands are narrower than three frequency lines, because their values depend on the position of the lines. This threshold is a practical choice. Increase the block size or `frange[1]` in this case.
* This computation is not equivalent to the time-domain filters of IEC 61260-1, and does not comply with any class of this standard.
"""
function octave_spectrum(x::AbstractArray{<:Number}, freq::AbstractVector{<:Real}, type::OctaveBandwidth = ThirdOctave(); scaling::Symbol = :psd, window = rect, frange = [])
    density = line_density(Val(scaling), x, window)
    width, bands, Δf = band_widths(size(x, ndims(x)), freq, type, frange)

    # The content of a line is uniformly distributed over its width
    scale = scaling in (:psd, :esd) ? 1. : 1/Δf

    return scale*sum_bands(density, width), bands
end

"""
    octave_average(x, freq, type = ThirdOctave(); frange = [])

Compute the average of a function of the frequency in fractional-octave bands

**Inputs**
* `x::AbstractArray{Real}`: Values of the function, whose last dimension corresponds to the frequencies, e.g. (nf), (nc, nf) or (no, ni, nf)
* `freq::AbstractVector`: Frequencies of `x`, evenly spaced [Hz]
* `type::OctaveBandwidth`: Width of the bands
    * `Octave()`
    * `ThirdOctave()` (default)
    * `FractionalOctave(b)`: 1/b octave
* `frange`: Lower and upper frequencies [Hz]. The first and last bands are those that contain these frequencies (default: all the available bands).

**Outputs**
* `xm`: Average in each band. The last dimension corresponds to the bands.
* `bands::OctaveBands`: Frequencies of the bands (see `octave_bands`)

**Notes**
* This function is intended for the quantities that do not depend on the frequency resolution and must not be summed, e.g. a FRF, a transmission factor or an absorption coefficient. For the spectrum of a signal, see `octave_spectrum`.
* For a FRF `H`, the average of the squared magnitude is `octave_average(abs2.(H), freq)[1]`. It is the ratio of the mean square values of the output and input in the band, if the PSD of the input is constant. Complex values are not accepted, since their average depends on the phase.
* A level in dB must be converted into a power quantity before being averaged.
* The bands and the frequency lines are processed as in `octave_spectrum`.
"""
function octave_average(x::AbstractArray{<:Number}, freq::AbstractVector{<:Real}, type::OctaveBandwidth = ThirdOctave(); frange = [])
    eltype(x) <: Real || throw(ArgumentError("Complex values cannot be averaged, because of their phase. Use abs2.(x) to average the squared magnitude"))

    width, bands, _ = band_widths(size(x, ndims(x)), freq, type, frange)

    return sum_bands(x, width./(bands.fu - bands.fl)'), bands
end

## Internal functions
designator(::Octave) = 1
designator(::ThirdOctave) = 3
designator(type::FractionalOctave) = type.b

# Position of a frequency on a scale where the band k covers the interval [k, k + 1]
function band_position(type::OctaveBandwidth, f)
    b = designator(type)
    x = b*log10(f/1000)/0.3

    return isodd(b) ? x + 0.5 : x
end

function octave_bands(type::OctaveBandwidth, k::UnitRange{Int})
    b = designator(type)
    G = 10^0.3

    fc = isodd(b) ? (@. 1000G^(k/b)) : (@. 1000G^((2k + 1)/2b))
    fl = @. fc*G^(-1/2b)
    fu = @. fc*G^(1/2b)

    return OctaveBands(fc, fl, fu, nominal_frequency.(b, k, fc))
end

# Preferred frequencies of the octave (b = 1) and one-third-octave bands (b = 3), i.e. R10 series of ISO 3
function nominal_frequency(b, k, fc)
    b in (1, 3) || return round(fc, sigdigits = 3)

    decade, i = fldmod(b == 1 ? 3k : k, 10)

    return round((1., 1.25, 1.6, 2., 2.5, 3.15, 4., 5., 6.3, 8.)[i + 1]*10.0^(decade + 3), sigdigits = 3)
end

# Width of each frequency line in each band, for the bands entirely covered by the frequencies
function band_widths(nx, freq, type, frange)
    nf = length(freq)
    nx == nf || throw(DimensionMismatch("The last dimension of the spectrum must be equal to the number of frequencies"))

    nf ≥ 2 || throw(ArgumentError("At least two frequencies are required"))
    Δf = (freq[end] - freq[1])/(nf - 1)
    if freq[1] < 0 || !(Δf > 0) || any(k -> abs(freq[k] - freq[1] - (k - 1)*Δf) > 1e-3Δf, 1:nf)
        throw(ArgumentError("The frequencies must be positive, increasing and evenly spaced"))
    end

    # The line at 0 Hz is excluded
    f1 = freq[1] < Δf/2 ? freq[1] + Δf/2 : freq[1] - Δf/2
    kmin = f1 > 0 ? ceil(Int, band_position(type, f1) - 1e-9) : typemin(Int)
    kmax = floor(Int, band_position(type, freq[end] + Δf/2) + 1e-9) - 1

    if !isempty(frange)
        length(frange) == 2 && 0 < frange[1] < frange[2] || throw(ArgumentError("The frequency range must contain two increasing and strictly positive frequencies"))
        kmin = max(kmin, floor(Int, band_position(type, frange[1]) + 1e-9))
        kmax = min(kmax, ceil(Int, band_position(type, frange[2]) - 1e-9) - 1)
    end
    kmin ≤ kmax || throw(ArgumentError("The frequencies do not entirely cover any band"))

    bands = octave_bands(type, kmin:kmax)
    (; fnom, fl, fu) = bands

    narrow = findlast(@. fu - fl < 3Δf)
    if !isnothing(narrow)
        @warn "The bands up to $(fnom[narrow]) Hz are narrower than three frequency lines (Δf = $Δf Hz): their values are not reliable. Increase the block size or the lower limit of frange."
    end

    width = [max(min(f + Δf/2, u) - max(f - Δf/2, l), 0.) for f in freq, (l, u) in zip(fl, fu)]

    return width, bands, Δf
end

# Weighted sum over the last dimension of x
sum_bands(x, w) = reshape(reshape(x, :, size(w, 1))*w, size(x)[1:end-1]..., size(w, 2))

# Spectral density (:psd and :esd), or mean square value of the lines corrected by the window
line_density(::Union{Val{:psd}, Val{:esd}, Val{:spectrum}}, x::AbstractArray{<:Complex}, window) = throw(ArgumentError("The spectrum must be real for this scaling. Use scaling = :amplitude for complex amplitudes"))
line_density(::Union{Val{:psd}, Val{:esd}}, x::AbstractArray{<:Real}, window) = x
line_density(::Val{:spectrum}, x::AbstractArray{<:Real}, window) = x/noise_bandwidth(window)
line_density(::Val{:linear}, x, window) = abs2.(x)/noise_bandwidth(window)
line_density(::Val{:amplitude}, x, window) = abs2.(x)/2noise_bandwidth(window)
line_density(::Val{s}, x, window) where s = throw(ArgumentError("Scaling :$s not available. Available scalings are :psd, :esd, :spectrum, :linear and :amplitude"))

# Equivalent noise bandwidth of a window [frequency lines]: B = N*Σw²/(Σw)²
#
# For a block x of N samples, the amplitude of the line k is Xk = 2*FFT(w*x)[k]/Σw. According to Parseval's theorem, the sum of the mean square values |Xk|²/2 is N*Σ(w*x)²/(Σw)², i.e. on average N*Σw²/(Σw)² = B times the mean square value of x.
# B hardly depends on the block size, which is unknown here.
function noise_bandwidth(window)
    w = window(4096)

    return length(w)*sum(abs2, w)/sum(w)^2
end
