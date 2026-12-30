"""
    agwn(x, snr_dB; rst = true)

Adds a Gaussian White Noise (AGWN) to a signal `x` with a given SNR.

**Inputs**
* `x`: Signal (Real or Complex)
* `snr_dB`: signal to noise ratio [dB]
* `rst`: Reset the random number generator - Bool

**Output**
* `y`: Noisy signal
"""
function agwn(x, snr_dB; rst = true)

    # Reset the RNG if required
    rng = rst ? MersenneTwister(1000) : Random.default_rng()

    SNR = 10^(snr_dB/10.)                     # SNR in linear scale
    En = mean(abs2, x, dims = ndims(x))       # Signal energy (dimensions kept for broadcasting)
    V = En/SNR                                # Noise variance

    σ = sqrt.(V)                              # Standard deviation
    n = σ.*randn(rng, eltype(x), size(x))     # Gaussian noise

    return x .+ n
end

"""
    acn(x, snr_dB, freq, color = :pink; rst = true)

Adds a complex Random Colored Noise (ACN) to a signal `x` with a given SNR in the frequency domain

**Inputs**
* `x::VecOrMat{Real}`: Signal
* `snr_dB`: Signal to noise ratio [dB]
* `freq::AbstractVector`: Frequency range of interest
* `color`: Color of the noise
    * `:white`
    * `:pink` (default)
    * `:blue`
    * `:brown`
    * `:purple`
* `rst::Bool`: Reset the random number generator

**Output**
* `y`: Noisy signal
"""
function acn(x::VecOrMat{T}, snr_dB, freq::AbstractVector, color = :pink; rst = true) where {T <: Complex}

    # Reset the RNG if required
    rng = rst ? MersenneTwister(1000) : Random.default_rng()

    ndx = ndims(x)
    SNR = 10^(snr_dB/10.)                     # SNR in linear scale
    En = vec(mean(abs2, x, dims = ndx))  # Signal energy
    V = En/SNR                                # Noise variance

    σ = sqrt.(V)                              # Standard deviation

    white_noise = randn(rng, eltype(x), size(x))
    scale = ones(eltype(x), size(x, ndx))
    noise_scale!(scale, color, freq)
    colored_noise = white_noise.*scale'

    # Colored noise with scaled variance
    colored_noise .*= σ./std(colored_noise, dims = ndx)

    return x .+ colored_noise
end

"""
    acn(x, snr_dB, fs, color = :pink; frange = Float64[], rst = true)

Adds a Colored Noise (ACN) to a signal `x` with a given SNR in the time domain

**Inputs**
* `x`: Signal
* `snr_dB`: Signal to noise ratio [dB]
* `fs`: Sampling frequency [Hz]
* `color`: Color of the noise
    * `:white`
    * `:pink` (default)
    * `:blue`
    * `:brown`
    * `:purple`
* `frange`: Frequencies used to defined the bandpass filter applied to the colored noise
* `rst`: Reset the random number generator

**Output**
* `y`: Noisy signal
"""
function acn(x::VecOrMat{T}, snr_dB, fs, color = :pink; frange = T[], rst = true) where {T <: Real}

    # Reset the RNG if required
    rng = rst ? MersenneTwister(1000) : Random.default_rng()

    ndx = ndims(x)
    L = size(x, ndx)                        # Data dimensions
    SNR = 10^(snr_dB/10.)                   # SNR in linear scale
    En = vec(mean(abs2, x, dims = ndx))     # Signal energy
    V = En/SNR                              # Noise variance

    σ = sqrt.(V)                            # Standard deviation

    white_fft = rfft(randn(rng, size(x)), ndx)
    freq = rfftfreq(L, fs)

    scale = ones(eltype(x), length(freq))
    noise_scale!(scale, color, freq)
    if ndx == 1
        colored_fft = white_fft.*scale
    else
        colored_fft = white_fft.*scale'
    end

    colored_noise = irfft(colored_fft, L, ndx)

    filter_type = noise_filter(frange, freq)
    if !isnothing(filter_type)
        df = DSP.digitalfilter(filter_type, DSP.Butterworth(4); fs)
        if ndx == 1
            colored_noise .= DSP.filtfilt(df, colored_noise)
        else
            N = size(x, 1)
            for i in 1:N
                colored_noise[i, :] .= DSP.filtfilt(df, colored_noise[i, :])
            end
        end
    end

    # The variance is scaled after the filtering, for the SNR to be the prescribed one
    colored_noise .*= σ./std(colored_noise, dims = ndx)

    return x .+ colored_noise
end

"""
    mgwn(x, snr_dB; rst = true)

Adds a multiplicative Gaussian White Noise (MGWN) to a signal `x` with a given SNR

**Inputs**
* `x`: Signal
* `snr_dB`: Signal to noise ratio [dB]
* `rst`: Reset the random number generator

**Output**
* `y`: Noisy signal
"""
function mgwn(x, snr_dB; rst = true)

    # Reset the RNG if required
    rng = rst ? MersenneTwister(1000) : Random.default_rng()

    SNR = 10^(snr_dB/10.)
    n = randn(rng, eltype(x), size(x))/sqrt(SNR)

    return @. (1. + n)*x
end

"""
    mixed_noise(x, snr_dB; rst = true)

Adds both additive and multiplicative Gaussian White Noise to a signal `x` with a given SNR

**Inputs**
* `x`: Signal
* `snr_dB`: Signal to noise ratio [dB]
* `rst`: Reset the random number generator

**Output**
* `y`: Noisy signal
"""
function mixed_noise(x, snr_dB; rst = true)

    # Reset the RNG if required
    rng = rst ? MersenneTwister(1000) : Random.default_rng()

    SNR = 10^(snr_dB/10.)                      # SNR in linear scale
    En = mean(abs2, x, dims = ndims(x))        # Signal energy (dimensions kept for broadcasting)
    V = En/SNR                                 # Noise variance

    σ = sqrt.(V)                               #Standard deviation
    addn = σ.*randn(rng, eltype(x), size(x))   # Gaussian noise

    muln = randn(rng, eltype(x), size(x))/sqrt(SNR)

    return @. (1. + muln)*x + addn
end

"""
    noise_filter(frange, freq)

Returns the DSP filter type (band-pass, low-pass or high-pass) matching the frequency band `frange` with respect to the frequency vector `freq`, or `nothing` if no filtering is required.

Note: This function is not intended to be used directly
"""
function noise_filter(frange, freq)
    isempty(frange) && return nothing

    has_low = frange[1] > freq[1]       # Lower cut-off frequency within the band
    has_high = frange[2] < freq[end]    # Upper cut-off frequency within the band

    if has_low && has_high
        return DSP.Bandpass(frange[1], frange[2])
    elseif has_high
        return DSP.Lowpass(frange[2])
    elseif has_low
        return DSP.Highpass(frange[1])
    end
end

"""
    noise_scale!(scale, color::Symbol, freq)

Weight in place the amplitude spectrum `scale` of a white noise at the frequencies `freq`, to obtain a noise of color `color`, then normalize it to preserve the energy of the white noise.

The value of `scale` at zero frequency is left unchanged for pink and brown noises.

An `ArgumentError` is thrown if the color is not available.

Note: This function is not intended to be used directly
"""
function noise_scale!(scale, color::Symbol, freq)
    color_weights!(scale, Val(color), freq)

    # Energy preservation of the white noise
    scale ./= sqrt(mean(scale.^2))
end

color_weights!(scale, ::Val{:white}, freq) = scale
color_weights!(scale, ::Val{:pink}, freq) = @. scale[2:end] = 1/sqrt(freq[2:end])
color_weights!(scale, ::Val{:blue}, freq) = @. scale = sqrt(freq)
color_weights!(scale, ::Val{:brown}, freq) = @. scale[2:end] = 1/freq[2:end]
color_weights!(scale, ::Val{:purple}, freq) = scale .= freq
color_weights!(scale, ::Val{c}, freq) where c = throw(ArgumentError("Noise color :$c not available. Available colors are :white, :pink, :blue, :brown and :purple"))
