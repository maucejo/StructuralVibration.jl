"""
    FFTParameters

Structure to store the time and frequency parameters for the FFT analysis

**Constructor**
* `fs::Real`: Sampling rate of the signal
* `bs::Real`: Block size of the signal
* `pow2::Bool`: Flag for finding the next power of 2

**Fields**
* `t::AbstractRange`: Time vector
* `dt::Float64`: Time step
* `tspan::Tuple{Float64, Float64}`: Time span
* `freq::AbstractRange`: Frequency vector
* `df::Float64`: Frequency resolution
* `freq_span::Tuple{Float64, Float64}`: Frequency span
* `fs::Int`: Sampling rate
* `bs::Int`: Block size
"""
@show_data struct FFTParameters{Tt <: AbstractRange, Tf <: AbstractRange, T <: Real}
    t::Tt
    dt::T
    tspan::Tuple{T, T}
    freq::Tf
    df::T
    freq_span::Tuple{T, T}
    fs::Int
    bs::Int

    function FFTParameters(fs::Int, bs::Int; pow2 = false)
        # Sample rate & block size
        if pow2
            fs = nextpow(2, fs)
            bs = nextpow(2, bs)
        end

        useful_bandwidth = fs/2.56

        # Time vector
        dt = 1/fs
        tmax = bs*dt
        t = 0.:dt:(tmax - dt)
        tspan = (0., tmax - dt)

        # Frequency vector
        df = fs/bs
        fmax = useful_bandwidth
        freq = 0.:df:(fmax - df)
        freq_span = (0., fmax - df)

        return new{typeof(t), typeof(freq), typeof(dt)}(t, dt, tspan, freq, df, freq_span, fs, bs)
    end
end

"""
    FRFEstimator

Abstract type of the transfer function estimators used by `tfestimate`
"""
abstract type FRFEstimator end

"""
    H1Est()

H1 estimator of the transfer function: H1 = Gxy/Gxx (default). It minimizes the influence of the noise on the output.
"""
struct H1Est <: FRFEstimator end

"""
    H2Est()

H2 estimator of the transfer function: H2 = Gyy/Gyx. It minimizes the influence of the noise on the input.
"""
struct H2Est <: FRFEstimator end

"""
    H3Est()

H3 estimator of the transfer function: arithmetic mean of the H1 and H2 estimators, H3 = (H1 + H2)/2
"""
struct H3Est <: FRFEstimator end

"""
    HvEst()

Hv estimator of the transfer function: geometric mean of the H1 and H2 estimators, Hv = sqrt(H1*H2)
"""
struct HvEst <: FRFEstimator end

"""
    tfestimate(input_signal::AbstractMatrix, output_signal::AbstractMatrix, bs::Int, window_input = hanning, window_output = window_input, alg = H1Est(); fs::Int = 1, overlap = 0., nfft::Int = bs)

    tfestimate(input_signal::AbstractVector, output_signal::AbstractVector, bs::Int, window_input = hanning, window_output = window_input, alg = H1Est(); fs::Int = 1, overlap = 0., nfft::Int = bs)

    tfestimate(input_signal, output_signal, bs::Int, alg::FRFEstimator; kwargs...)
    tfestimate(input_signal, output_signal, bs::Int, window, alg::FRFEstimator; kwargs...)

Estimation of the one-sided transfer function between two signals

**Inputs**
* `input_signal::AbstractVector` or `AbstractMatrix`: Input signal
* `output_signal::AbstractVector` or `AbstractMatrix`: Output signal
* `bs::Int` Block size
* `window_input`: Window function for the input signal (default: hanning)
* `window_output`: Window function for the output signal (default: same as window_input)
* `alg::FRFEstimator`: Transfer function estimator
    * `H1Est()` (default)
    * `H2Est()`
    * `H3Est()` - h3 = (h1 + h2)/2
    * `HvEst()` - hv = sqrt(h1*h2)
* `fs::Int`: Sampling rate (default: 1)
* `overlap::Real`: Overlap ratio between the segments (default: 0.)
* `nfft::Int`: Number of FFT points (default: bs)

**Outputs**
* `H`: Transfer function
* `freq`: Frequency range
* `coh`: Coherence
"""
function tfestimate(input_signal::AbstractMatrix, output_signal::AbstractMatrix, bs::Int, window_input = hanning, window_output = window_input, alg::FRFEstimator = H1Est(); fs::Int = 1, overlap = 0., nfft::Int = bs)

    ni, nti = size(input_signal)
    no, nto = size(output_signal)

    if nti != nto
        throw(DimensionMismatch("Input and output signals must have the same number of time samples"))
    end

    # Estimate the number of fft points
    (; freq) = FFTParameters(fs, bs)
    m = nfft > bs ? nfft : bs
    freqs = rfftfreq(m, fs)
    useful_freqs = findall(freqs .<= freq[end])
    nf = length(useful_freqs)

    # Calculate the transfer function and coherence
    H = similar(complex.([1.], [1.]), no, ni, nf)
    coh = similar(real(H))
    for (i, xi) in enumerate(eachrow(input_signal))
        for (j, yj) in enumerate(eachrow(output_signal))
            H[j, i, :], _, coh[j, i, :] = tfestimate(xi, yj, bs, window_input, window_output, alg; fs = fs, overlap = overlap, nfft = nfft)
        end
    end

    return H, freqs[useful_freqs], coh
end

function tfestimate(input_signal::AbstractVector, output_signal::AbstractVector, bs::Int, window_input = hanning, window_output = window_input, alg::FRFEstimator = H1Est(); fs::Int = 1, overlap = 0., nfft::Int = bs)

    # FFT Parameters
    (; freq) = FFTParameters(fs, bs)

    # Check if the overlap ratio is between 0 and 1
    0. ≤ overlap ≤ 1. ? nothing : throw(DomainError("overlap ratio must be between 0 and 1"))

    # Check if the number of fft points is even or odd
    m = nfft > bs ? nfft : bs
    n = m ÷ 2 + 1  # Number of rfft bins (even or odd m)

    Gxx = zeros(Complex{eltype(freq)}, n)
    Gyy = zeros(Complex{eltype(freq)}, n)
    Gxy = zeros(Complex{eltype(freq)}, n)
    X = similar(Gxx)
    Y = similar(Gxx)
    H = similar(Gxx)
    coh = similar(real(Gxx))

    # Signal segmentation
    input_segments, n_segments = signal_segmentation(input_signal, bs, window_input(bs), overlap)
    output_segments = signal_segmentation(output_signal, bs, window_output(bs), overlap)[1]

    # Auto and Cross-spectral densities estimation
    for (iseg, oseg) in zip(input_segments, output_segments)

        # FFT of the segments
        if nfft > bs
            X .= rfft(zpad(iseg, nfft))
            Y .= rfft(zpad(oseg, nfft))
        else
            X .= rfft(iseg)
            Y .= rfft(oseg)
        end

        # Spectral densities
        @. Gxx += abs2(X)
        @. Gyy += abs2(Y)
        @. Gxy += conj(X)*Y      # Cross-spectrum G_xy = E[X* Y], so that H1 = G_xy/G_xx = Y/X
    end

    # Averaging correction
    Gxx ./= n_segments
    Gyy ./= n_segments
    Gxy ./= n_segments

    # Note: no window energy correction is applied here. Transfer functions and coherence are ratios of spectral densities: with identical windows, the corrections cancel out, and with different windows (e.g. force/exponential windows for impact testing), applying them would bias the estimate by rms(window_input)/rms(window_output).

    # Tranfer function estimation
    frf_estimate!(H, alg, Gxx, Gyy, Gxy)

    # Coherence calculation - coh = H1/H2
    @. coh = abs2(Gxy)/(Gxx*Gyy)

    # Convert full-spectrum to one-sided spectrum
    # Extracting the positive frequencies
    freqs = rfftfreq(m, fs)

    useful_freqs = findall(freqs .<= freq[end])

    return H[useful_freqs], freqs[useful_freqs], coh[useful_freqs]
end

# Convenience methods: the estimator can be given without specifying the windows
for T in (:AbstractVector, :AbstractMatrix)
    @eval begin
        tfestimate(input_signal::$T, output_signal::$T, bs::Int, alg::FRFEstimator; kwargs...) = tfestimate(input_signal, output_signal, bs, hanning, hanning, alg; kwargs...)

        tfestimate(input_signal::$T, output_signal::$T, bs::Int, window_input, alg::FRFEstimator; kwargs...) = tfestimate(input_signal, output_signal, bs, window_input, window_input, alg; kwargs...)
    end
end

"""
    frf_estimate!(H, alg::FRFEstimator, Gxx, Gyy, Gxy)

Compute in place the transfer function `H` from the auto-spectra `Gxx`, `Gyy` and the cross-spectrum `Gxy`, using the estimator `alg`
"""
frf_estimate!(H, ::H1Est, Gxx, Gyy, Gxy) = @. H = Gxy/Gxx

frf_estimate!(H, ::H2Est, Gxx, Gyy, Gxy) = @. H = Gyy/conj(Gxy)

# H3 = (H1 + H2)/2 - Arithmetic mean
frf_estimate!(H, ::H3Est, Gxx, Gyy, Gxy) = @. H = (abs2(Gxy) + Gyy*Gxx)/2(Gxx*conj(Gxy))

# Hv = sqrt(H1*H2) - Geometric mean
frf_estimate!(H, ::HvEst, Gxx, Gyy, Gxy) = @. H = Gxy*sqrt(Gyy/Gxx)/abs(Gxy)

"""
    welch(input_signal, bs, window = hanning; fs = 1,
          overlap = 0.5, nfft = bs, scaling = :psd)

Estimation of one-sided Autopower functions of a signal using the Welch method

**Inputs**
* `input_signal::AbstractVector`: Input signal
* `bs::Int`: Block size
* `window`: Window function (default: hanning)
* `fs::Int`: Sampling rate (default: 1)
* `overlap`: Overlap ratio between the segments (default: 0.5)
* `nfft::Int`: Number of FFT points (default: bs)
* `scaling`: Scale of the PSD - see https://community.sw.siemens.com/s/article/the-autopower-function-demystified for more information
    * `:psd` (default) - Power Spectral Density
    * `:esd` - Autopower Energy Spectral Density
    * `:spectrum` - Autopower spectrum
    * `:linear` - Autopower linear

**Outputs**
* `pxx`: Autopower
* `freq`: Frequency range

**Notes**
- The `welch`` function is already implemented in `DSP.jl` under the name `welch_pgram`. The function `welch` is implemented here for pedagogical purposes.
- The `welch` function is equivalent to calling `csd(x, x, ...)`.
"""
function welch(input_signal::AbstractVector, bs::Int, window = hanning; fs::Int = 1, overlap = 0.5, nfft::Int = bs, scaling = :psd)

    # FFT Parameters
    (; freq) = FFTParameters(fs, bs, pow2 = false)

    # Check if the overlap ratio is between 0 and 1
    0. ≤ overlap ≤ 1. ? nothing : throw(DomainError("overlap ratio must be between 0 and 1"))

    # Check if the number of fft points is even or odd
    m = nfft > bs ? nfft : bs
    n = m ÷ 2 + 1 # Number of rfft bins (even or odd m)

    # Signal segmentation
    signal, n_segments = signal_segmentation(input_signal, bs, window(bs), overlap)

    Pxx = zeros(eltype(input_signal), n)
    for segment in signal
        if nfft > bs
            Pxx .+= abs2.(rfft(zpad(segment, nfft)))
        else
            Pxx .+= abs2.(rfft(segment))
        end
    end

    # Window correction - see `spectral_scale`
    win = window(bs)
    scale = spectral_scale(scaling, sum(abs2, win), sum(win)^2, bs, fs)

    # normalize the periodograms by the window energy and the sampling rate
    Pxx ./= (scale*n_segments)

    # Convert full-spectrum to one-sided spectrum
    # Extracting the positive frequencies
    freqs = rfftfreq(m, fs)

    # Correcting the amplitude of the spectrum
    pxx = iseven(m) ? [Pxx[1]; 2Pxx[2:end-1]; Pxx[end]] : [Pxx[1]; 2Pxx[2:end]]

    useful_freqs = findall(freqs .<= freq[end])

    # Linear scaling
    if scaling == :linear
        @. pxx = sqrt(pxx)
    end

    return pxx[useful_freqs], freqs[useful_freqs]
end

"""
    csd(x::AbstractMatrix, y::AbstractMatrix, bs, window_x = hanning, window_y = window_x; fs = 1, overlap = 0.5, nfft = bs, scaling = :psd)

    csd(x::AbstractVector, y::AbstractVector, bs, window_x = hanning, window_y = window_x; fs = 1, overlap = 0.5, nfft = bs, scaling = :psd)

Estimation of the one-sided Cross-spectral density between two signals

**Inputs**
* `x::AbstractVector` or `AbstractMatrix`: First signal
* `y::AbstractVector` or `AbstractMatrix`: Second signal
* `bs::Int`: Block size
* `window_x`: Window function for the first signal (default: hanning)
* `window_y`: Window function for the second signal (default: same as window_x)
* `fs::Int`: Sampling rate (default: 1)
* `overlap`: Overlap ratio between the segments
* `nfft::Int`: Number of FFT points (default: bs)
* `scaling`: Scale of the CSD
    * `:psd` (default) - Power Spectral Density
    * `:esd` - Energy Spectral Density
    * `:spectrum` - Spectrum
    * `:linear` - Linear

**Outputs**
* `pxy`: Cross-spectral density
* `freq`: Frequency range

**Notes**
- `csd(x, x, ...) = welch(x, ...)` if `x` is a vector.
"""
function csd(x::AbstractMatrix, y::AbstractMatrix, bs::Int, window_x = hanning, window_y = window_x; fs::Int = 1, overlap = 0.5, nfft::Int = bs, scaling = :psd)

    ni, nti = size(x)
    no, nto = size(y)

    if nti != nto
        throw(DimensionMismatch("Input and output signals must have the same number of time samples"))
    end

    # Estimate the number of fft points
    (; freq) = FFTParameters(fs, bs)
    m = nfft > bs ? nfft : bs
    freqs = rfftfreq(m, fs)
    useful_freqs = findall(freqs .<= freq[end])
    nf = length(useful_freqs)

    # Compute cross-spectral density
    Pxy = similar(complex.([1.], [1.]), no, ni, nf)
    for (i, xi) in enumerate(eachrow(x))
        for (j, yj) in enumerate(eachrow(y))
            Pxy[j, i, :] = csd(xi, yj, bs, window_x, window_y; fs = fs, overlap = overlap, nfft = nfft, scaling = scaling)[1]
        end
    end

    return Pxy, freqs[useful_freqs]
end

function csd(x::AbstractVector, y::AbstractVector, bs::Int, window_x = hanning, window_y = window_x; fs::Int = 1, overlap = 0.5, nfft::Int = bs, scaling = :psd)

    # FFT Parameters
    (; freq) = FFTParameters(fs, bs)

    # Check if the overlap ratio is between 0 and 1
    0. ≤ overlap ≤ 1. ? nothing : throw(DomainError("overlap ratio must be between 0 and 1"))

    # Check if the block size is even or odd
    m = nfft > bs ? nfft : bs
    n = m ÷ 2 + 1    # Number of rfft bins (even or odd m)

    # Signal segmentation
    xsig, n_segments = signal_segmentation(x, bs, window_x(bs), overlap)
    ysig = signal_segmentation(y, bs, window_y(bs), overlap)[1]

    Pxy = zeros(Complex{eltype(freq)}, n)
    X = similar(Pxy)
    Y = similar(Pxy)
    # Auto and Cross-spectral densities estimation
    for (xs, ys) in zip(xsig, ysig)

        # FFT of the segments
        if nfft > bs
            X .= rfft(zpad(xs, nfft))
            Y .= rfft(zpad(ys, nfft))
        else
            X .= rfft(xs)
            Y .= rfft(ys)
        end

        # Spectral densities
        @. Pxy += X*conj(Y)
    end

    # Window correction - see `spectral_scale`
    win_x = window_x(bs)
    win_y = window_y(bs)
    scale = spectral_scale(scaling, bs*rms(win_x)*rms(win_y), sum(win_x)*sum(win_y), bs, fs)

    # normalize the periodograms by the window energy and the sampling rate
    Pxy ./= (scale*n_segments)

    # Convert full-spectrum to one-sided spectrum
    # Extracting the positive frequencies
    freqs = rfftfreq(m, fs)

    # Correcting the amplitude of the spectrum
    pxy = iseven(m) ? [Pxy[1]; 2Pxy[2:end-1]; Pxy[end]] : [Pxy[1]; 2Pxy[2:end]]

    useful_freqs = findall(freqs .<= freq[end])

    # Linear scaling
    if scaling == :linear
        @. pxy = sqrt(pxy)
    end

    return pxy[useful_freqs], freqs[useful_freqs]
end

"""
    spectral_scale(scaling::Symbol, energy, amplitude, bs, fs)

Normalization factor of the periodograms computed by `welch` and `csd`, see https://community.sw.siemens.com/s/article/window-correction-factors

**Inputs**
* `scaling`: Scale of the spectral density (`:psd`, `:esd`, `:spectrum` or `:linear`)
* `energy`: Energy of the window(s), i.e. `sum(abs2, window)` for an autopower
* `amplitude`: Square of the sum of the window(s), i.e. `sum(window)^2` for an autopower
* `bs`: Block size
* `fs`: Sampling rate

**Output**
* `scale`: Normalization factor

**Notes**
- PSD: by definition, the double-sided PSD is PSD = Pxx/Δf, where Pxx = abs2.(fft(x))/n^2, where n is the bs and Δf = fs/n. So, PSD = abs2.(fft(x))/(fs*n). Finally, this result must take into account the energy correction factor (ECF) to compensate for the windowing effect and preserve the signal energy. By definition, ECF = 1/rms(window) = sqrt(n/sum(abs2, window)). Therefore, PSD_corrected = PSD*ECF^2 = abs2.(fft(x))/(fs*sum(abs2, window)).
- ESD: ESD = T*PSD, where T = bs/fs is the acquisition block time.
- Spectrum and linear: by definition, the double-sided autopower is Pxx = abs2.(fft(x))/n^2, where n is the bs. This result must take into account the amplitude correction factor (ACF) to compensate for the windowing effect and preserve the signal amplitude. By definition, ACF = 1/mean(window) = n/sum(window). Therefore, Pxx_corrected = Pxx*ACF^2 = abs2.(fft(x))/sum(window)^2.
- An `ArgumentError` is thrown for any other scaling.

Note: This function is not intended to be used directly
"""
spectral_scale(scaling::Symbol, energy, amplitude, bs, fs) = spectral_scale(Val(scaling), energy, amplitude, bs, fs)
spectral_scale(::Val{:psd}, energy, amplitude, bs, fs) = energy*fs
spectral_scale(::Val{:esd}, energy, amplitude, bs, fs) = energy*fs/(bs/fs)
spectral_scale(::Union{Val{:spectrum}, Val{:linear}}, energy, amplitude, bs, fs) = amplitude
spectral_scale(::Val{s}, energy, amplitude, bs, fs) where s = throw(ArgumentError("Scaling :$s not available. Available scalings are :psd, :esd, :spectrum and :linear"))

"""
    spectrum(input_signal, bs, window = hanning; fs = 1, overlap = 0.5,
             nfft = bs)

Estimation of the spectrum of a signal

**Inputs**
* `input_signal::Vector{Real}`: Input signal
* `bs::Int`: Block size
* `window`: Window function (default: hanning)
* `fs::Int`: Sampling rate
* `overlap`: Overlap ratio between the segments
* `nfft::Int`: Number of FFT points (default: bs)

**Outputs**
* `y`: Signal spectrum
* `freq`: Frequency range
"""
function spectrum(input_signal::Vector{T}, bs::Int, window = hanning; fs::Int = 1, overlap = 0.5, nfft::Int = bs) where {T <: Real}

    # FFT Parameters
    (; freq) = FFTParameters(fs, bs, pow2 = false)

    # Check if the overlap ratio is between 0 and 1
    0. ≤ overlap ≤ 1. ? nothing : throw(DomainError("overlap ratio must be between 0 and 1"))

    # Signal segmentation
    signal, n_segments = signal_segmentation(input_signal, bs, window(bs), overlap)

    m = nfft > bs ? nfft : bs

    # Check if the block size is even or odd
    n = m ÷ 2 + 1 # Number of rfft bins (even or odd m)

    y = zeros(Complex{eltype(input_signal)}, n)
    for segment in signal
        if nfft > bs
            y .+= rfft(zpad(segment, nfft))
        else
            y .+= rfft(segment)
        end
    end

    # Averaging + Amplitude normalization + Amplitude correction factor (ACF) due to windowing - ACF = 1/mean(window)
    y ./= n_segments*bs*mean(window(bs))

    # Convert full-spectrum to one-sided spectrum
    # Extracting the positive frequencies
    freqs = rfftfreq(m, fs)

    # Correcting the amplitude of the spectrum
    y .= iseven(m) ? [y[1]; 2y[2:end-1]; y[end]] : [y[1]; 2y[2:end]]

    useful_freqs = findall(freqs .<= freq[end])

    return y[useful_freqs], freqs[useful_freqs]
end

"""
    signal_segmentation(signal, bs, window, overlap)

Segmentation of a signal into blocks

**Inputs**
* `signal`: Signal to be segmented
* `bs::Int`: Size of a block
* `window`: Window function
* `overlap`: Overlap ratio between the segments

**Outputs**
* `segments`: Segmented signal
* `n_segments`: number of segments
"""
function signal_segmentation(signal, bs::Int, window, overlap)
    # Signal length
    n = length(signal)

    # bsength of the overlap segment
    noverlap = floor(Int, bs*overlap)
    step = bs - noverlap

    # number of signal segments
    n_segments = step == 0 ? 1 : floor(Int, (n - bs)/step) + 1

    return [signal[(i - 1)*step .+ (1:bs)].*window for i in 1:n_segments], n_segments
end

"""
    anti_alias(signal, fc; fs = 2fc)

Apply an anti-aliasing filter to a signal

**Inputs**
* `signal`: Signal to be filtered
* `fc`: Cut-off frequency
* `fs`: Sampling rate

**Output**
* `signal`: Filtered signal
"""
function anti_alias(signal, fc; fs = 2fc)
    # nyquist frequency
    fn = fs/2

    # Filter design
    order = 200        # Filter order
    fb = 0.05*fc       # Filter bandwith = 2*fb
    freq_filt = [(0., fc - fb) => 1, (fc, fn) => 0]
    filt_coeff = remez(order, freq_filt, Hz = fs, maxiter = 50)

    return filtfilt(filt_coeff, signal)
end

"""
    zpad(x::AbstractVector, N)
    zpad(x::AbstractMatrix, N)

Zero-pad a vector to a specified length N for usage in RFFT/IRFFT

**Inputs**
- `x`: Input vector or matrix
- `N`: Desired length after zero-padding
- `type`: Padding type
    * `:fft` (default): Zero-padding for direct RFFT
    * `:ifft`: Zero-padding for inverse RFFT

**Output**
- `xpad`: Zero-padded vector or matrix

**Notes**
- If the length of `x` is already greater than or equal to `N`, the original `x` is returned.
- The function supports both vectors and matrices, padding along the last dimension.
"""
function zpad(x::AbstractVector, N, type = :fft)
    nx = length(x)

    if N > nx
        if type == :ifft
            M = iseven(N) ? N ÷ 2 + 1 : (N + 1) ÷ 2
            xpad = [x; zeros(eltype(x), M - nx)]
        else
            xpad = [x; zeros(eltype(x), N - nx)]
        end
    else
        return x
    end

    return xpad
end

function zpad(x::AbstractMatrix, N, type = :fft)
    nx, ny = size(x)

    if N > ny
        if type == :ifft
            M = iseven(N) ? N ÷ 2 + 1 : (N + 1) ÷ 2
            xpad = [x zeros(eltype(x), nx, M - ny)]
        else
            xpad = [x zeros(eltype(x), nx, N - ny)]
        end
    else
        return x
    end

    return xpad
end