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

**Convention**

For an input `x` and an output `y`, the auto- and cross-spectra are defined following the convention of Allemang (University of Cincinnati), where the second signal is conjugated:
* `Gxx = E[X X*]`, `Gyy = E[Y Y*]`
* `Gyx = E[Y X*]` (output/input cross-spectrum), `Gxy = E[X Y*] = conj(Gyx)`
"""
abstract type FRFEstimator end

"""
    FRFType

Abstract type of the way the inputs and outputs are combined by a transfer function estimator (see `SISO` and `MIMO`)
"""
abstract type FRFType end

"""
    SISO()

Single-Input Single-Output estimation: the transfer function of each input/output pair is estimated independently of the other signals (default)

**Note**

If several inputs act simultaneously, the estimate is biased as soon as they are correlated. In that case, use `MIMO()`.
"""
struct SISO <: FRFType end

"""
    MIMO()

Multiple-Input Multiple-Output estimation: the transfer function matrix is estimated from the cross-spectral matrices of all the inputs and outputs, which accounts for the correlation between the inputs

**Note**

The inputs must not be fully correlated and the number of blocks must be at least equal to the number of inputs. In practice, many more blocks are needed to average out the noise.
"""
struct MIMO <: FRFType end

"""
    H1Est(type = SISO())

H1 estimator of the transfer function: H1 = Gyx/Gxx (default). It minimizes the influence of the noise on the output.

**Fields**
* `type::FRFType`: Type of estimation
    * `SISO()`: Each input/output pair is processed independently (default)
    * `MIMO()`: All the inputs and outputs are processed simultaneously

**Note**

With `MIMO()`, H1 = Gyx Gxx⁻¹, where Gyx and Gxx are matrices.
"""
@show_data struct H1Est{T <: FRFType} <: FRFEstimator
    type::T

    H1Est(type::T = SISO()) where {T <: FRFType} = new{T}(type)
end

"""
    H2Est(type = SISO())

H2 estimator of the transfer function: H2 = Gyy/Gxy. It minimizes the influence of the noise on the input.

**Fields**
* `type::FRFType`: Type of estimation
    * `SISO()`: Each input/output pair is processed independently (default)
    * `MIMO()`: All the inputs and outputs are processed simultaneously

**Note**

With `MIMO()`, H2 = Gyy Gxy⁻¹, where Gyy and Gxy are matrices. The number of outputs must be at least equal to the number of inputs. If it is larger, Gxy⁻¹ is a pseudo-inverse, computed after normalizing the outputs to the same power. The outputs are then combined, so that H2 differs from the `SISO()` estimate even for a single input.
"""
@show_data struct H2Est{T <: FRFType} <: FRFEstimator
    type::T

    H2Est(type::T = SISO()) where {T <: FRFType} = new{T}(type)
end

"""
    H3Est(type = SISO())

H3 estimator of the transfer function: arithmetic mean of the H1 and H2 estimators, H3 = (H1 + H2)/2

**Fields**
* `type::FRFType`: Type of estimation
    * `SISO()`: Each input/output pair is processed independently (default)
    * `MIMO()`: All the inputs and outputs are processed simultaneously

**Note**

With `MIMO()`, the number of outputs must be at least equal to the number of inputs, see `H2Est`.
"""
@show_data struct H3Est{T <: FRFType} <: FRFEstimator
    type::T

    H3Est(type::T = SISO()) where {T <: FRFType} = new{T}(type)
end

"""
    HvEst(type = SISO())

Hv estimator of the transfer function. It is the total least-squares solution, which minimizes the influence of the noise on both the input and the output, assuming that the two noises have the same level. It is obtained from the eigenvector associated with the smallest eigenvalue of the matrix [Gxx Gxy; Gyx Gyy], which has a closed form for a single input. The magnitude of Hv lies between those of H1 and H2.

**Fields**
* `type::FRFType`: Type of estimation
    * `SISO()`: Each input/output pair is processed independently (default)
    * `MIMO()`: All the inputs and outputs are processed simultaneously

**Notes**

With `MIMO()`, the eigenvalue problem is solved for each output, with all the inputs.

The Hv estimator depends on the units of the input and output signals, since it assumes that their noise levels are equal. It is equal to `HsEst(1.)`. To get an estimate that does not depend on the units, use `HsEst()`.

**Reference**

[1] H. Vold, J. Crowley and G. T. Rocklin. "New ways of estimating frequency response functions". Sound and Vibration, 18(11), pp. 34-38, 1984.
"""
@show_data struct HvEst{T <: FRFType} <: FRFEstimator
    type::T

    HvEst(type::T = SISO()) where {T <: FRFType} = new{T}(type)
end

"""
    HsEst(s = nothing, type = SISO())
    HsEst(type::FRFType)

Hs (scaled) estimator of the transfer function. It is the total least-squares solution, which minimizes the influence of the noise on both the input and the output, for a given ratio between the noise levels.

**Fields**
* `s`: Scaling factor, such that s² is the ratio between the noise power spectral density on the input and that on the output
    * `nothing` (default): s² = Gxx/Gyy. The input and output are normalized to the same power, so that the estimate does not depend on the units of the signals. In that case, the magnitude of Hs is the geometric mean of those of H1 and H2, |Hs| = sqrt(|H1||H2|), and its phase is that of H1.
    * `s::Real`: Fixed scaling factor (s → 0: H1, s = 1: Hv, s → ∞: H2)
* `type::FRFType`: Type of estimation
    * `SISO()`: Each input/output pair is processed independently (default)
    * `MIMO()`: All the inputs and outputs are processed simultaneously

**Note**

With `MIMO()`, the eigenvalue problem is solved for each output, with all the inputs. For `s = nothing`, each input and the output are normalized to the same power. The limit s → 0 (H1) remains valid, but not the relations with H2, which combines all the outputs.

**Reference**

[1] K. Shin and J. K. Hammond. "Fundamentals of signal processing for sound and vibration engineers". Wiley, 2008.
"""
@show_data struct HsEst{S <: Union{Nothing, Real}, T <: FRFType} <: FRFEstimator
    s::S
    type::T

    function HsEst(s::S = nothing, type::T = SISO()) where {S <: Union{Nothing, Real}, T <: FRFType}
        (s isa Real && s ≤ zero(s)) && throw(DomainError(s, "the scaling factor s must be strictly positive"))

        return new{S, T}(s, type)
    end
end

HsEst(type::FRFType) = HsEst(nothing, type)

"""
    tfestimate(input_signal::AbstractMatrix, output_signal::AbstractMatrix, bs::Int, window_input = hanning, window_output = window_input, alg = H1Est(); fs::Int = 1, overlap = 0., nfft::Int = bs)

    tfestimate(input_signal::AbstractVector, output_signal::AbstractVector, bs::Int, window_input = hanning, window_output = window_input, alg = H1Est(); fs::Int = 1, overlap = 0., nfft::Int = bs)

    tfestimate(input_signal::AbstractMatrix, output_signal::AbstractArray{<:Real, 3}, bs::Int, window_input = hanning, window_output = window_input, alg = H1Est(); fs::Int = 1, overlap = 0., nfft::Int = bs)

    tfestimate(input_signal, output_signal, bs::Int, alg::FRFEstimator; kwargs...)
    tfestimate(input_signal, output_signal, bs::Int, window, alg::FRFEstimator; kwargs...)

Estimation of the one-sided transfer function between two signals

**Inputs**
* `input_signal::AbstractVector` or `AbstractMatrix`: Input signal
* `output_signal::AbstractVector` or `AbstractMatrix`: Output signal

    The signals are vectors (nt) or matrices of size (ni, nt) and (no, nt). If the inputs are applied one after the other in separate tests (e.g. roving hammer test), `output_signal` is an array of size (no, ni, nt), where `output_signal[:, i, :]` contains the responses to `input_signal[i, :]`.
* `bs::Int` Block size
* `window_input`: Window function for the input signal (default: hanning)
* `window_output`: Window function for the output signal (default: same as window_input)
* `alg::FRFEstimator`: Transfer function estimator
    * `H1Est()` (default)
    * `H2Est()`
    * `H3Est()` - h3 = (h1 + h2)/2
    * `HvEst()` - total least-squares estimate
    * `HsEst(s)` - scaled total least-squares estimate

    For matrix signals, each estimator accepts a type, `SISO()` (default) or `MIMO()`, e.g. `H1Est(MIMO())`
* `fs::Int`: Sampling rate (default: 1)
* `overlap::Real`: Overlap ratio between the segments (default: 0.)
* `nfft::Int`: Number of FFT points (default: bs)

**Outputs**
* `H`: Transfer function - size (no, ni, nf) for matrix signals
* `freq`: Frequency range
* `coh`: Coherence - for matrix signals:
    * `SISO()`: ordinary coherence of each input/output pair - size (no, ni, nf)
    * `MIMO()`: multiple coherence of each output, i.e. the fraction of its power linearly explained by all the inputs - size (no, nf)

**Notes**
* The spectra follow the convention of Allemang, see `FRFEstimator`.
* For separate tests (`output_signal` of size (no, ni, nt)), only the `SISO()` type is available, since each test has a single input. `H` and `coh` are of size (no, ni, nf).
* With `SISO()`, the transfer functions are estimated input by input. If several inputs act simultaneously and are correlated, use `MIMO()`.
* Different windows for the input and output signals must only be used for impact tests (force and exponential windows). For random or periodic excitations, they bias the transfer functions and, for random ones, reduce the coherence. No correction is applied.
* An exponential window adds damping to the system. It must be removed from the identified poles: `poles .+ σ`, with `σ = -log(exponential_end)/T`, where `T = (bs - 1)/fs` is the duration of the window.
"""
function tfestimate(input_signal::AbstractMatrix, output_signal::AbstractMatrix, bs::Int, window_input = hanning, window_output = window_input, alg::FRFEstimator = H1Est(); fs::Int = 1, overlap = 0., nfft::Int = bs)

    ni, nti = size(input_signal)
    no, nto = size(output_signal)

    if nti != nto
        throw(DimensionMismatch("Input and output signals must have the same number of time samples"))
    end

    return tfestimate_matrix(alg.type, input_signal, output_signal, bs, window_input, window_output, alg, fs, overlap, nfft)
end

# Separate tests, one per input (e.g. roving hammer test)
function tfestimate(input_signal::AbstractMatrix, output_signal::AbstractArray{<:Real, 3}, bs::Int, window_input = hanning, window_output = window_input, alg::FRFEstimator = H1Est(); fs::Int = 1, overlap = 0., nfft::Int = bs)

    ni, nti = size(input_signal)
    no, nio, nto = size(output_signal)

    if nti != nto
        throw(DimensionMismatch("Input and output signals must have the same number of time samples"))
    end

    if ni != nio
        throw(DimensionMismatch("The second dimension of the output signals ($nio) must be equal to the number of inputs ($ni)"))
    end

    if alg.type isa MIMO
        throw(ArgumentError("The MIMO estimation requires simultaneous inputs. Use SISO() for inputs applied in separate tests"))
    end

    # Each test is a single input test
    res = [tfestimate(input_signal[i:i, :], output_signal[:, i, :], bs, window_input, window_output, alg; fs = fs, overlap = overlap, nfft = nfft) for i in 1:ni]

    H = reduce(hcat, [r[1] for r in res])
    coh = reduce(hcat, [r[3] for r in res])

    return H, res[1][2], coh
end

"""
    tfestimate_matrix(type::FRFType, input_signal, output_signal, bs, window_input, window_output, alg, fs, overlap, nfft)

Estimation of the transfer functions between several inputs and outputs. The method dispatches on the type of estimation (`SISO` or `MIMO`).

Note: This function is not intended to be used directly
"""
function tfestimate_matrix(::SISO, input_signal, output_signal, bs, window_input, window_output, alg, fs, overlap, nfft)
    ni = size(input_signal, 1)
    no = size(output_signal, 1)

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

function tfestimate_matrix(::MIMO, input_signal, output_signal, bs, window_input, window_output, alg, fs, overlap, nfft)
    ni = size(input_signal, 1)
    no = size(output_signal, 1)

    # Check if the overlap ratio is between 0 and 1
    0. ≤ overlap ≤ 1. ? nothing : throw(DomainError(overlap, "overlap ratio must be between 0 and 1"))

    if alg isa Union{H2Est, H3Est} && no < ni
        throw(ArgumentError("The MIMO H2 and H3 estimators require at least as many outputs as inputs ($no outputs, $ni inputs)"))
    end

    # Estimate the number of fft points
    (; freq) = FFTParameters(fs, bs)
    m = nfft > bs ? nfft : bs
    freqs = rfftfreq(m, fs)
    useful_freqs = findall(freqs .<= freq[end])
    nf = length(useful_freqs)

    # Signal segmentation
    win_input = window_input(bs)
    win_output = window_output(bs)
    input_segments = [signal_segmentation(xi, bs, win_input, overlap)[1] for xi in eachrow(input_signal)]
    output_segments = [signal_segmentation(yj, bs, win_output, overlap)[1] for yj in eachrow(output_signal)]
    n_segments = length(input_segments[1])

    # The rank of Gxx is at most equal to the number of blocks
    if n_segments < ni
        throw(ArgumentError("The MIMO estimation requires at least as many blocks as inputs ($n_segments blocks, $ni inputs)"))
    end

    # Cross-spectral matrices - Allemang convention
    C = Complex{eltype(freq)}
    X = zeros(C, ni, nf)
    Y = zeros(C, no, nf)
    Gxx = zeros(C, ni, ni, nf)      # E[X X^H]
    Gyy = zeros(C, no, no, nf)      # E[Y Y^H]
    Gyx = zeros(C, no, ni, nf)      # E[Y X^H]

    segment_fft(seg) = nfft > bs ? rfft(zpad(seg, nfft)) : rfft(seg)
    @views for k in 1:n_segments
        for i in 1:ni
            X[i, :] .= segment_fft(input_segments[i][k])[useful_freqs]
        end

        for j in 1:no
            Y[j, :] .= segment_fft(output_segments[j][k])[useful_freqs]
        end

        for f in 1:nf
            mul!(Gxx[:, :, f], X[:, f], X[:, f]', true, true)
            mul!(Gyy[:, :, f], Y[:, f], Y[:, f]', true, true)
            mul!(Gyx[:, :, f], Y[:, f], X[:, f]', true, true)
        end
    end

    Gxx ./= n_segments
    Gyy ./= n_segments
    Gyx ./= n_segments

    # Transfer function and multiple coherence - No window energy correction is needed, as in the SISO case
    H = similar(Gyx)
    coh = similar(real(Gyx), no, nf)
    n_deficient = 0
    @views for f in 1:nf
        spec = MIMOSpectra(Gxx[:, :, f], Gyy[:, :, f], Gyx[:, :, f])
        Hf, deficient = frf_estimate_mimo(alg, spec)
        H[:, :, f] .= Hf
        coh[:, f] .= multiple_coherence(spec)
        n_deficient += deficient
    end

    if n_deficient > 0
        @warn "The cross-spectral matrices are rank deficient for $n_deficient frequency lines out of $nf (e.g. fully correlated inputs or no energy). The minimum-norm estimate of the transfer function is returned for these lines."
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
    Gyx = zeros(Complex{eltype(freq)}, n)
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
        @. Gyx += Y*conj(X)      # Cross-spectrum Gyx = E[Y X*] (Allemang convention), so that H1 = Gyx/Gxx = Y/X
    end

    # Averaging correction
    Gxx ./= n_segments
    Gyy ./= n_segments
    Gyx ./= n_segments

    # Note: no window energy correction is applied here. Transfer functions and coherence are ratios of spectral densities: with identical windows, the corrections cancel out. For impact testing (force/exponential windows), both windows are equal at the time of the impact, so that applying the corrections would bias the estimate by rms(window_input)/rms(window_output). For the other excitations, different windows bias the estimate, but this bias is not removed by these corrections.

    # Tranfer function estimation
    frf_estimate!(H, alg, real(Gxx), real(Gyy), Gyx)

    # Coherence calculation - coh = H1/H2
    @. coh = abs2(Gyx)/real(Gxx*Gyy)

    # Convert full-spectrum to one-sided spectrum
    # Extracting the positive frequencies
    freqs = rfftfreq(m, fs)

    useful_freqs = findall(freqs .<= freq[end])

    return H[useful_freqs], freqs[useful_freqs], coh[useful_freqs]
end

# Convenience methods: the estimator can be given without specifying the windows
for (Tx, Ty) in ((:AbstractVector, :AbstractVector), (:AbstractMatrix, :AbstractMatrix), (:AbstractMatrix, :(AbstractArray{<:Real, 3})))
    @eval begin
        tfestimate(input_signal::$Tx, output_signal::$Ty, bs::Int, alg::FRFEstimator; kwargs...) = tfestimate(input_signal, output_signal, bs, hanning, hanning, alg; kwargs...)

        tfestimate(input_signal::$Tx, output_signal::$Ty, bs::Int, window_input, alg::FRFEstimator; kwargs...) = tfestimate(input_signal, output_signal, bs, window_input, window_input, alg; kwargs...)
    end
end

"""
    steady_blocks(x, bs; ndiscard = 1)
    steady_blocks(x, bs, nperiods; ndiscard = 1)

Extract the blocks in steady state from signals measured with a periodic excitation, e.g. `PeriodicRandom`, `PseudoRandom`, a repeated swept sine or a stepped sine

**Inputs**
* `x::AbstractVector` or `AbstractMatrix`: Signal (nt), or signals of size (nc, nt)
* `bs::Int`: Block size. A block must contain a whole number of periods of the excitation.
* `nperiods::Int`: Number of identical blocks before the excitation changes, i.e. before a new random signal is drawn or before the next step of a stepped sine. By default, the same block is repeated during the whole measurement, i.e. `nperiods = nt ÷ bs`.
* `ndiscard::Int`: Number of blocks discarded each time the excitation changes, also called delay blocks (default: 1)

**Output**
* `xs`: Signal(s) made of the `nperiods - ndiscard` last blocks of each group of `nperiods` blocks. An incomplete group at the end of the signals is ignored.

**Notes**
* The first sample of `x` must be the beginning of the first period.
* The same call must be applied to the input and output signals. The FRFs are then estimated without window nor overlap: `tfestimate(xs, ys, bs, rect; fs = fs)`. A Hann window would mix the neighboring frequency lines, and overlapping blocks would straddle two groups: both bias the FRFs.
* With a stepped sine, the FRFs are only valid at the excited frequency lines.
* This function is not suited to `BurstRandom` nor to an impact, whose transient response is part of the measurement.
* The transient response decays as exp(-ξωT), where T is the duration of a block. To reduce it by a factor ε, `ndiscard` must be at least equal to log(1/ε)/(ξωT), for the lowest value of ξω among the modes in the frequency band.

**Example**
```julia
exc = PeriodicRandom(0., 0., 60., period = bs/fs, nperiods = 3)
F = excitation(exc, t)
# ... measurement or simulation of the response y
H, freq, coh = tfestimate(steady_blocks(F, bs, 3), steady_blocks(y, bs, 3), bs, rect; fs = fs)

# Same period repeated during the whole measurement, e.g. PseudoRandom or a repeated swept sine
H, freq, coh = tfestimate(steady_blocks(F, bs), steady_blocks(y, bs), bs, rect; fs = fs)
```

**Reference**

[1] A. W. Phillips and R. J. Allemang, "An overview of MIMO-FRF excitation/averaging/processing techniques", Journal of Sound and Vibration, 262(3), 651-675, 2003.
"""
function steady_blocks(x::AbstractVecOrMat, bs::Int, nperiods::Int; ndiscard::Int = 1)
    bs ≥ 1 || throw(ArgumentError("The block size must be at least equal to 1"))
    ndiscard ≥ 0 || throw(ArgumentError("The number of discarded blocks must be positive"))
    ndiscard < nperiods || throw(ArgumentError("The number of discarded blocks ($ndiscard) must be lower than the number of periods ($nperiods)"))

    nt = size(x, ndims(x))
    group = bs*nperiods
    if nt < group
        throw(ArgumentError("The signals must contain at least one group of $nperiods blocks ($nt samples, $group required)"))
    end

    samples = [k for first_sample in 0:group:nt - group for k in first_sample + ndiscard*bs + 1:first_sample + group]

    return x isa AbstractVector ? x[samples] : x[:, samples]
end

function steady_blocks(x::AbstractVecOrMat, bs::Int; ndiscard::Int = 1)
    bs ≥ 1 || throw(ArgumentError("The block size must be at least equal to 1"))

    nblocks = size(x, ndims(x)) ÷ bs
    if nblocks ≤ ndiscard
        throw(ArgumentError("The number of discarded blocks ($ndiscard) must be lower than the number of blocks of the signals ($nblocks)"))
    end

    return steady_blocks(x, bs, nblocks; ndiscard)
end

"""
    effective_averages(nt, bs, window_input = hanning, window_output = window_input; overlap = 0.)

Effective number of averages, i.e. the number of independent blocks that would lead to the same variance of the spectral estimates as the blocks used by `tfestimate`

**Inputs**
* `nt::Int`: Number of time samples of the signals
* `bs::Int`: Block size
* `window_input`: Window function for the input signal (default: hanning)
* `window_output`: Window function for the output signal (default: same as window_input)
* `overlap::Real`: Overlap ratio between the segments (default: 0.)

**Output**
* `navg`: Effective number of averages

**Note**

Without overlap, `navg` is the number of blocks. Otherwise, it is smaller, because the blocks share samples and are thus correlated.

**Reference**

[1] P. D. Welch. "The use of fast Fourier transform for the estimation of power spectra: A method based on time averaging over short, modified periodograms". IEEE Transactions on Audio and Electroacoustics, 15(2), pp. 70-73, 1967.
"""
function effective_averages(nt::Int, bs::Int, window_input = hanning, window_output = window_input; overlap = 0.)
    0. ≤ overlap ≤ 1. ? nothing : throw(DomainError(overlap, "overlap ratio must be between 0 and 1"))
    nt < bs && throw(ArgumentError("The signals must be at least as long as one block ($nt samples, block size of $bs)"))

    segments, n = signal_segmentation(1:nt, bs, ones(Int, bs), overlap)
    n == 1 && return 1.

    # Correlation between two blocks shifted by k steps, i.e. product of those of the input and output signals. It is zero if the blocks do not share any sample.
    step = segments[2][1] - segments[1][1]
    correlation(win, k) = dot(win[1:bs - k*step], win[1 + k*step:bs])/sum(abs2, win)
    win_input = window_input(bs)
    win_output = window_output(bs)
    ρ(k) = k*step < bs ? correlation(win_input, k)*correlation(win_output, k) : 0.

    return n/(1 + 2sum((1 - k/n)*ρ(k) for k in 1:n-1))
end

"""
    frf_variance(H, coh, navg, alg = H1Est())

    frf_variance(H, coh, Gxx, navg, alg = H1Est(MIMO()))

Variance of the transfer functions estimated by `tfestimate`, computed from the coherence and the number of averages

**Inputs**
* `H`: Transfer function(s)
* `coh`: Coherence
    * `SISO()`: Ordinary coherence, of the same size as `H`
    * `MIMO()`: Multiple coherence - size (no, nf)
* `Gxx`: Cross-spectral matrix of the inputs, only for `MIMO()` (see `frf_covariance`) - size (ni, ni, nf)
* `navg::Real`: Number of averages (see `effective_averages` if the blocks overlap)
* `alg::FRFEstimator`: Estimator used to compute `H`
    * `SISO()`: All the estimators (default: `H1Est()`)
    * `MIMO()`: `H1Est(MIMO())` only

**Output**
* `varH`: Variance of `H`, defined as E[|H - E[H]|²], of the same size as `H`

**Notes**
* The variance is that of the complex transfer function, i.e. the sum of the variances of its real and imaginary parts. For `H1Est()` and `H2Est()`, each part has a variance `varH/2`, and the standard deviation of the magnitude is `sqrt(varH/2)`, that of the phase being `sqrt(varH/2)/|H|` (in rad).
* For `H1Est()` and `H2Est()`, varH = |H|²(1 - γ²)/(γ²(navg - 1)). For the other estimators, the variance is obtained by a first-order propagation of the errors of the spectra, assumed to be Gaussian signals.
* Only the random error is estimated. The bias due to the leakage, to the noise on the input (H1) or on the output (H2), or to other correlated inputs, is not included.
* The approximation requires (1 - γ²)/(γ² navg) << 1, i.e. enough averages when the coherence is low.
* For `H1Est(MIMO())`, the multiple coherence is not sufficient: the variance also depends on the correlation between the inputs, given by `Gxx`. It is the diagonal of the covariance computed by `frf_covariance`.

**References**

[1] J. S. Bendat. "Statistical errors in measurement of coherence functions and input/output quantities". Journal of Sound and Vibration, 59(3), pp. 405-421, 1978.

[2] J. S. Bendat and A. G. Piersol. "Random data: Analysis and measurement procedures". 4th Edition, Wiley, 2010.
"""
function frf_variance(H::AbstractArray{<:Number}, coh::AbstractArray{<:Real}, navg::Real, alg::FRFEstimator = H1Est())
    if alg.type isa MIMO
        throw(ArgumentError("The multiple coherence is not sufficient to compute the variance of the MIMO() estimators. For H1Est(MIMO()), use frf_variance(H, coh, Gxx, navg), where Gxx is the cross-spectral matrix of the inputs"))
    end

    if size(H) != size(coh)
        throw(DimensionMismatch("The transfer functions and the coherence must have the same size"))
    end

    navg > 1 || throw(ArgumentError("At least two averages are required to estimate the variance"))

    return map((h, γ²) -> abs2(h)*relative_variance(alg, abs(h), γ²)/(navg - 1), H, coh)
end

function frf_variance(H::AbstractArray{<:Number, 3}, coh::AbstractMatrix{<:Real}, Gxx::AbstractArray{<:Number, 3}, navg::Real, alg::FRFEstimator = H1Est(MIMO()))
    covH = frf_covariance(H, coh, Gxx, navg, alg)

    return [real(covH[o, i, i, f]) for o in axes(H, 1), i in axes(H, 2), f in axes(H, 3)]
end

"""
    frf_covariance(H, coh, Gxx, navg, alg = H1Est(MIMO()))

Covariance between the transfer functions of each output, estimated by `tfestimate` with several simultaneous inputs

**Inputs**
* `H`: Transfer functions - size (no, ni, nf)
* `coh`: Multiple coherence - size (no, nf)
* `Gxx`: Cross-spectral matrix of the inputs - size (ni, ni, nf)
* `navg::Real`: Number of averages, greater than the number of inputs (see `effective_averages` if the blocks overlap)
* `alg::FRFEstimator`: Estimator used to compute `H`. Only `H1Est(MIMO())` is available.

**Output**
* `covH`: Covariance of the errors δH of the transfer functions, defined as `covH[o, i, j, f] = E[δH[o, i, f] δH[o, j, f]*]` - size (no, ni, ni, nf)

**Notes**
* `Gxx` is given by `csd(x, x, bs, window; fs, overlap, nfft)`, where `x` contains the inputs. The parameters must be those of `tfestimate`. In particular, `overlap` must be given to both functions, since its default value is 0 for `tfestimate` and 0.5 for `csd`. The scale of `Gxx` has no influence, but `scaling = :linear` must not be used.
* The covariance is that of the complex transfer functions, whose errors are equally distributed between the real and imaginary parts. See `frf_variance` for the validity of the approximation.
* The errors are assumed to come from the noise on the outputs. The covariance between the transfer functions of two different outputs, due e.g. to an unmeasured excitation, is not computed.
* If the inputs are fully correlated at some frequencies, their contributions cannot be separated. The variances are then infinite, and the covariances between inputs are set to zero.

**Reference**

[1] J. S. Bendat and A. G. Piersol. "Random data: Analysis and measurement procedures". 4th Edition, Wiley, 2010.
"""
function frf_covariance(H::AbstractArray{<:Number, 3}, coh::AbstractMatrix{<:Real}, Gxx::AbstractArray{<:Number, 3}, navg::Real, ::H1Est{MIMO} = H1Est(MIMO()))
    no, ni, nf = size(H)

    if size(coh) != (no, nf)
        throw(DimensionMismatch("The multiple coherence must be of size (no, nf) = ($no, $nf)"))
    end

    if size(Gxx) != (ni, ni, nf)
        throw(DimensionMismatch("The cross-spectral matrix of the inputs must be of size (ni, ni, nf) = ($ni, $ni, $nf)"))
    end

    navg > ni || throw(ArgumentError("The number of averages must be greater than the number of inputs"))

    T = float(real(promote_type(eltype(H), eltype(coh), eltype(Gxx))))
    covH = zeros(Complex{T}, no, ni, ni, nf)
    n_deficient = 0
    @views for f in 1:nf
        G = Gxx[:, :, f]

        # Inputs normalized to unit power, so that the detection of rank-deficient matrices does not depend on their units
        dx = [iszero(g) ? one(g) : sqrt(g) for g in real(diag(G))]
        λ, U = eigen(Hermitian(G./(dx.*dx')))
        deficient = λ[1] ≤ MIMO_RTOL*λ[end]
        n_deficient += deficient

        # Transpose of Gxx⁻¹
        Gi = deficient ? zero(U) : conj.((U./λ')*U'./(dx.*dx'))

        for o in 1:no
            # Autopower of the noise on the output: Gvv = (1 - γ²)Gyy, with γ²Gyy = H Gxx H^H
            h = H[o, :, f]
            γ² = min(coh[o, f], one(T))     # Rounding errors
            Gvv = (1 - γ²)/γ²*real(dot(conj.(h), G, conj.(h)))

            if deficient || !isfinite(Gvv)
                covH[o, :, :, f][diagind(Gi)] .= T(Inf)
            else
                # E[δH_i δH_j*] = Gvv (Gxx⁻¹)_ji/(navg - ni)
                @. covH[o, :, :, f] = Gvv*Gi/(navg - ni)
            end
        end
    end

    if n_deficient > 0
        @warn "The inputs are fully correlated at $n_deficient frequency line(s). The variance of the transfer functions is infinite at these frequencies."
    end

    return covH
end

function frf_covariance(::AbstractArray{<:Number, 3}, ::AbstractMatrix{<:Real}, ::AbstractArray{<:Number, 3}, ::Real, ::FRFEstimator)
    throw(ArgumentError("The covariance of the transfer functions is only available for H1Est(MIMO())"))
end

"""
    relative_variance(alg::FRFEstimator, h, γ²)

Variance of the transfer function of magnitude `h`, estimated with `alg`, divided by h² and for one average

To the first order, the relative variance is the sum of the variances of ln|H| and of the phase of H. The latter is the phase of Gyx for all the estimators.

Note: This function is not intended to be used directly
"""
function relative_variance(alg::FRFEstimator, h, γ²)
    γ² = min(γ², one(γ²))   # Rounding errors
    cx, cy, cyx = log_sensitivities(alg, h, γ²)

    # (Co)variances of ln(Gxx), ln(Gyy) and ln|Gyx| for one average: var(ln Gxx) = var(ln Gyy) = 1,
    # var(ln|Gyx|) = (1 + 1/γ²)/2, cov(ln Gxx, ln Gyy) = γ², cov(ln Gxx, ln|Gyx|) = cov(ln Gyy, ln|Gyx|) = 1.
    # The terms are arranged so that the variance vanishes for γ² = 1, since cx + cy + cyx = 0 in that case
    noise = (1 - γ²)/2γ²
    var_mag = (cx + cy + cyx)^2 + cyx^2*noise - 2cx*cy*(1 - γ²)
    var_phase = noise

    return var_mag + var_phase
end

"""
    log_sensitivities(alg::FRFEstimator, h, γ²)

Derivatives of ln|H| with respect to ln(Gxx), ln(Gyy) and ln|Gyx| for the estimator `alg`, given the magnitude `h` of the transfer function and the coherence

Note: This function is not intended to be used directly
"""
log_sensitivities(::H1Est, h, γ²) = (-1., 0., 1.)
log_sensitivities(::H2Est, h, γ²) = (0., 1., -1.)
log_sensitivities(::H3Est, h, γ²) = (-γ²/(1 + γ²), 1/(1 + γ²), (γ² - 1)/(1 + γ²))
log_sensitivities(::HvEst, h, γ²) = log_sensitivities(HsEst(1.), h, γ²)
log_sensitivities(::HsEst{Nothing}, h, γ²) = (-0.5, 0.5, 0.)

# Hs is the positive root of s²|Gyx|h² - (s²Gyy - Gxx)h - |Gyx| = 0
function log_sensitivities(alg::HsEst{<:Real}, h, γ²)
    s² = alg.s^2

    # a = Gxx/|Gyx| and b = s²Gyy/|Gyx|, such that b - a = d and ab = s²/γ²
    d = s²*h - 1/h
    r = sqrt(d^2 + 4s²/γ²)
    a, b = d > 0 ? (2s²/(γ²*(r + d)), (r + d)/2) : ((r - d)/2, 2s²/(γ²*(r - d)))

    return (-a, b, 1/h - s²*h)./(s²*h + 1/h)
end

"""
    frf_estimate!(H, alg::FRFEstimator, Gxx, Gyy, Gyx)

Compute in place the transfer function `H` from the auto-spectra `Gxx`, `Gyy` and the cross-spectrum `Gyx = E[Y X*]`, using the estimator `alg`

Note: This function is not intended to be used directly
"""
frf_estimate!(H, ::H1Est, Gxx, Gyy, Gyx) = @. H = Gyx/Gxx

# H2 = Gyy/Gxy, with Gxy = conj(Gyx)
frf_estimate!(H, ::H2Est, Gxx, Gyy, Gyx) = @. H = Gyy/conj(Gyx)

# H3 = (H1 + H2)/2 - Arithmetic mean
frf_estimate!(H, ::H3Est, Gxx, Gyy, Gyx) = @. H = (abs2(Gyx) + Gyy*Gxx)/2(Gxx*conj(Gyx))

frf_estimate!(H, ::HvEst, Gxx, Gyy, Gyx) = frf_estimate!(H, HsEst(1.), Gxx, Gyy, Gyx)

# Normalized Hs: s² = Gxx/Gyy, so that Hs = Gyx sqrt(Gyy/Gxx)/|Gyx|
frf_estimate!(H, ::HsEst{Nothing}, Gxx, Gyy, Gyx) = @. H = Gyx*sqrt(Gyy/Gxx)/abs(Gyx)

frf_estimate!(H, alg::HsEst{<:Real}, Gxx, Gyy, Gyx) = @. H = hs_estimate(Gxx, Gyy, Gyx, alg.s^2)

"""
    hs_estimate(Gxx, Gyy, Gyx, s²)

Closed-form total least-squares estimate of the transfer function at one frequency, for a ratio s² between the noise power spectral density on the input and that on the output:

Hs = (s²Gyy - Gxx + sqrt((s²Gyy - Gxx)² + 4s²|Gyx|²))/(2s²Gxy)

The two equivalent forms below avoid the cancellation in the numerator (a ≤ 0) and in the denominator (a > 0).

Note: This function is not intended to be used directly
"""
function hs_estimate(Gxx, Gyy, Gyx, s²)
    a = s²*Gyy - Gxx
    r = sqrt(a^2 + 4s²*abs2(Gyx))

    return a ≤ zero(a) ? 2Gyx/(r - a) : (a + r)/(2s²*conj(Gyx))
end

# Relative tolerance under which the cross-spectral matrices, normalized to unit power, are considered rank deficient
const MIMO_RTOL = 1e-10

"""
    MIMOSpectra(Gxx, Gyy, Gyx)

Cross-spectral matrices of the inputs and outputs at one frequency

The signals are normalized to unit power, so that the detection of rank-deficient matrices does not depend on their units.

**Fields**
* `Gxx`, `Gyy`, `Gyx`: Cross-spectral matrices
* `dx`, `dy`: RMS spectra of the inputs and outputs (1 if the signal has no energy)
* `Cyx`: Normalized cross-spectral matrix between the outputs and the inputs
* `λ`, `U`: Non-zero eigenvalues and corresponding eigenvectors of the normalized matrix of the inputs

Note: This structure is not intended to be used directly
"""
struct MIMOSpectra{TG <: AbstractMatrix, TC <: AbstractMatrix, TR <: AbstractVector}
    Gxx::TG
    Gyy::TG
    Gyx::TG
    dx::TR
    dy::TR
    Cyx::TC
    λ::TR
    U::TC

    function MIMOSpectra(Gxx::TG, Gyy::TG, Gyx::TG) where {TG <: AbstractMatrix}
        rms_spectrum(G) = [iszero(g) ? one(g) : sqrt(g) for g in real(diag(G))]
        dx = rms_spectrum(Gxx)
        dy = rms_spectrum(Gyy)
        Cyx = Gyx./(dy.*dx')

        λ, U = eigen(Hermitian(Gxx./(dx.*dx')))
        pos = findall(λ .> MIMO_RTOL*max(λ[end], zero(λ[end])))
        λr = λ[pos]
        Ur = U[:, pos]

        return new{TG, typeof(Cyx), typeof(dx)}(Gxx, Gyy, Gyx, dx, dy, Cyx, λr, Ur)
    end
end

"""
    frf_estimate_mimo(alg::FRFEstimator, spec::MIMOSpectra)

Compute the transfer function matrix at one frequency from the cross-spectral matrices `spec`, using the estimator `alg`

**Outputs**
* `H`: Transfer function matrix
* `deficient`: `true` if the matrix to be inverted is rank deficient. In that case, `H` is the minimum-norm estimate.

Note: This function is not intended to be used directly
"""
function frf_estimate_mimo(::H1Est, spec::MIMOSpectra)
    (; dx, dy, Cyx, λ, U) = spec

    # H1 = Gyx Gxx⁻¹
    H = dy.*((Cyx*U)./λ')*U'./dx'

    return H, length(λ) < length(dx)
end

function frf_estimate_mimo(::H2Est, spec::MIMOSpectra)
    (; Gyy, dx, dy, Cyx) = spec

    # H2 = Gyy Gxy⁻¹
    F = svd(Matrix(Cyx'))
    r = count(>(MIMO_RTOL*F.S[1]), F.S)
    H = (Gyy./dy')*F.V[:, 1:r]./F.S[1:r]'*F.U[:, 1:r]'./dx'

    return H, r < length(dx)
end

function frf_estimate_mimo(::H3Est, spec::MIMOSpectra)
    H1, deficient1 = frf_estimate_mimo(H1Est(), spec)
    H2, deficient2 = frf_estimate_mimo(H2Est(), spec)

    return (H1 .+ H2)./2, deficient1 || deficient2
end

frf_estimate_mimo(::HvEst, spec::MIMOSpectra) = tls_mimo(spec, one.(spec.dx), one.(spec.dy))

frf_estimate_mimo(::HsEst{Nothing}, spec::MIMOSpectra) = tls_mimo(spec, spec.dx, spec.dy)

frf_estimate_mimo(alg::HsEst{<:Real}, spec::MIMOSpectra) = tls_mimo(spec, alg.s*one.(spec.dx), one.(spec.dy))

"""
    tls_mimo(spec::MIMOSpectra, wx, wy)

Total least-squares estimate of the transfer function matrix at one frequency, where `wx` and `wy` are proportional to the noise levels on the inputs and outputs

For each output, let v = [vx; vy] be the eigenvector associated with the smallest eigenvalue μ of the matrix [Gxx Gxy; Gyx Gyy], built from the signals divided by their noise levels. The transfer functions are -vx^H/vy^*. From the first row of the eigenvalue problem, they are also equal to Gyx (Gxx - μI)⁻¹, which is the form used here because it is more accurate when the input and output have very different amplitudes.

Note: This function is not intended to be used directly
"""
function tls_mimo(spec::MIMOSpectra, wx, wy)
    (; Gxx, Gyy, Gyx, dx, U) = spec

    ni = length(dx)
    r = size(U, 2)
    deficient = r < ni

    # Signals divided by their noise levels
    A = Gxx./(wx.*wx')
    B = Gyx./(wy.*wx')

    # If the inputs are fully correlated, the problem is solved in the subspace that they span
    if deficient
        Q = Matrix(qr((dx./wx).*U).Q)[:, 1:r]
        A = Q'*A*Q
        B = B*Q
    end

    H = similar(B)
    for p in axes(B, 1)
        b = B[p:p, :]
        M = [A b'; b real(Gyy[p, p])/wy[p]^2]
        μ = eigvals(Hermitian(M))[1]
        H[p:p, :] .= b/(A - μ*I)
    end

    deficient ? H = H*Q' : nothing

    return wy.*H./wx', deficient
end

"""
    multiple_coherence(spec::MIMOSpectra)

Multiple coherence of each output at one frequency: γ² = Gyx Gxx⁻¹ Gxy/Gyy

Note: This function is not intended to be used directly
"""
function multiple_coherence(spec::MIMOSpectra)
    (; Cyx, λ, U) = spec

    # Rounding errors can lead to values slightly greater than 1
    return min.(vec(sum(abs2.(Cyx*U)./λ', dims = 2)), 1.)
end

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

The cross-spectral density follows the convention of Allemang (University of Cincinnati), where the second signal is conjugated: `Gxy = E[X Y*]`. For an input `x` and an output `y`, the H1 estimator of the transfer function is thus `csd(y, x)./welch(x)`.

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
* `pxy`: Cross-spectral density - For matrices `x` (nx x nt) and `y` (ny x nt), `pxy` is of size (nx, ny, nf), with `pxy[i, j, :] = csd(x[i, :], y[j, :])`. In particular, `csd(y, y)` is the Hermitian matrix `E[Y Y^H]`.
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

    # Compute cross-spectral density - Pxy[i, j, :] = E[X_i Y_j*]
    Pxy = similar(complex.([1.], [1.]), ni, no, nf)
    for (i, xi) in enumerate(eachrow(x))
        for (j, yj) in enumerate(eachrow(y))
            Pxy[i, j, :] = csd(xi, yj, bs, window_x, window_y; fs = fs, overlap = overlap, nfft = nfft, scaling = scaling)[1]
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
        @. Pxy += X*conj(Y)      # Gxy = E[X Y*] (Allemang convention)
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