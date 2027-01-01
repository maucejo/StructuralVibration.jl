# Computations of `measurement_app`, without any dependency on GLMakie so that they can be tested automatically. They are not exported.

"""
    MeasurementSetup(; kwargs...)

Parameters of the simulated measurement of an accelerance

The structure is a 1-DOF system of mass 1 kg, or a symmetric 2-DOF system composed of two masses of 1 kg. The force and the acceleration are measured on the same mass.

**Fields**
* `fs::Int`: Sampling rate of the acquisition system (Hz) (default: 256)
* `oversampling::Int`: Ratio between the sampling rate of the simulated physical signals and `fs` (default: 8). The force contains frequencies up to `oversampling*fs/2`, so that the aliasing is reproduced.
* `fn::Vector{Float64}`: Natural frequencies, one per degree of freedom (Hz) (default: [20.])
* `ξ::Float64`: Damping ratio of the modes (default: 0.02)
* `excitation`: Type of excitation: `ColoredNoise`, `BurstRandom`, `PeriodicRandom` (default) or `PseudoRandom`
* `force::Float64`: Standard deviation of the force (N) (default: 10)
* `sensitivity::Float64`: Sensitivity of the accelerometer (V/(m/s²)) (default: 0.01)
* `force_noise::Float64`, `acc_noise::Float64`: Amplitude spectral densities of the noise of the force sensor (N/√Hz) and of the accelerometer (m/s²/√Hz) (default: 0)
* `filter::AntiAliasing`: Anti-aliasing filter (default: `LinearPhaseFilter()`)
* `range::Float64`: Full scale of the converter (V) (default: 10)
* `nbits::Int`: Number of bits of the converter (default: 24)
* `bs::Int`: Block size (default: 1024)
* `navg::Int`: Number of blocks used for the estimation, before overlap (default: 20)
* `window`: Window function (default: `rect`)
* `overlap::Float64`: Overlap ratio (default: 0)
* `steady::Bool`: Remove the transient blocks of the periodic excitations (default: true)
* `estimator::FRFEstimator`: FRF estimator (default: `H1Est()`)

Note: This structure is not intended to be used directly
"""
Base.@kwdef struct MeasurementSetup{E, F <: AntiAliasing, W, A <: FRFEstimator}
    fs::Int = 256
    oversampling::Int = 8
    fn::Vector{Float64} = [20.]
    ξ::Float64 = 0.02
    excitation::Type{E} = PeriodicRandom
    force::Float64 = 10.
    sensitivity::Float64 = 0.01
    force_noise::Float64 = 0.
    acc_noise::Float64 = 0.
    filter::F = LinearPhaseFilter()
    range::Float64 = 10.
    nbits::Int = 24
    bs::Int = 1024
    navg::Int = 20
    window::W = rect
    overlap::Float64 = 0.
    steady::Bool = true
    estimator::A = H1Est()
end

# Sensitivity of the force sensor (V/N)
const FORCE_SENSITIVITY = 0.01

"""
    MeasurementResult

Results of `simulate_measurement`

**Fields**
* `t`: Time vector of the last measured block (s)
* `force`, `acc`: Force (N) and acceleration (m/s²) measured during this block
* `limits`: Largest force and acceleration that the converter can measure
* `overload`: Saturation of the force and acceleration channels
* `freq`: Frequencies, except 0 Hz
* `H`, `coh`: Estimated accelerance and coherence
* `lower`, `upper`: Bounds of the 95 % interval of the magnitude
* `H_exact`: Exact accelerance
* `navg`: Effective number of averages

Note: This structure is not intended to be used directly
"""
struct MeasurementResult
    t::Vector{Float64}
    force::Vector{Float64}
    acc::Vector{Float64}
    limits::Tuple{Float64, Float64}
    overload::Tuple{Bool, Bool}
    freq::Vector{Float64}
    H::Vector{ComplexF64}
    coh::Vector{Float64}
    lower::Vector{Float64}
    upper::Vector{Float64}
    H_exact::Vector{ComplexF64}
    navg::Float64
end

"""
    driving_point_accelerance(fn, ξ, freq)

Driving-point accelerance of a 1-DOF system of mass 1 kg, or of a symmetric 2-DOF system composed of two masses of 1 kg

Note: This function is not intended to be used directly
"""
function driving_point_accelerance(fn, ξ, freq)
    # Mass-normalized mode shapes: 1 for one mass, [1, 1]/√2 and [1, -1]/√2 for two masses
    Φ = fill(1/sqrt(length(fn)), 1, length(fn))

    return solve(ModalFRFProblem(2π*fn, ξ, freq, Φ, Φ), quantity = Acceleration(), progress = false).u[1, 1, :]
end

"""
    measurement_force(excitation, σ, T, nblocks, t)

Force of standard deviation `σ`, where `T` is the duration of a block and `nblocks` the number of blocks

Note: This function is not intended to be used directly
"""
measurement_force(::Type{ColoredNoise}, σ, T, nblocks, t) = excitation(ColoredNoise(0., 0., nblocks*T, σ, color = :white), t)
measurement_force(::Type{E}, σ, T, nblocks, t) where {E} = excitation(E(0., 0., nblocks*T, σ, period = T), t)

# Number of recorded blocks required to keep navg blocks, and corresponding processing
recorded_blocks(::Type, navg, steady) = navg
recorded_blocks(::Type{<:Union{ColoredNoise, PseudoRandom}}, navg, steady) = steady ? navg + 1 : navg
recorded_blocks(::Type{PeriodicRandom}, navg, steady) = steady ? 2navg : navg

kept_blocks(::Type, x, bs) = x
kept_blocks(::Type{<:Union{ColoredNoise, PseudoRandom}}, x, bs) = steady_blocks(x, bs)
kept_blocks(::Type{PeriodicRandom}, x, bs) = steady_blocks(x, bs, 2)

"""
    simulate_measurement(setup::MeasurementSetup)

Simulate the measurement of an accelerance: excitation, response of the structure, sensors, acquisition system and estimation of the FRF

The response is computed in the frequency domain, which does not introduce any error of time discretization. The random numbers are drawn from the default generator.

**Output**
* `result::MeasurementResult`: Signals, FRF and coherence

Note: This function is not intended to be used directly
"""
function simulate_measurement(setup::MeasurementSetup)
    (; fs, oversampling, fn, ξ, excitation, force, sensitivity, force_noise, acc_noise, filter, range, nbits, bs, navg, window, overlap, steady, estimator) = setup

    # Physical signals. The zero-padding prevents the end of the response from being added to its beginning
    fsim = oversampling*fs
    nblocks = recorded_blocks(excitation, navg, steady)
    nt = nblocks*bs*oversampling
    t = (0:nt-1)/fsim
    f = measurement_force(excitation, force, bs/fs, nblocks, t)

    n = nextprod((2, 3, 5), nt + ceil(Int, 10fsim/(2π*ξ*minimum(fn))))
    F = rfft([f; zeros(n - nt)])
    a = irfft(F.*driving_point_accelerance(fn, ξ, rfftfreq(n, fsim)), n)[1:nt]

    # Measurement chain
    sensors = [Sensor(sensitivity = FORCE_SENSITIVITY, noise = force_noise), Sensor(sensitivity = sensitivity, noise = acc_noise)]
    data = acquire([f a]', t, sensors, AcquisitionSystem(fs; filter, range, nbits), rst = false)

    # Estimation of the FRF. The line at 0 Hz, where the accelerance is equal to zero, is removed
    x = steady ? kept_blocks(excitation, data.signals, bs) : data.signals
    H, freq, coh = tfestimate(x[1, :], x[2, :], bs, window, estimator; fs, overlap)
    lines = 2:length(freq)
    H, freq, coh = H[lines], freq[lines], coh[lines]

    neff = effective_averages(size(x, 2), bs, window; overlap)
    (; lower, upper) = frf_interval(H, frf_variance(H, coh, neff, estimator), dof = max(2(neff - 1), 2)).magnitude

    last_block = size(data.signals, 2)-bs+1:size(data.signals, 2)

    return MeasurementResult((0:bs-1)/fs, data.signals[1, last_block], data.signals[2, last_block],
        (range/FORCE_SENSITIVITY, range/sensitivity), (data.overload[1], data.overload[2]),
        freq, H, coh, lower, upper, driving_point_accelerance(fn, ξ, freq), neff)
end

"""
    measurement_scenarios(fs = 256)

Typical measurement errors illustrated by `measurement_app`

**Output**
* `scenarios`: Vector of tuples (name, setup, comment)

Note: This function is not intended to be used directly
"""
function measurement_scenarios(fs::Int = 256)
    # The frequencies are proportional to the sampling rate
    f1, f2, f_alias = (20., 60., 200.).*(fs/256)

    return [
        ("Reference", MeasurementSetup(; fs, fn = [f1, f2]),
         "Periodic random excitation in steady state, without window:\nthere is no leakage, and the FRF is accurate."),
        ("Leakage", MeasurementSetup(; fs, fn = [f1, f2], ξ = 0.005, excitation = ColoredNoise, bs = 512),
         "The blocks are not periodic: the peaks are underestimated and the coherence drops.\nTry the Hann window, larger blocks, then a periodic random excitation as well."),
        ("Aliasing", MeasurementSetup(; fs, fn = [f1, f_alias], filter = NoFilter()),
         "Without filter, the frequencies above fs/2 are folded into the measured band:\nthe mode at $(round(Int, f_alias)) Hz appears at $(round(Int, fs - f_alias)) Hz.\nTry an anti-aliasing filter."),
        ("Overload", MeasurementSetup(; fs, fn = [f1, f2], range = 0.1),
         "The signals exceed the full scale of the converter and are clipped.\nTry a wider range, or a lower force."),
        ("Quantization", MeasurementSetup(; fs, fn = [f1, f2], nbits = 12, force = 1.),
         "The signals only use a few steps of the converter: the rounding acts as a noise.\nTry a narrower range, a higher force, or more bits."),
        ("Input noise", MeasurementSetup(; fs, fn = [f1, f2], force_noise = 0.2),
         "The noise of the force sensor biases H1: the FRF is underestimated at all frequencies.\nTry H2, which is not sensitive to the noise on the input.")
    ]
end
