"""
    MeasuredFRF(frf, freq, quantity, output_dofs, input_dofs, coh)

Data structure containing the FRFs read from a UFF file

**Fields**
* `frf::Array{Complex, 3}`: FRFs (array no x ni x nf)
* `freq::Vector{Real}`: Frequencies (Hz)
* `quantity::ResponseQuantity`: Response quantity (`Displacement()`, `Velocity()` or `Acceleration()`)
* `output_dofs::Vector{Tuple{Int, Int}}`: Node and direction of each output
* `input_dofs::Vector{Tuple{Int, Int}}`: Node and direction of each input
* `coh::Array{Real, 3}`: Coherence functions, of the same size as `frf` (empty if they are not available)

**Note**

This structure is returned by `frf_from_uff`. An EMA problem is obtained with `EMAProblem(data)`.
"""
@show_data struct MeasuredFRF{C <: Complex, R <: Real}
    frf::Array{C, 3}
    freq::Vector{R}
    quantity::ResponseQuantity
    output_dofs::Vector{Tuple{Int, Int}}
    input_dofs::Vector{Tuple{Int, Int}}
    coh::Array{R, 3}
end

"""
    MeasuredSignals(signals, t, types, dofs)

Data structure containing the time signals read from a UFF file

**Fields**
* `signals::Matrix{Real}`: Signals (matrix nc x nt)
* `t::Vector{Real}`: Time vector (s)
* `types::Vector{Symbol}`: Type of each signal (`:displacement`, `:velocity`, `:acceleration`, `:force` or `:unknown`)
* `dofs::Vector{Tuple{Int, Int}}`: Node and direction of each signal

**Note**

This structure is returned by `signals_from_uff`.
"""
@show_data struct MeasuredSignals{R <: Real}
    signals::Matrix{R}
    t::Vector{R}
    types::Vector{Symbol}
    dofs::Vector{Tuple{Int, Int}}
end

"""
    EMAProblem(data::MeasuredFRF; frange, varfrf, covfrf)

Define an EMA problem from the FRFs read from a UFF file (see `frf_from_uff`)
"""
EMAProblem(data::MeasuredFRF; kwargs...) = EMAProblem(data.frf, data.freq; quantity = data.quantity, kwargs...)

# Functions implemented in the extension SVUFFExt
function frf_from_uff end
function signals_from_uff end
function frf_to_uff end
