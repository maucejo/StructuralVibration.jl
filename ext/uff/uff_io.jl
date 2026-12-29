# Codes of Dataset 58
const TIME_RESPONSE = 1
const FRF = 4
const COHERENCE = 6

const QUANTITY_CODES = Dict(8 => Displacement(), 11 => Velocity(), 12 => Acceleration())
const SIGNAL_CODES = Dict(8 => :displacement, 11 => :velocity, 12 => :acceleration, 9 => :force, 13 => :force)

"""
    frf_from_uff(filename; quantity, positive_dir = true)
    frf_from_uff(datasets; quantity, positive_dir = true)

Read the FRFs stored in a UFF file (datasets 58), and the coherence functions if they are available

**Inputs**
* `filename::String`: Path to the UFF file
* `datasets`: Vector of datasets given by `UFFFiles.readuff`, e.g. to select some of them beforehand
* `quantity::ResponseQuantity`: Response quantity of the FRFs. By default, it is read from the file. It must be given if the file does not contain this information.
* `positive_dir::Bool`: If true, the FRFs measured along a negative direction (e.g. -Z) are converted to the positive direction by changing their sign (default: true)

**Output**
* `data::MeasuredFRF`: FRFs, frequencies, response quantity, degrees of freedom and coherence functions

**Notes**
* The data are converted to SI units, if the units are specified in the file (dataset 164).
* The outputs and inputs are sorted by node, then by direction. The directions 1, 2 and 3 are the translations along X, Y and Z, and the directions 4, 5 and 6 are the rotations. The direction 0 is a scalar quantity.
* The FRFs must be available for all the pairs of outputs and inputs, and for the same frequencies.
"""
frf_from_uff(filename::AbstractString; kwargs...) = frf_from_uff(readuff(String(filename)); kwargs...)

function frf_from_uff(datasets::AbstractVector; quantity::Union{Nothing, ResponseQuantity} = nothing, positive_dir = true)
    records = si_records(datasets)
    frfs = filter(ds -> ds.func_type == FRF, records)
    isempty(frfs) && throw(ArgumentError("The file does not contain any FRF"))

    if isnothing(quantity)
        quantity = frf_quantity(frfs)
    end

    freq = common_abscissa(frfs)
    outputs = [dof(ds.resp_node, ds.resp_dir, positive_dir) for ds in frfs]
    inputs = [dof(ds.ref_node, ds.ref_dir, positive_dir) for ds in frfs]
    output_dofs = sort!(unique(first.(outputs)))
    input_dofs = sort!(unique(first.(inputs)))
    no, ni, nf = length(output_dofs), length(input_dofs), length(freq)

    H = Array{ComplexF64}(undef, no, ni, nf)
    filled = falses(no, ni)
    for (ds, (output, so), (input, si)) in zip(frfs, outputs, inputs)
        i, j = searchsortedfirst(output_dofs, output), searchsortedfirst(input_dofs, input)
        if filled[i, j]
            throw(ArgumentError("Several FRFs are available for the output $output and the input $input. Select the datasets beforehand"))
        end
        H[i, j, :] .= so*si.*ds.data
        filled[i, j] = true
    end

    if !all(filled)
        i, j = Tuple(findfirst(!, filled))
        throw(ArgumentError("$(count(!, filled)) FRFs are missing, e.g. for the output $(output_dofs[i]) and the input $(input_dofs[j]). Select the datasets beforehand"))
    end

    return MeasuredFRF(H, freq, quantity, output_dofs, input_dofs, coherence(records, freq, output_dofs, input_dofs, positive_dir))
end

"""
    signals_from_uff(filename; positive_dir = true)
    signals_from_uff(datasets; positive_dir = true)

Read the time signals stored in a UFF file (datasets 58)

**Inputs**
* `filename::String`: Path to the UFF file
* `datasets`: Vector of datasets given by `UFFFiles.readuff`, e.g. to select some of them beforehand
* `positive_dir::Bool`: If true, the signals measured along a negative direction (e.g. -Z) are converted to the positive direction by changing their sign (default: true)

**Output**
* `data::MeasuredSignals`: Signals, time vector, types of signals and degrees of freedom

**Notes**
* The data are converted to SI units, if the units are specified in the file (dataset 164).
* The signals are given in the same order as in the file, and must have the same time vector.
"""
signals_from_uff(filename::AbstractString; kwargs...) = signals_from_uff(readuff(String(filename)); kwargs...)

function signals_from_uff(datasets::AbstractVector; positive_dir = true)
    records = filter(ds -> ds.func_type == TIME_RESPONSE, si_records(datasets))
    isempty(records) && throw(ArgumentError("The file does not contain any time signal"))

    t = common_abscissa(records)
    signals = Matrix{Float64}(undef, length(records), length(t))
    dofs = Tuple{Int, Int}[]
    for (i, ds) in enumerate(records)
        d, s = dof(ds.resp_node, ds.resp_dir, positive_dir)
        signals[i, :] .= s.*real.(ds.data)
        push!(dofs, d)
    end

    return MeasuredSignals(signals, t, [get(SIGNAL_CODES, ds.ord_spec_dtype, :unknown) for ds in records], dofs)
end

"""
    frf_to_uff(filename, frf, freq; quantity = Displacement(), output_dofs, input_dofs, coh, binary = false)
    frf_to_uff(filename, data::MeasuredFRF; binary = false)

Write FRFs in a UFF file (datasets 58), in SI units

**Inputs**
* `filename::String`: Path to the UFF file. The extension must be uff, unv, uf, ufb, buf or bunv.
* `frf`: FRFs (array no x ni x nf)
* `freq`: Frequencies (Hz), evenly spaced
* `quantity::ResponseQuantity`: Response quantity (default: `Displacement()`)
* `output_dofs`: Node and direction of each output (default: nodes 1 to no, direction 3)
* `input_dofs`: Node and direction of each input (default: nodes 1 to ni, direction 3)
* `coh`: Coherence functions, of the same size as `frf` (optional)
* `binary::Bool`: Write the data in binary format, which is more compact and exact (default: false)

**Note**

An existing file is overwritten.
"""
function frf_to_uff(filename::AbstractString, frf::AbstractArray{<:Number, 3}, freq::AbstractVector{<:Real}; quantity::ResponseQuantity = Displacement(), output_dofs = [(i, 3) for i in axes(frf, 1)], input_dofs = [(i, 3) for i in axes(frf, 2)], coh = zeros(0, 0, 0), binary = false)
    no, ni, nf = size(frf)
    if length(freq) != nf || length(output_dofs) != no || length(input_dofs) != ni
        throw(DimensionMismatch("The frequencies and the degrees of freedom are not consistent with the size of the FRFs"))
    elseif !isempty(coh) && size(coh) != size(frf)
        throw(DimensionMismatch("The FRFs and the coherence functions must have the same size"))
    elseif nf < 2
        throw(ArgumentError("At least two frequencies are required"))
    end

    # The abscissa is defined by its first value and its increment
    Δf = (freq[end] - freq[1])/(nf - 1)
    if !(Δf > 0) || any(k -> abs(freq[k] - freq[1] - (k - 1)*Δf) > 1e-3Δf, 1:nf)
        throw(ArgumentError("The frequencies must be increasing and evenly spaced"))
    end

    code = only(k for (k, q) in QUANTITY_CODES if q == quantity)
    record(data, func_type, i, j, ord, denom) = dataset58(data, func_type, freq[1], Δf, output_dofs[i], input_dofs[j], ord, denom)

    datasets = Any[Dataset164()]
    for j in 1:ni, i in 1:no
        push!(datasets, record(ComplexF64.(frf[i, j, :]), FRF, i, j, code, 13))
        isempty(coh) || push!(datasets, record(Float64.(coh[i, j, :]), COHERENCE, i, j, 0, 0))
    end
    writeuff(String(filename), datasets, w58b = binary)

    return nothing
end

function frf_to_uff(filename::AbstractString, data::MeasuredFRF; binary = false)
    (; frf, freq, quantity, output_dofs, input_dofs, coh) = data

    return frf_to_uff(filename, frf, freq; quantity, output_dofs, input_dofs, coh, binary)
end

## Internal functions
# Datasets 58 converted to SI units, without modifying the input. The units are those of the last dataset 164 preceding each record.
function si_records(datasets)
    units = Dataset164()
    records = Dataset58[]
    for ds in datasets
        if ds isa Dataset164
            units = ds
        elseif ds isa Dataset58
            push!(records, deepcopy(ds))
            convert_to_si!(records[end], units)
        end
    end

    return records
end

# Degree of freedom (node, direction), and sign to apply to the data
dof(node, dir, positive_dir) = positive_dir && dir < 0 ? ((node, -dir), -1) : ((node, dir), 1)

# Abscissa of one record
function abscissa(ds)
    if ds.abs_spacing_type == 0
        return Float64.(ds.abscissa)
    end

    return [ds.abs_min + k*ds.abs_increment for k in 0:length(ds.data)-1]
end

# Abscissa shared by all the records
function common_abscissa(records)
    x = abscissa(first(records))
    length(x) < 2 && throw(ArgumentError("The records must contain at least two points"))
    tol = 1e-3*abs(x[2] - x[1])

    for ds in records
        xi = abscissa(ds)
        if length(ds.data) != length(x) || length(xi) != length(x) || maximum(abs, xi - x) > tol
            throw(ArgumentError("The records do not have the same abscissa. Select the datasets beforehand"))
        end
    end

    return x
end

# Response quantity of the FRFs
function frf_quantity(frfs)
    codes = unique((ds.ord_spec_dtype, ds.ord_denom_spec_dtype) for ds in frfs)

    if any(c -> !haskey(QUANTITY_CODES, c[1]) || c[2] ∉ (0, 1, 9, 13), codes)
        throw(ArgumentError("The file does not specify that the FRFs are ratios of a displacement, velocity or acceleration to a force. Use the keyword quantity if this is the case"))
    elseif length(unique(first.(codes))) > 1
        throw(ArgumentError("The FRFs do not have the same response quantity. Select the datasets beforehand"))
    end

    return QUANTITY_CODES[codes[1][1]]
end

# Coherence functions associated with the FRFs. They are returned only if they are all available.
function coherence(records, freq, output_dofs, input_dofs, positive_dir)
    no, ni, nf = length(output_dofs), length(input_dofs), length(freq)
    empty_coh = zeros(0, 0, 0)

    cohs = filter(ds -> ds.func_type == COHERENCE, records)
    isempty(cohs) && return empty_coh

    coh = fill(NaN, no, ni, nf)
    for ds in cohs
        i = findfirst(==(first(dof(ds.resp_node, ds.resp_dir, positive_dir))), output_dofs)
        j = findfirst(==(first(dof(ds.ref_node, ds.ref_dir, positive_dir))), input_dofs)
        (isnothing(i) || isnothing(j) || length(ds.data) != nf) && continue
        coh[i, j, :] .= real.(ds.data)
    end

    if any(isnan, coh)
        @warn "The coherence functions are not available for all the FRFs. They are ignored."
        return empty_coh
    end

    return coh
end

# Dataset 58 with evenly spaced data in double precision
function dataset58(data, func_type, fmin, Δf, (resp_node, resp_dir), (ref_node, ref_dir), ord, denom)
    label(code) = code == 0 ? "NONE" : string(SIGNAL_CODES[code])
    unit = Dict(0 => "NONE", 8 => "m", 11 => "m/s", 12 => "m/s^2", 13 => "N")

    return Dataset58(
        func_type == FRF ? "Frequency response function" : "Coherence", "Written by StructuralVibration.jl", "NONE", "NONE", "NONE",
        func_type, 0, 0, 0, "NONE", resp_node, resp_dir, "NONE", ref_node, ref_dir,
        eltype(data) <: Complex ? 6 : 4, length(data), 1, fmin, Δf, 0.,
        18, 0, 0, 0, "Frequency", "Hz",
        ord, 0, 0, 0, label(ord), unit[ord],
        denom, 0, 0, 0, label(denom), unit[denom],
        0, 0, 0, 0, "NONE", "NONE",
        Float64[], data
    )
end
