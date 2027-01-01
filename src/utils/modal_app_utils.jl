# Computations of `ema_app` and `oma_app`, without any dependency on GLMakie so that they can be tested automatically. They are not exported.

"""
    SelectedPole(pole, order)

Pole of a stabilization diagram, and model order at which it has been computed

Note: This structure is not intended to be used directly
"""
struct SelectedPole
    pole::ComplexF64
    order::Int
end

natural_frequency(p::SelectedPole) = abs(p.pole)/2π
damping_ratio(p::SelectedPole) = -real(p.pole)/abs(p.pole)

"""
    DiagramPoles(stab::StabilizationAnalysis, alg)

Valid poles of a stabilization diagram

**Fields**
* `stab::StabilizationAnalysis`: Stabilization diagram
* `alg::Union{MdofEMA, MdofOMA}`: Algorithm used to compute it
* `poles::Vector{SelectedPole}`: Poles and their orders
* `fn::Vector{Float64}`: Natural frequencies (Hz)
* `level::Vector{Int}`: Stability of the poles, from 0 to 3 (see `stability_level`)

Note: This structure is not intended to be used directly
"""
struct DiagramPoles
    stab::StabilizationAnalysis
    alg::Union{MdofEMA, MdofOMA}
    poles::Vector{SelectedPole}
    fn::Vector{Float64}
    level::Vector{Int}

    function DiagramPoles(stab::StabilizationAnalysis, alg::Union{MdofEMA, MdofOMA})
        levels = stability_level(stab)
        idx = [(i, order) for order in eachindex(stab.poles) for i in eachindex(stab.poles[order]) if isfinite(stab.poles[order][i])]
        poles = [SelectedPole(stab.poles[order][i], order) for (i, order) in idx]

        return new(stab, alg, poles, natural_frequency.(poles), [levels[i, order] for (i, order) in idx])
    end
end

"""
    nearest_pole(diagram::DiagramPoles, f, order, scale; radius = 15., visible = Returns(true))

Pole of a diagram that is the closest to a point

**Inputs**
* `diagram`: Poles of the diagram
* `f`, `order`: Coordinates of the point in the diagram
* `scale`: Number of pixels per Hz and per order
* `radius`: Maximum distance to the point, in pixels
* `visible`: Function of the stability level, indicating if the poles are displayed

**Output**
* `p`: Pole, or `nothing` if all the poles are too far

Note: This function is not intended to be used directly
"""
function nearest_pole(diagram::DiagramPoles, f, order, scale; radius = 15., visible = Returns(true))
    dmin = Inf
    nearest = nothing
    for (p, fn, level) in zip(diagram.poles, diagram.fn, diagram.level)
        visible(level) || continue
        d = hypot(scale[1]*(fn - f), scale[2]*(p.order - order))
        if d < dmin && d ≤ radius
            dmin, nearest = d, p
        end
    end

    return nearest
end

"""
    toggle_pole(selection, p::SelectedPole)

Add the pole to the selection, or remove it if it is already selected. The input is not modified, and the output is sorted by natural frequency.

Note: This function is not intended to be used directly
"""
toggle_pole(selection, p::SelectedPole) = p in selection ? filter(!=(p), selection) : sort([selection; p], by = natural_frequency)

"""
    preselect_poles(diagram::DiagramPoles; kwargs...)

Poles of a stabilization diagram that represent the modes given by `poles_selection`

`poles_selection` gives the medians of the natural frequencies and damping ratios over the orders. The stable pole of the diagram that is the closest to them is selected, so that its order, and thus its uncertainty, are known.

Note: This function is not intended to be used directly
"""
function preselect_poles(diagram::DiagramPoles; kwargs...)
    stable = diagram.poles[diagram.level .== 3]

    selection = SelectedPole[]
    isempty(stable) && return selection
    for p in poles_selection(diagram.stab; kwargs...).poles
        # The distance between the poles accounts for the differences in frequency and damping
        candidates = filter(s -> !(s in selection), stable)
        isempty(candidates) || push!(selection, argmin(s -> abs(s.pole - p), candidates))
    end

    return sort!(selection, by = natural_frequency)
end

"""
    update_selection(selection, diagram::DiagramPoles)

Selection of poles after the computation of a new diagram

The selection is kept if all its poles are in the new diagram, e.g. if only the stability criteria or the maximum order have been changed. Otherwise, the poles are selected automatically.

Note: This function is not intended to be used directly
"""
function update_selection(selection, diagram::DiagramPoles)
    updated = SelectedPole[]
    for p in selection
        i = findfirst(q -> q.order == p.order && abs(q.pole - p.pole) ≤ 1e-6abs(p.pole), diagram.poles)
        isnothing(i) && return preselect_poles(diagram)
        push!(updated, diagram.poles[i])
    end

    return updated
end

"""
    ModalIdentification(selection, solution, varfn, varξn)

Modal model obtained from a selection of poles

**Fields**
* `selection::Vector{SelectedPole}`: Selected poles
* `solution::Union{EMASolution, Nothing}`: Modal model, or `nothing` if no pole is selected
* `varfn`, `varξn`: Variances of the natural frequencies and damping ratios. They are equal to `NaN` if the variance of the FRFs is unknown.

Note: This structure is not intended to be used directly
"""
struct ModalIdentification
    selection::Vector{SelectedPole}
    solution::Union{EMASolution, Nothing}
    varfn::Vector{Float64}
    varξn::Vector{Float64}
end

"""
    identify_modes(prob::EMAProblem, selection, alg::MdofEMA; dpi = [1, 1], kwargs...)

Compute the modal model associated with the selected poles, and their variances if the variance of the FRFs is known

**Inputs**
* `prob`: EMA problem
* `selection`: Selected poles, computed with `alg`
* `alg`: Algorithm used for the stabilization diagram
* `dpi`: Driving point indices
* `kwargs`: Keywords of `poles_variance`

**Output**
* `id::ModalIdentification`

Note: This function is not intended to be used directly
"""
function identify_modes(prob::EMAProblem{C}, selection::Vector{SelectedPole}, alg::MdofEMA; dpi = [1, 1], kwargs...) where {C}
    varfn = fill(NaN, length(selection))
    varξn = fill(NaN, length(selection))
    isempty(selection) && return ModalIdentification(selection, nothing, varfn, varξn)

    if !isempty(prob.varfrf)
        for order in unique(p.order for p in selection)
            poles, vf, vξ = poles_variance(prob, order, alg; kwargs...)
            for (k, p) in enumerate(selection)
                p.order == order || continue
                i = argmin(abs.(poles .- p.pole))
                if abs(poles[i] - p.pole) ≤ 1e-4abs(p.pole)
                    varfn[k], varξn[k] = vf[i], vξ[i]
                end
            end
        end
    end

    return ModalIdentification(selection, modal_model(prob, C[p.pole for p in selection], alg; dpi), varfn, varξn)
end

"""
    modes_table(selection, id, refined; max_rows = 20)

Columns of the table of the modal parameters, as text

**Inputs**
* `selection`: Selected poles
* `id::ModalIdentification`: Last identification. Its uncertainties are given only if it corresponds to the selection.
* `refined::Union{MLMMSolution, Nothing}`: Solution refined from `id`
* `max_rows`: Maximum number of modes

**Output**
* `columns`: Vector of (title, rows). The uncertainties are the half-widths of the 95 % confidence intervals. The last two columns are given only if `refined` is not equal to `nothing`.

Note: This function is not intended to be used directly
"""
function modes_table(selection, id, refined; max_rows = 20)
    current = id.selection == selection
    shown = 1:min(length(selection), max_rows)

    fn = natural_frequency.(selection)
    ξn = damping_ratio.(selection)
    varfn = current ? id.varfn : fill(NaN, length(selection))
    varξn = current ? id.varξn : fill(NaN, length(selection))
    columns = [("Mode", string.(shown)),
               ("f (Hz)", [with_uncertainty(fn[k], varfn[k]) for k in shown]),
               ("ξ (%)", [with_uncertainty(100ξn[k], 1e4varξn[k]) for k in shown])]

    if current && !isnothing(refined)
        fm, ξm = poles2modal(refined.sol.poles)
        row(x, v, factor, k) = (i = findfirst(==(k), refined.kept); isnothing(i) ? "rejected" : with_uncertainty(factor*x[i], isempty(v) ? NaN : factor^2*v[i]))
        push!(columns, ("f MLMM (Hz)", [row(fm, refined.varfn, 1, k) for k in shown]), ("ξ MLMM (%)", [row(ξm, refined.varξn, 100, k) for k in shown]))
    end

    length(selection) > max_rows && foreach(c -> push!(c[2], "..."), columns)

    return columns
end

# Value and half-width of its 95 % confidence interval, rounded to two significant digits
function with_uncertainty(x, v)
    (isfinite(v) && v > 0) || return fixed_digits(x, 3)
    u = 1.96sqrt(v)
    digits = clamp(1 - floor(Int, log10(u)), 0, 6)

    return "$(fixed_digits(x, digits)) ± $(fixed_digits(u, digits))"
end

# Number with a given number of decimals, including the trailing zeros
function fixed_digits(x, digits)
    digits == 0 && return string(round(Int, x))
    s = string(round(Int, abs(x)*10^digits), pad = digits + 1)

    return (x < 0 ? "-" : "") * s[1:end-digits] * "." * s[end-digits+1:end]
end

"""
    scaled_psif(frf, max_order)

Power spectrum indicator function in logarithmic scale, scaled to be plotted in a stabilization diagram from 0 to `max_order`

Note: This function is not intended to be used directly
"""
function scaled_psif(frf, max_order)
    level = log10.(max.(psif(frf), floatmin(Float64)))
    lmin, lmax = extrema(filter(isfinite, level))

    return lmax > lmin ? max_order*(level .- lmin)/(lmax - lmin) : fill(max_order/2, length(level))
end

## Operational modal analysis
"""
    ssi_memory(prob::OMAProblem, alg, max_order)

Approximate memory (in bytes) required to compute a stabilization diagram up to `max_order`. It is only significant for `DataSSI`, whose block Hankel matrices have as many columns as time samples.

Note: This function is not intended to be used directly
"""
ssi_memory(prob::OMAProblem, alg, max_order) = 0

function ssi_memory(prob::OMAProblem, ::DataSSI, max_order)
    no, nt = size(prob.y)
    nref = size(prob.yref, 1)
    nbr = max(10, 2(max_order + 1))

    # Past and future matrices, projection, and its singular value decomposition
    return 8*nt*nbr*(nref + 5no)
end

# Identification methods available for the problem: the SSI methods require the time signals
oma_methods(prob::OMAProblem) = [(isempty(prob.y) ? [] : [("CovSSI", CovSSI()), ("DataSSI", DataSSI())]); ("LSCF", LSCF()); ("pLSCF", pLSCF())]

"""
    singular_values(Gyy)

Singular values of a cross-spectral density matrix at each frequency (matrix min(no, nref) x nf), in decreasing order

Note: This function is not intended to be used directly
"""
singular_values(Gyy) = stack(svdvals(G) for G in eachslice(Gyy, dims = 3))

"""
    nearest_peak(sv, freq, f; width = max(0.02f, 2Δf))

Index of the highest local maximum of `sv` in the frequency band `f ± width`, or `nothing` if there is none

Note: This function is not intended to be used directly
"""
function nearest_peak(sv, freq, f; width = max(0.02f, 2(freq[2] - freq[1])))
    peak = nothing
    for i in 2:length(sv)-1
        abs(freq[i] - f) ≤ width && sv[i] > sv[i-1] && sv[i] ≥ sv[i+1] || continue
        if isnothing(peak) || sv[i] > sv[peak]
            peak = i
        end
    end

    return peak
end

# Peaks of the first singular value associated with the selected poles
preselect_peaks(sv, freq, selection) = sort!(unique(Int[i for i in (nearest_peak(sv, freq, natural_frequency(p)) for p in selection) if !isnothing(i)]))

"""
    toggle_peak(peaks, sv, freq, f, width)

Remove the selected peak that is the closest to the frequency `f`, if there is one in the band `f ± width`. Otherwise, add the highest peak of `sv` in this band. The input is not modified, and the output is sorted.

Note: This function is not intended to be used directly
"""
function toggle_peak(peaks, sv, freq, f, width)
    near = filter(i -> abs(freq[i] - f) ≤ width, peaks)
    isempty(near) || return filter(!=(argmin(i -> abs(freq[i] - f), near)), peaks)

    i = nearest_peak(sv, freq, f; width)
    return isnothing(i) ? copy(peaks) : sort([peaks; i])
end

"""
    OMAIdentification(selection, solution)

Modal model obtained from a selection of poles (`Vector{SelectedPole}`) or of peaks (`Vector{Int}`)

Note: This structure is not intended to be used directly
"""
struct OMAIdentification{S}
    selection::Vector{S}
    solution::Union{OMASolution, Nothing}
end

"""
    identify_modes(prob::OMAProblem, selection::Vector{SelectedPole}, alg)
    identify_modes(prob::OMAProblem, peaks::Vector{Int}, alg::FSDD)

Modal model associated with the poles of a stabilization diagram, or with peaks of the first singular value

Whatever the method used to compute the poles, the mode shapes are obtained from the residues of the half-spectrum. The poles can thus be selected at different model orders.

Note: This function is not intended to be used directly
"""
function identify_modes(prob::OMAProblem{C}, selection::Vector{SelectedPole}, alg) where {C}
    isempty(selection) && return OMAIdentification(selection, nothing)

    poles = C[p.pole for p in selection]
    res = mode_residues(prob, poles)
    lr, ur = compute_residuals(prob, res, poles)
    ms = modeshape_extraction(res, poles, LSCF(), modetype = OMAModes())[1]

    return OMAIdentification(selection, OMASolution(poles, unit_shapes(ms), res, lr, ur))
end

function identify_modes(prob::OMAProblem{C}, peaks::Vector{Int}, alg::FSDD) where {C}
    isempty(peaks) && return OMAIdentification(peaks, nothing)

    poles, ms = modes_extraction(prob, alg, pks_indices = peaks)
    no, nref = size(prob.fullspec)[1:2]

    return OMAIdentification(peaks, OMASolution(poles, unit_shapes(ms), zeros(C, 0, no, nref), zeros(C, no, nref), zeros(C, no, nref)))
end

"""
    unit_shapes(ms)

Mode shapes whose phase is rotated so that they are as real as possible, and whose largest component is equal to 1

Note: This function is not intended to be used directly
"""
function unit_shapes(ms)
    shapes = similar(ms)
    for (s, ϕ) in zip(eachcol(shapes), eachcol(ms))
        s .= ϕ.*cis(-angle(sum(abs2.(ϕ).*cis.(2angle.(ϕ))))/2)
        s ./= real(s[argmax(abs.(real.(s)))])
    end

    return shapes
end

"""
    pair_modes(fa, fb; tol = 0.05)

Pair the modes of two identifications from their natural frequencies

Two modes are paired if each one is the closest to the other and if their relative difference is less than `tol`.

**Output**
* `pairs`: Vector of (index in `fa`, index in `fb`), sorted by frequency. An index equal to 0 indicates that the mode is missing in the corresponding identification.

Note: This function is not intended to be used directly
"""
function pair_modes(fa, fb; tol = 0.05)
    closest(f, x) = isempty(x) ? 0 : argmin(abs.(x .- f))
    pairs = Tuple{Int, Int}[]
    for (i, f) in enumerate(fa)
        j = closest(f, fb)
        paired = j > 0 && closest(fb[j], fa) == i && abs(fb[j] - f) ≤ tol*f
        push!(pairs, (i, paired ? j : 0))
    end
    append!(pairs, [(0, j) for j in eachindex(fb) if !any(p -> p[2] == j, pairs)])

    return sort!(pairs, by = p -> p[1] > 0 ? fa[p[1]] : fb[p[2]])
end

"""
    modes_table(selection, solution, fsdd; max_rows = 20)

Columns of the table comparing the modes of a stabilization diagram with those of `FSDD`, as text

**Inputs**
* `selection::Vector{SelectedPole}`: Selected poles
* `solution::Union{OMASolution, Nothing}`: Solution obtained from these poles
* `fsdd::Union{OMASolution, Nothing}`: Solution given by `FSDD`

**Outputs**
* `columns`: Vector of (title, rows). The last columns are given only if `fsdd` is not equal to `nothing`. The MAC compares the mode shapes of the two solutions.
* `pairs`: Indices of the modes of each row, see `pair_modes`

Note: This function is not intended to be used directly
"""
function modes_table(selection::Vector{SelectedPole}, solution::Union{OMASolution, Nothing}, fsdd::Union{OMASolution, Nothing}; max_rows = 20)
    fn, ξn = natural_frequency.(selection), damping_ratio.(selection)
    ff, ξf = isnothing(fsdd) ? (Float64[], Float64[]) : poles2modal(fsdd.poles)
    pairs = pair_modes(fn, ff)
    shown = first(pairs, max_rows)

    value(x, i) = i == 0 ? "-" : isfinite(x[i]) ? fixed_digits(x[i], 2) : "failed"
    columns = [("Mode", string.(eachindex(shown))), ("f (Hz)", [value(fn, i) for (i, _) in shown]), ("ξ (%)", [value(100ξn, i) for (i, _) in shown])]
    if !isnothing(fsdd)
        shape_mac((i, j)) = i == 0 || j == 0 || isnothing(solution) ? "-" : fixed_digits(only(mac(solution.ms[:, i], fsdd.ms[:, j])), 3)
        push!(columns, ("f FSDD (Hz)", [value(ff, j) for (_, j) in shown]), ("ξ FSDD (%)", [value(100ξf, j) for (_, j) in shown]), ("MAC", shape_mac.(shown)))
    end
    length(pairs) > max_rows && foreach(c -> push!(c[2], "..."), columns)

    return columns, pairs
end
