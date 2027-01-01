# Computations of `ema_app` and `oma_app`, without any dependency on GLMakie so that they can be tested automatically. They are not exported.

"""
    SelectedPole(pole, order)

Pole of a stabilization diagram, and model order at which it has been computed. For the Sdof methods, `order` is the index of the frequency line of the peak (see `PeakDiagram`).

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
    PeakDiagram(prob::EMAProblem, alg::SdofEMA, min_prom)

Poles identified by a Sdof method at the peaks of the average magnitude of the FRFs, whose prominence is at least equal to `min_prom` (dB)

**Fields**
* `alg::SdofEMA`: Algorithm used to compute the poles
* `freq::Vector{Float64}`: Frequencies (Hz)
* `magnitude::Vector{Float64}`: Average magnitude of the FRFs (dB), used to detect the peaks
* `poles::Vector{SelectedPole}`: Poles and indices of the frequency lines of the peaks. The peaks at which the method fails are omitted.
* `fn::Vector{Float64}`: Frequencies of the peaks (Hz)
* `level::Vector{Int}`: Category of the poles in the diagram, equal to `PEAK_LEVEL`

Note: This structure is not intended to be used directly
"""
struct PeakDiagram
    alg::SdofEMA
    freq::Vector{Float64}
    magnitude::Vector{Float64}
    poles::Vector{SelectedPole}
    fn::Vector{Float64}
    level::Vector{Int}

    function PeakDiagram(prob::EMAProblem, alg::SdofEMA, min_prom)
        (; frf, freq) = prob
        pks = detect_peaks(reshape(frf, :, length(freq)), 1, min_prom, Inf, Int[])
        poles = [SelectedPole(p, i) for (p, i) in zip(poles_extraction(prob, alg; min_prom), pks.indices) if isfinite(p)]

        return new(alg, freq, pks.data, poles, [freq[p.order] for p in poles], fill(PEAK_LEVEL, length(poles)))
    end
end

# Category of the peaks, in addition to the stability levels (from 0 to 3)
const PEAK_LEVEL = 4

"""
    pole_position(diagram, p::SelectedPole)

Coordinates of a pole in a diagram: natural frequency and model order, or frequency and magnitude of the peak

Note: This function is not intended to be used directly
"""
pole_position(::DiagramPoles, p::SelectedPole) = (natural_frequency(p), Float64(p.order))
pole_position(diagram::PeakDiagram, p::SelectedPole) = (get(diagram.freq, p.order, NaN), get(diagram.magnitude, p.order, NaN))

"""
    background_curve(diagram, spectrum)

Curve displayed in the background of a diagram: power spectrum indicator function of `spectrum`, or average magnitude of the FRFs (dB)

Note: This function is not intended to be used directly
"""
background_curve(diagram::DiagramPoles, spectrum) = scaled_psif(spectrum, length(diagram.stab.poles))
background_curve(diagram::PeakDiagram, spectrum) = diagram.magnitude

"""
    diagram_limits(diagram)

Limits of the vertical axis of a diagram

Note: This function is not intended to be used directly
"""
diagram_limits(diagram::DiagramPoles) = (0., length(diagram.stab.poles) + 1.)
diagram_limits(diagram::PeakDiagram) = padded_limits(filter(isfinite, diagram.magnitude))

"""
    nearest_pole(diagram, f, y, scale; radius = 15., visible = Returns(true))

Pole of a diagram that is the closest to a point

**Inputs**
* `diagram::Union{DiagramPoles, PeakDiagram}`: Poles of the diagram
* `f`, `y`: Coordinates of the point in the diagram (see `pole_position`)
* `scale`: Number of pixels per unit of each axis
* `radius`: Maximum distance to the point, in pixels
* `visible`: Function of the stability level, indicating if the poles are displayed

**Output**
* `p`: Pole, or `nothing` if all the poles are too far

Note: This function is not intended to be used directly
"""
function nearest_pole(diagram::Union{DiagramPoles, PeakDiagram}, f, y, scale; radius = 15., visible = Returns(true))
    dmin = Inf
    nearest = nothing
    for (p, level) in zip(diagram.poles, diagram.level)
        visible(level) || continue
        fp, yp = pole_position(diagram, p)
        d = hypot(scale[1]*(fp - f), scale[2]*(yp - y))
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
    preselect_poles(diagram::PeakDiagram)

Poles of a stabilization diagram that represent the modes given by `poles_selection`

`poles_selection` gives the medians of the natural frequencies and damping ratios over the orders. The stable pole of the diagram that is the closest to them is selected, so that its order, and thus its uncertainty, are known.

For a Sdof method, all the peaks of the diagram are selected.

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

preselect_poles(diagram::PeakDiagram) = sort(diagram.poles, by = natural_frequency)

# Indicate if a pole of a new diagram is the same as the selected pole `p`. Two Sdof methods give different poles for the same peak.
same_pole(::DiagramPoles, q, p) = q.order == p.order && abs(q.pole - p.pole) ≤ 1e-6abs(p.pole)
same_pole(::PeakDiagram, q, p) = q.order == p.order && abs(natural_frequency(q) - natural_frequency(p)) ≤ 0.05natural_frequency(q)

"""
    update_selection(selection, diagram)

Selection of poles after the computation of a new diagram

The selection is kept if all its poles are in the new diagram, e.g. if only the stability criteria or the maximum order have been changed, or if another Sdof method is applied to the same peaks. Otherwise, the poles are selected automatically.

Note: This function is not intended to be used directly
"""
function update_selection(selection, diagram)
    updated = SelectedPole[]
    for p in selection
        i = findfirst(q -> same_pole(diagram, q, p), diagram.poles)
        isnothing(i) && return preselect_poles(diagram)
        push!(updated, diagram.poles[i])
    end

    return sort!(updated, by = natural_frequency)
end

"""
    ModalIdentification(selection, solution, varfn, varξn, indicators)

Modal model obtained from a selection of poles

**Fields**
* `selection::Vector{SelectedPole}`: Selected poles
* `solution::Union{EMASolution, Nothing}`: Modal model, or `nothing` if no pole is selected
* `varfn`, `varξn`: Variances of the natural frequencies and damping ratios. They are equal to `NaN` if the variance of the FRFs is unknown.
* `indicators::Union{ModalIndicators, Nothing}`: Indicators of the modal model

Note: This structure is not intended to be used directly
"""
struct ModalIdentification
    selection::Vector{SelectedPole}
    solution::Union{EMASolution, Nothing}
    varfn::Vector{Float64}
    varξn::Vector{Float64}
    indicators::Union{ModalIndicators, Nothing}
end

"""
    identify_modes(prob::EMAProblem, selection, alg; dpi = [1, 1], kwargs...)

Compute the modal model associated with the selected poles, and their variances if the variance of the FRFs is known

For a Sdof method, the mode shapes are those of `solve(prob, alg)`: they are real, and given by the imaginary part of the FRFs at the natural frequencies. The residues are obtained in the same way.

**Inputs**
* `prob`: EMA problem
* `selection`: Selected poles, computed with `alg`
* `alg::Union{MdofEMA, SdofEMA}`: Algorithm used for the diagram
* `dpi`: Driving point indices
* `kwargs`: Keywords of `poles_variance`

**Output**
* `id::ModalIdentification`

Note: This function is not intended to be used directly
"""
function identify_modes(prob::EMAProblem{C}, selection::Vector{SelectedPole}, alg::MdofEMA; dpi = [1, 1], kwargs...) where {C}
    varfn = fill(NaN, length(selection))
    varξn = fill(NaN, length(selection))
    isempty(selection) && return ModalIdentification(selection, nothing, varfn, varξn, nothing)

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

    solution = modal_model(prob, C[p.pole for p in selection], alg; dpi)

    return ModalIdentification(selection, solution, varfn, varξn, modal_indicators(prob, solution; dpi))
end

function identify_modes(prob::EMAProblem{C}, selection::Vector{SelectedPole}, alg::SdofEMA; dpi = [1, 1], kwargs...) where {C}
    varfn = fill(NaN, length(selection))
    varξn = fill(NaN, length(selection))
    isempty(selection) && return ModalIdentification(selection, nothing, varfn, varξn, nothing)

    if !isempty(prob.varfrf)
        idx = sortperm(selection, by = p -> p.order)
        _, varfn[idx], varξn[idx] = poles_variance(prob, alg; pks_indices = [p.order for p in selection[idx]], kwargs...)
    end

    (; frf, freq) = prob
    poles = C[p.pole for p in selection]
    fn, ξn = poles2modal(poles)
    lines = [argmin(abs.(freq .- f)) for f in fn]

    # The mode shapes are scaled with the driving point, where the imaginary part of the admittance must be negative
    for (k, line) in enumerate(lines)
        imag(frf[dpi[1], dpi[2], line]) < 0 || throw(ArgumentError("mode $k has the wrong sign at the driving point, remove it or check dpi"))
    end
    ms = modeshape_extraction(prob, poles, alg; dpi)

    # Product of the components of the mode shapes, for all the FRFs. For the inputs other than the driving point, their positions among the outputs are unknown.
    ci = @. 1/(4im*π*fn*√(1 - ξn^2))
    res = similar(poles, length(poles), size(frf, 1), size(frf, 2))
    for (k, line) in enumerate(lines)
        @. res[k, :, :] = -2ξn[k]*(2π*fn[k])^2*ci[k]*imag(frf[:, :, line])
    end
    lr, ur = compute_residuals(prob, res, poles)
    solution = EMASolution(poles, ms, ci, res, lr, ur)

    # The complexity of the modes cannot be assessed from real mode shapes
    (; mof, mac, frac) = modal_indicators(prob, solution; dpi)
    unknown = fill(NaN, length(poles))

    return ModalIdentification(selection, solution, varfn, varξn, ModalIndicators(unknown, unknown, unknown, unknown, mof, mac, frac))
end

"""
    modal_indicators(prob::EMAProblem, sol::EMASolution; dpi = [1, 1])
    modal_indicators(prob::OMAProblem, sol::OMASolution)

Indicators of a modal model

In EMA, the complexity of the modes is computed from the complex mode shapes given by the residues, since those of the solution are real.

**Output**
* `indicators::ModalIndicators`

Note: This function is not intended to be used directly
"""
function modal_indicators(prob::EMAProblem, sol::EMASolution; dpi = [1, 1])
    (; frf, freq, quantity) = prob
    (; poles, res, lr, ur) = sol

    ms, ci = modeshape_extraction(res, poles, LSCF(); dpi)
    H = frf.*reshape(quantity_factor.(quantity, 2π*freq), 1, 1, :)

    return ModalIndicators(mpc(ms), mcf(ms), mpd(ms), mov(poles, ms, ci), overlap_factors(poles), mac(sol.ms, sol.ms),
                           frac(H, frf_reconstruction(res, poles, freq; lr, ur, quantity)))
end

function modal_indicators(prob::OMAProblem, sol::OMASolution)
    (; poles, ms, res, lr, ur) = sol
    fit = isempty(res) ? zeros(0, 0) : frac(prob.halfspec, half_csd_reconstruction(res, poles, prob.freq; lr, ur))

    return ModalIndicators(mpc(ms), mcf(ms), mpd(ms), Float64[], overlap_factors(poles), mac(ms, ms), fit)
end

# The modal overlap factor requires at least two modes
overlap_factors(poles) = length(poles) < 2 ? fill(NaN, length(poles)) : mof(poles2modal(poles)...)

"""
    indicators_table(poles, indicators; max_rows = 20)
    indicators_table(pairs, indicators, fsdd_indicators; max_rows = 20)

Columns of the table of the indicators of each mode, as text (see `modes_table`). The mode phase deviations are in degrees. In OMA, the rows are those of `modes_table`, given by `pairs`.

Note: This function is not intended to be used directly
"""
function indicators_table(poles, ind::Union{ModalIndicators, Nothing}; max_rows = 20)
    n = isnothing(ind) ? 0 : length(poles)
    shown = 1:min(n, max_rows)
    column(x, digits) = [indicator_value(x[k], digits) for k in shown]
    titles = ["Mode", "f (Hz)", "MPC", "MCF", "MPD (°)", "MOV", "MOF"]
    n == 0 && return [(t, String[]) for t in titles]

    values = [string.(shown), column(poles2modal(poles)[1], 2), column(ind.mpc, 3), column(ind.mcf, 3), column(rad2deg.(ind.mpd), 1), column(ind.mov, 3), column(ind.mof, 3)]
    n > max_rows && foreach(v -> push!(v, "..."), values)

    return collect(zip(titles, values))
end

function indicators_table(pairs::Vector{Tuple{Int, Int}}, ind, fsdd_ind; max_rows = 20)
    shown = first(pairs, max_rows)
    column(x, k, digits) = [isnothing(x) || p[k] == 0 ? "-" : indicator_value(x[p[k]], digits) for p in shown]
    get(x, name) = isnothing(x) ? nothing : getproperty(x, name)
    degrees(x) = isnothing(x) ? nothing : rad2deg.(x.mpd)

    columns = [("Mode", string.(eachindex(shown))), ("MPC", column(get(ind, :mpc), 1, 3)), ("MCF", column(get(ind, :mcf), 1, 3)), ("MPD (°)", column(degrees(ind), 1, 1)), ("MOF", column(get(ind, :mof), 1, 3)),
               ("MPC FSDD", column(get(fsdd_ind, :mpc), 2, 3)), ("MCF FSDD", column(get(fsdd_ind, :mcf), 2, 3)), ("MPD FSDD (°)", column(degrees(fsdd_ind), 2, 1))]
    length(pairs) > max_rows && foreach(c -> push!(c[2], "..."), columns)

    return columns
end

indicator_value(x, digits) = isfinite(x) ? fixed_digits(x, digits) : "-"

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
    OMAIdentification(selection, solution, indicators)

Modal model obtained from a selection of poles (`Vector{SelectedPole}`) or of peaks (`Vector{Int}`)

Note: This structure is not intended to be used directly
"""
struct OMAIdentification{S}
    selection::Vector{S}
    solution::Union{OMASolution, Nothing}
    indicators::Union{ModalIndicators, Nothing}
end

"""
    identify_modes(prob::OMAProblem, selection::Vector{SelectedPole}, alg)
    identify_modes(prob::OMAProblem, peaks::Vector{Int}, alg::FSDD)

Modal model associated with the poles of a stabilization diagram, or with peaks of the first singular value

Whatever the method used to compute the poles, the mode shapes are obtained from the residues of the half-spectrum. The poles can thus be selected at different model orders.

Note: This function is not intended to be used directly
"""
function identify_modes(prob::OMAProblem{C}, selection::Vector{SelectedPole}, alg) where {C}
    isempty(selection) && return OMAIdentification(selection, nothing, nothing)

    poles = C[p.pole for p in selection]
    res = mode_residues(prob, poles)
    lr, ur = compute_residuals(prob, res, poles)
    ms = modeshape_extraction(res, poles, LSCF(), modetype = OMAModes())[1]

    solution = OMASolution(poles, unit_shapes(ms), res, lr, ur)

    return OMAIdentification(selection, solution, modal_indicators(prob, solution))
end

function identify_modes(prob::OMAProblem{C}, peaks::Vector{Int}, alg::FSDD) where {C}
    isempty(peaks) && return OMAIdentification(peaks, nothing, nothing)

    poles, ms = modes_extraction(prob, alg, pks_indices = peaks)
    no, nref = size(prob.fullspec)[1:2]

    solution = OMASolution(poles, unit_shapes(ms), zeros(C, 0, no, nref), zeros(C, no, nref), zeros(C, no, nref))

    return OMAIdentification(peaks, solution, modal_indicators(prob, solution))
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


## Display of the mode shapes
"""
    ChannelGeometry(n)
    LineGeometry(x)
    SpaceGeometry(nodes, directions, elts)

Geometry used to display the mode shapes, see `shape_geometry`

* `ChannelGeometry`: Unknown geometry. The components are displayed channel by channel.
* `LineGeometry`: Channels placed along a line, at the abscissas `x`
* `SpaceGeometry`: Channels placed on a 2D or 3D structure. `nodes` and `directions` are of size (n, 3), and `elts` contains the channels connected by each element.

Note: These structures are not intended to be used directly
"""
abstract type ShapeGeometry end

struct ChannelGeometry <: ShapeGeometry
    n::Int
end

struct LineGeometry <: ShapeGeometry
    x::Vector{Float64}
end

struct SpaceGeometry <: ShapeGeometry
    nodes::Matrix{Float64}
    directions::Matrix{Float64}
    elts::Vector{Vector{Int}}
end

"""
    shape_geometry(n, nodes, directions, elts)

Geometry of a structure measured by `n` channels

**Inputs**
* `n`: Number of channels
* `nodes`: Coordinates of the channels
    * `nothing`: Unknown geometry
    * Vector (n): Abscissas along a line
    * Matrix (n, 2) or (n, 3): Coordinates in a plane or in space
* `directions`: Matrix (n, 3) containing the measurement directions, or `nothing` if all the channels measure the displacement along z
* `elts`: Vector containing the indices of the channels connected by each element, or `nothing`

**Output**
* `geometry::ShapeGeometry`

Note: This function is not intended to be used directly
"""
function shape_geometry(n, nodes, directions, elts)
    if !(nodes isa AbstractMatrix) && !(isnothing(directions) && isnothing(elts))
        throw(ArgumentError("directions and elts require the coordinates of the channels, given by a matrix nodes of size ($n, 2) or ($n, 3)"))
    end
    isnothing(nodes) && return ChannelGeometry(n)

    size(nodes, 1) == n || throw(DimensionMismatch("nodes must contain the coordinates of the $n channels"))
    all(isfinite, nodes) || throw(ArgumentError("The coordinates of the channels must be finite"))
    nodes isa AbstractVector && return LineGeometry(nodes)

    size(nodes, 2) in (2, 3) || throw(DimensionMismatch("nodes must be a vector, or a matrix with 2 or 3 columns"))
    coordinates = size(nodes, 2) == 2 ? [nodes zeros(n)] : nodes

    if isnothing(directions)
        allunique(eachrow(coordinates)) || throw(ArgumentError("directions must be given if several channels are placed at the same point"))
        directions = repeat([0. 0. 1.], n)
    end
    size(directions) == (n, 3) || throw(DimensionMismatch("directions must be a matrix of size ($n, 3)"))
    norms = [norm(d) for d in eachrow(directions)]
    all(x -> isfinite(x) && x > 0, norms) || throw(ArgumentError("The measurement directions must be nonzero vectors"))

    elements = isnothing(elts) ? Vector{Int}[] : [collect(Int, e) for e in elts]
    all(e -> length(e) ≥ 2 && all(in(1:n), e), elements) || throw(ArgumentError("Each element must connect at least two channels, whose indices are between 1 and $n"))

    return SpaceGeometry(coordinates, directions./norms, elements)
end

"""
    paired_shapes(msa, msb, pairs)

Real mode shapes of two identifications, in the form in which they are displayed

**Inputs**
* `msa`, `msb`: Mode shapes of the two identifications (one column per mode), or `nothing`
* `pairs`: Vector of (index in `msa`, index in `msb`). An index equal to 0 indicates that the mode is missing.

**Output**
* `shapes`: Vector of (shape a, shape b). A missing shape is empty. The largest component of the others is equal to 1 in absolute value, and the sign of the second shape is that of the first one.

Note: This function is not intended to be used directly
"""
function paired_shapes(msa, msb, pairs)
    function shape(ms, i)
        (isnothing(ms) || !(1 ≤ i ≤ size(ms, 2))) && return Float64[]
        ϕ = Vector{Float64}(real(ms[:, i]))
        ϕmax = maximum(abs, ϕ)
        return ϕmax > 0 ? ϕ/ϕmax : ϕ
    end

    return map(pairs) do (i, j)
        ϕa, ϕb = shape(msa, i), shape(msb, j)
        opposite = !isempty(ϕa) && !isempty(ϕb) && dot(ϕa, ϕb) < 0
        return ϕa, opposite ? -ϕb : ϕb
    end
end

# Largest displacement in the figure, and largest dimension of the structure
function display_scale(geometry::SpaceGeometry)
    lmax = maximum(x -> maximum(x) - minimum(x), eachcol(geometry.nodes))

    return lmax > 0 ? 0.15lmax : 1.
end

"""
    deformed_nodes(geometry::SpaceGeometry, ϕ)

Positions of the channels displaced by the mode shape `ϕ`, scaled to be visible - size (n, 3)

The displacement of a point is the sum of those measured by all the channels placed at this point, e.g. by a triaxial accelerometer. The directions of these channels must be orthogonal.

Note: This function is not intended to be used directly
"""
function deformed_nodes(geometry::SpaceGeometry, ϕ)
    (; nodes, directions) = geometry
    displacements = ϕ.*directions
    total = zero(nodes)
    for i in axes(nodes, 1), j in axes(nodes, 1)
        if view(nodes, i, :) == view(nodes, j, :)
            total[i, :] .+= view(displacements, j, :)
        end
    end
    umax = maximum(norm, eachrow(total), init = 0.)

    return umax > 0 ? nodes + display_scale(geometry)*total/umax : copy(nodes)
end

"""
    element_edges(elts)

Pairs of channels connected by the edges of the elements. An element with more than two channels is a closed polygon.

Note: This function is not intended to be used directly
"""
function element_edges(elts)
    edges = Tuple{Int, Int}[]
    for e in elts
        append!(edges, zip(e[1:end-1], e[2:end]))
        length(e) > 2 && push!(edges, (e[end], e[1]))
    end

    return unique(minmax.(first.(edges), last.(edges)))
end
