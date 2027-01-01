"""
    OMAApp

Object returned by `oma_app`, which gives access to the results at any time

**Fields**
- `screen`: Window of the app
- `poles`: Observable containing the selected poles, sorted by natural frequency
- `solution`: Observable containing the `OMASolution` computed from the selected poles, or `nothing` if the selection has changed since the last identification
- `peaks`: Observable containing the frequencies (Hz) of the selected peaks of the first singular value
- `fsdd`: Observable containing the `OMASolution` given by `FSDD()` for these peaks, or `nothing` if they have changed since the last identification
"""
struct OMAApp{S, P <: Observable, E <: Observable, F <: Observable, R <: Observable}
    screen::S
    poles::P
    solution::E
    peaks::F
    fsdd::R
end

Base.wait(app::OMAApp) = wait(app.screen)
function Base.show(io::IO, app::OMAApp)
    state(x) = isnothing(x[]) ? "not computed" : "computed"
    print(io, "OMAApp: $(length(app.poles[])) selected poles, solution $(state(app.solution)), $(length(app.peaks[])) selected peaks, FSDD solution $(state(app.fsdd))")
end

"""
    oma_app(prob::OMAProblem; max_order = 30)

Launch an interactive application to perform an operational modal analysis

The poles are selected on a stabilization diagram computed with `CovSSI`, `DataSSI`, `LSCF` or `pLSCF`, automatically (see `poles_selection`) or by clicking on them. The mode shapes are then computed from the residues of the half-spectrum. The results can be compared with those of `FSDD`, obtained from the peaks of the first singular value of the cross-spectral density matrix, which are also selected by clicking on them.

**Inputs**
- `prob::OMAProblem`: OMA problem. `CovSSI` and `DataSSI` are available only if it has been defined from time signals.
- `max_order::Int`: Initial maximum model order of the stabilization diagram (default: 30)

**Output**
- `app`: Object giving access to the results while the window is open or after it has been closed
    * `app.poles[]`: Selected poles
    * `app.solution[]`: `OMASolution` obtained from these poles, or `nothing` if the selection has changed since the last identification
    * `app.peaks[]`: Frequencies of the selected peaks (Hz)
    * `app.fsdd[]`: `OMASolution` given by `FSDD`, or `nothing` if the peaks have changed since the last identification
    * `app.screen`: Window of the app

**Note**

Since the excitation is unknown, the mode shapes are not mass-normalized. Their largest component is equal to 1.

The function returns immediately. In a script, use `wait(app)` to wait until the window is closed.
"""
function oma_app(prob::OMAProblem; max_order::Int = 30)
    max_order ≥ 2 || throw(ArgumentError("max_order must be at least equal to 2"))

    (; fullspec, halfspec, freq) = prob
    no, nref = size(fullspec)[1:2]
    sv = singular_values(fullspec)
    sv1 = sv[1, :]

    function compute_diagram(order, alg, tol_fn, tol_ξ, min_mac)
        memory = ssi_memory(prob, alg, order)
        memory ≤ Sys.total_memory()/2 || throw(ArgumentError("about $(ceil(Int, memory/2^30)) GB of memory are required, reduce the maximum order"))
        return DiagramPoles(stabilization(prob, order, alg, stabcrit = [tol_fn/100, tol_ξ/100], min_mac = min_mac), alg)
    end
    identify(diagram, selection) = identify_modes(prob, selection, diagram.alg)
    identify_fsdd(peaks) = identify_modes(prob, peaks, FSDD())

    ## Application
    results = Ref{Any}()
    screen = launch_app("Operational modal analysis", size = (1600, 1000)) do fig
        # Graphs
        graphs = GridLayout(fig[2, 1])
        ax_s = Axis(graphs[1, 1]; ylabel = "Model order", title = "Click on a pole to select it or to remove it", yticklabelspace = 45., xgridvisible = false, ygridvisible = false, AXIS_STYLE...)
        ax_sv = Axis(graphs[3, 1]; ylabel = "Singular values (dB)", title = "FSDD: click near a peak to select it or to remove it", yticklabelspace = 45., AXIS_STYLE...)
        ax_S = Axis(graphs[4, 1]; xlabel = "Frequency (Hz)", ylabel = "Half-spectrum (dB)", yticklabelspace = 45., AXIS_STYLE...)
        linkxaxes!(ax_s, ax_sv, ax_S)

        # Control panel
        side = GridLayout(fig[2, 2])
        panel = control_panel(side[1, 1], padding = (18., 18., 14., 14.))
        parameters, show_all, output, reference = stabilization_controls!(panel, oma_methods(prob), max_order, (("Output", no, 1), ("Reference", nref, 1)))

        # Computations
        commands = GridLayout(side[2, 1], halign = :left)
        diagram, = add_run_button!(compute_diagram, commands[1, 1], "Compute diagram", parameters...)
        selection = Observable(preselect_poles(diagram[]))
        peaks = Observable(preselect_peaks(sv1, freq, selection[]))
        on(d -> selection[] = update_selection(selection[], d), diagram)
        selectors = GridLayout(commands[1, 2], halign = :left)
        add_button!(selectors[1, 1], "Select automatically") do
            selection[] = preselect_poles(diagram[])
            peaks[] = preselect_peaks(sv1, freq, selection[])
        end
        add_button!(selectors[1, 2], "Clear") do
            selection[] = SelectedPole[]
            peaks[] = Int[]
        end
        id, = add_run_button!(identify, commands[2, 1], "Identify modes", diagram, selection)
        id_fsdd, = add_run_button!(identify_fsdd, commands[2, 2], "Identify with FSDD", peaks)
        colgap!(commands, 24.)
        rowgap!(commands, 10.)

        # Results that correspond to the current selections
        solution, fsdd = Observable{Any}(nothing), Observable{Any}(nothing)
        for (sol, identified, selected) in ((solution, id, selection), (fsdd, id_fsdd, peaks))
            onany((r, s) -> sol[] = r.selection == s ? r.solution : nothing, identified, selected, update = true)
        end
        results[] = (lift(s -> ComplexF64[p.pole for p in s], selection), solution, lift(i -> freq[i], peaks), fsdd)

        # Stabilization diagram
        stabilization_axis!(ax_s, graphs[2, 1], diagram, selection, show_all, freq, fullspec)

        # Singular values. The curves of the other singular values are separated by NaN
        level(x) = x > 0 && isfinite(x) ? 10log10(x) : NaN
        others = reduce(vcat, [push!(Point2f.(freq, level.(s)), Point2f(NaN)) for s in eachrow(sv[2:end, :])], init = Point2f[])
        lines!(ax_sv, others, color = :gray75, linestyle = :solid, linewidth = 1.)
        lines!(ax_sv, freq, level.(sv1), color = Cycled(1), linestyle = :solid, linewidth = 1.5)
        ylims!(ax_sv, padded_limits(filter(isfinite, level.(vec(sv))))...)
        scatter!(ax_sv, lift(idx -> Point2f.(freq[idx], level.(sv1[idx])), peaks), color = :transparent, strokecolor = colorant"#e36837", strokewidth = 2., markersize = 16., label = "Selected peaks")
        on_click!(ax_sv) do f, _, scale
            peaks[] = toggle_peak(peaks[], sv1, freq, f, 15/scale[1])
        end

        # Measured and reconstructed half-spectra
        reconstruct(sol, i, j) = isnothing(sol) ? fill(complex(NaN), length(freq)) :
            vec(half_csd_reconstruction(sol.res[:, [i], [j]], sol.poles, freq; lr = sol.lr[[i], [j]], ur = sol.ur[[i], [j]]))
        measured = lift((i, j) -> halfspec[i, j, :], output, reference)
        curves = ((measured, Cycled(1), :solid, "Measured"), (lift(reconstruct, solution, output, reference), colorant"#e36837", :dash, "Identified"))
        for (S, color, linestyle, label) in curves
            lines!(ax_S, lift(s -> Point2f.(freq, level.(abs.(s))), S); color, linestyle, label, linewidth = 2.)
        end
        on(s -> ylims!(ax_S, padded_limits(filter(isfinite, level.(abs.(s))))...), measured, update = true)
        Legend(graphs[5, 1], ax_S, orientation = :horizontal, halign = :left, framevisible = false, tellwidth = false, labelsize = 14.)
        foreach(ax -> mark_modes!(ax, selection), (ax_sv, ax_S))
        rowsize!(graphs, 1, Relative(0.4))
        rowgap!(graphs, 8.)

        # Modal parameters
        table = lift((s, sol, f) -> modes_table(s, sol, f), selection, solution, fsdd)
        table!(side[3, 1], lift(first, table), (48., 85., 75., 110., 105., 75.))

        # MAC matrix and mode shapes, chosen among the rows of the table
        shapes = GridLayout(side[4, 1], halign = :left)
        mac_axis!(shapes[1, 1], solution, colorbar = false)

        graph = GridLayout(shapes[1, 2])
        row = Observable(1)
        mode = lift((r, t) -> isempty(t[2]) ? (0, 0) : t[2][clamp(r, 1, length(t[2]))], row, table)
        title = lift((r, t) -> isempty(t[2]) ? "No mode" : "Mode $(clamp(r, 1, length(t[2]))) (not mass-normalized)", row, table)
        ax_ms = Axis(graph[1, 1]; title, xlabel = "Channel", ylabel = "Amplitude", xticks = 1:cld(max(no, nref), 10):max(no, nref), yticks = -1:1, AXIS_STYLE...)
        # The modal model and FSDD have the same number of channels. Their signs are arbitrary: the second one is that of the first one
        shape(sol, i) = isnothing(sol) || i == 0 ? Float64[] : real.(sol.ms[:, i])
        reference_shape = lift((sol, m) -> shape(sol, m[1]), solution, mode)
        fsdd_shape = lift(fsdd, mode, reference_shape) do f, m, ref
            ϕ = shape(f, m[2])
            isempty(ϕ) || isempty(ref) || sum(ϕ.*ref) ≥ 0 ? ϕ : -ϕ
        end
        scatterlines!(ax_ms, lift(ϕ -> Point2f.(eachindex(ϕ), ϕ), reference_shape), color = Cycled(1), linestyle = :solid, label = "Identified")
        scatter!(ax_ms, lift(ϕ -> Point2f.(eachindex(ϕ), ϕ), fsdd_shape), color = :transparent, strokecolor = colorant"#e36837", strokewidth = 2., markersize = 13., label = "FSDD")
        limits!(ax_ms, 0.5, max(no, nref) + 0.5, -1.15, 1.15)
        browse = GridLayout(graph[2, 1], tellwidth = false)
        change(step) = row[] = clamp(clamp(row[], 1, max(1, length(table[][2]))) + step, 1, max(1, length(table[][2])))
        add_button!(() -> change(-1), browse[1, 1], "Previous")
        add_button!(() -> change(1), browse[1, 2], "Next")
        Legend(graph[3, 1], ax_ms, orientation = :horizontal, framevisible = false, tellwidth = false, labelsize = 13., padding = (0., 0., 0., 0.))
        rowgap!(graph, 6.)
        colgap!(browse, 6.)
        colsize!(shapes, 1, Fixed(205.))
        colsize!(shapes, 2, Fixed(300.))
        colgap!(shapes, 50.)

        rowgap!(side, 14.)
        colsize!(fig.layout, 2, Fixed(618.))
    end

    return OMAApp(screen, results[]...)
end
