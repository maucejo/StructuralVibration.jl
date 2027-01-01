"""
    EMAApp

Object returned by `ema_app`, which gives access to the results at any time

**Fields**
- `screen`: Window of the app
- `poles`: Observable containing the selected poles, sorted by natural frequency
- `solution`: Observable containing the `EMASolution` computed from the selected poles, or `nothing` if the selection has changed since the last identification
- `refined`: Observable containing the `MLMMSolution` refined from `solution`, or `nothing` if there is none
- `indicators`, `refined_indicators`: Observables containing the `ModalIndicators` of these solutions, or `nothing`
"""
struct EMAApp{S, P <: Observable, E <: Observable, R <: Observable, I <: Observable, J <: Observable}
    screen::S
    poles::P
    solution::E
    refined::R
    indicators::I
    refined_indicators::J
end

Base.wait(app::EMAApp) = wait(app.screen)
Base.show(io::IO, app::EMAApp) = print(io, "EMAApp: $(length(app.poles[])) selected poles, solution ", isnothing(app.solution[]) ? "not computed" : "computed", ", MLMM refinement ", isnothing(app.refined[]) ? "not computed" : "computed")

"""
    ema_app(prob::EMAProblem; max_order = 30, min_prom = 5., dpi = [1, 1], nodes = nothing, directions = nothing, elts = nothing, window_input = hanning, window_output = window_input, bs = 1024)

Launch an interactive application to perform an experimental modal analysis

The poles are selected on a stabilization diagram, automatically (see `poles_selection`) or by clicking on them. A click on a selected pole removes it. The mode shapes and residues are then computed, and the reconstructed FRFs are compared with the measured ones. The modal model can finally be refined with `MLMM()`.

If a Sdof method is chosen (`PeakPicking`, `CircleFit` or `LSFit`), the stabilization diagram is replaced with the average magnitude of the FRFs, and the modes are selected by clicking on its peaks.

**Inputs**
- `prob::EMAProblem`: EMA problem, for instance built from a file with `frf_from_uff`. If the variance of the FRFs is given, the uncertainties of the natural frequencies and damping ratios are displayed (95 % confidence intervals).
- `max_order::Int`: Initial maximum model order of the stabilization diagram (default: 30)
- `min_prom::Real`: Initial minimum prominence of the peaks, in dB, between 0 and 40 (default: 5). It is only used by the Sdof methods.
- `dpi`: Driving point indices (default: [1, 1])
- `nodes`, `directions`, `elts`: Coordinates and measurement directions of the channels, and elements connecting them, used to display the mode shapes (see `oma_app`). The channels are the outputs, or the inputs if they are more numerous (roving hammer test). By default, the amplitudes are displayed channel by channel.
- `window_input`, `window_output`, `bs`: Windows and block size used to estimate the FRFs, see `poles_variance`. They are only used to compute the uncertainties.

**Output**
- `app`: Object giving access to the results while the window is open or after it has been closed
    * `app.poles[]`: Selected poles
    * `app.solution[]`: `EMASolution` obtained from these poles, or `nothing` if the selection has changed since the last identification
    * `app.refined[]`: `MLMMSolution`, or `nothing` if the current solution has not been refined
    * `app.indicators[]`, `app.refined_indicators[]`: `ModalIndicators` of these two solutions, or `nothing`
    * `app.screen`: Window of the app

The function returns immediately. In a script, use `wait(app)` to wait until the window is closed.
"""
function ema_app(prob::EMAProblem; max_order::Int = 30, min_prom::Real = 5., dpi = [1, 1], nodes = nothing, directions = nothing, elts = nothing, window_input = hanning, window_output = window_input, bs::Int = 1024)
    max_order ≥ 2 || throw(ArgumentError("max_order must be at least equal to 2"))
    0 ≤ min_prom ≤ 40 || throw(ArgumentError("min_prom must be between 0 and 40 dB"))

    (; frf, freq, quantity) = prob
    no, ni = size(frf)[1:2]
    1 ≤ dpi[1] ≤ no && 1 ≤ dpi[2] ≤ ni || throw(ArgumentError("The driving point indices must correspond to an output and an input of the FRFs"))

    geometry = shape_geometry(max(no, ni), nodes, directions, elts)
    windows = (; window_input, window_output, bs)
    factor = quantity_factor.(quantity, 2π*freq)        # Conversion of the admittance to the measured quantity
    name = Dict(Displacement() => "Admittance (dB, ref. 1 m/N)", Velocity() => "Mobility (dB, ref. 1 m/s/N)", Acceleration() => "Accelerance (dB, ref. 1 m/s²/N)")[quantity]

    compute_diagram(order, alg::SdofEMA, tol_fn, tol_ξ, min_mac, prominence) = PeakDiagram(prob, alg, prominence)
    compute_diagram(order, alg::MdofEMA, tol_fn, tol_ξ, min_mac, prominence) = DiagramPoles(stabilization(prob, order, alg, stabcrit = [tol_fn/100, tol_ξ/100], min_mac = min_mac), alg)
    identify(diagram, selection) = identify_modes(prob, selection, diagram.alg; dpi, windows...)
    function refine(id, selection)
        id.selection == selection || throw(ArgumentError("identify the modes first"))
        isnothing(id.solution) && throw(ArgumentError("no pole is selected"))
        mlmm = solve(prob, id.solution.poles, MLMM(); dpi, windows...)
        return (; id, mlmm, indicators = modal_indicators(prob, mlmm.sol; dpi))
    end

    ## Application
    results = Ref{Any}()
    screen = launch_app("Experimental modal analysis", size = (1600, 1000)) do fig
        # Graphs
        graphs = GridLayout(fig[2, 1])
        ax_s = Axis(graphs[1, 1]; yticklabelspace = 45., xgridvisible = false, ygridvisible = false, AXIS_STYLE...)
        title_H = Observable("")
        ax_H = Axis(graphs[3, 1]; ylabel = name, title = title_H, yticklabelspace = 45., AXIS_STYLE...)
        ax_φ = Axis(graphs[4, 1]; xlabel = "Frequency (Hz)", ylabel = "Phase (°)", yticks = -180:90:180, yticklabelspace = 45., AXIS_STYLE...)
        linkxaxes!(ax_s, ax_H, ax_φ)

        # Control panel
        side = GridLayout(fig[2, 2])
        panel = control_panel(side[1, 1], padding = (18., 18., 14., 14.))
        parameters, _, response, input = stabilization_controls!(panel, [("LSCF", LSCF()), ("pLSCF", pLSCF()), ("LSCE", LSCE()), ("PeakPicking (Sdof)", PeakPicking()), ("CircleFit (Sdof)", CircleFit()), ("LSFit (Sdof)", LSFit())], max_order,
            (("Output", no, dpi[1]), ("Input", ni, dpi[2])); min_prom = Float64(min_prom))
        toolbar = GridLayout(graphs[2, 1], halign = :right, valign = :bottom, tellwidth = false, tellheight = false)
        show_all = add_unstable_checkbox!(toolbar[1, 1])

        # Computations
        commands = GridLayout(side[2, 1], halign = :left)
        diagram, = add_run_button!(compute_diagram, commands[1, 1], "Compute diagram", parameters...)
        selection = Observable(preselect_poles(diagram[]))
        on(d -> selection[] = update_selection(selection[], d), diagram)
        selectors = GridLayout(commands[1, 2], halign = :left)
        add_button!(() -> selection[] = preselect_poles(diagram[]), selectors[1, 1], "Select automatically")
        add_button!(() -> selection[] = SelectedPole[], selectors[1, 2], "Clear")
        shown = add_view_button!(selectors[1, 3])
        id, = add_run_button!(identify, commands[2, 1], "Identify modes", diagram, selection)
        refinement, = add_run_button!(refine, commands[2, 2], "Refine (MLMM)", id, selection, result = Observable{Any}(nothing))
        colgap!(commands, 24.)
        rowgap!(commands, 10.)

        # Results that correspond to the current selection
        solution = Observable{Any}(nothing)
        refined = Observable{Any}(nothing)
        indicators = Observable{Any}(nothing)
        refined_indicators = Observable{Any}(nothing)
        onany(id, selection, refinement, update = true) do identified, selected, r
            current = identified.selection == selected
            solution[] = current ? identified.solution : nothing
            indicators[] = current ? identified.indicators : nothing
            is_refined = current && !isnothing(r) && r.id === identified
            refined[] = is_refined ? r.mlmm : nothing
            refined_indicators[] = is_refined ? r.indicators : nothing
        end
        results[] = (lift(s -> ComplexF64[p.pole for p in s], selection), solution, refined, indicators, refined_indicators)

        # Stabilization diagram
        stabilization_axis!(ax_s, graphs[2, 1], diagram, selection, show_all, freq, frf)

        # Measured and reconstructed FRFs
        level(x) = x > 0 && isfinite(x) ? 20log10(x) : NaN
        reconstruct(sol, i, j) = isnothing(sol) ? fill(complex(NaN), length(freq)) : vec(frf_reconstruction(sol.res[:, [i], [j]], sol.poles, freq; lr = sol.lr[[i], [j]], ur = sol.ur[[i], [j]], quantity))
        curves = ((lift((i, j) -> frf[i, j, :].*factor, response, input), Cycled(1), :solid, "Measured"), (lift(reconstruct, solution, response, input), colorant"#e36837", :dash, "Identified"), (lift((r, i, j) -> reconstruct(isnothing(r) ? nothing : r.sol, i, j), refined, response, input), :black, :dot, "Refined (MLMM)"))
        for (H, color, linestyle, label) in curves
            lines!(ax_H, lift(h -> Point2f.(freq, level.(abs.(h))), H); color, linestyle, label, linewidth = 2.)
            lines!(ax_φ, lift(h -> Point2f.(freq, rad2deg.(angle.(h))), H); color, linestyle, linewidth = 2.)
        end
        fit(ind, i, j, label) = isnothing(ind) ? String[] : ["$(fixed_digits(ind.frac[i, j], 4)) ($label)"]
        onany(indicators, refined_indicators, response, input, update = true) do ind, r, i, j
            values = [fit(ind, i, j, "identified"); fit(r, i, j, "refined")]
            title_H[] = isempty(values) ? " " : "FRAC: " * join(values, ", ")
        end
        on(h -> ylims!(ax_H, dB_limits(level.(abs.(h)))...), curves[1][1], update = true)
        ylims!(ax_φ, -190., 190.)
        Legend(graphs[5, 1], ax_H, orientation = :horizontal, halign = :left, framevisible = false, tellwidth = false, labelsize = 14.)
        foreach(ax -> mark_modes!(ax, selection), (ax_H, ax_φ))
        rowsize!(graphs, 1, Relative(0.45))
        rowsize!(graphs, 4, Relative(0.14))
        rowgap!(graphs, 8.)

        # Indicators of the last solution, i.e. the refined one if it is available
        last_model = Observable{Any}((ComplexF64[], nothing))
        onany(indicators, refined_indicators, update = true) do ind, r
            last_model[] = !isnothing(r) ? (refined[].sol.poles, r) : !isnothing(ind) ? (solution[].poles, ind) : (ComplexF64[], nothing)
        end

        # Modal parameters and indicators. The last columns of the parameters are empty without refinement
        parameters_view = (lift((s, i, r) -> modes_table(s, i, r), selection, id, refined), (42., 135., 125., 140., 125.))
        indicators_view = (lift(m -> indicators_table(m...), last_model), (48., 80., 75., 75., 80., 75., 75.))
        table!(side[3, 1], (parameters_view, indicators_view), shown)

        last_indicators = Observable{Any}(nothing)
        on(m -> last_indicators[] = m[2], last_model, update = true)

        # Mode shapes before and after the refinement
        shapes = lift(solution, refined) do sol, r
            isnothing(sol) && return Tuple{Vector{Float64}, Vector{Float64}}[]
            kept(k) = isnothing(r) ? 0 : something(findfirst(==(k), r.kept), 0)
            return paired_shapes(sol.ms, isnothing(r) ? nothing : r.sol.ms, [(k, kept(k)) for k in eachindex(sol.poles)])
        end
        mac_and_shapes!(side[4, 1], last_indicators, geometry, shapes, ["Identified", "Refined"], "largest component: 1")

        rowgap!(side, 14.)
        colsize!(fig.layout, 2, Fixed(618.))
    end

    return EMAApp(screen, results[]...)
end
