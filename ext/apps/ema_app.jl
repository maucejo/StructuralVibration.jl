"""
    EMAApp

Object returned by `ema_app`, which gives access to the results at any time

**Fields**
- `screen`: Window of the app
- `poles`: Observable containing the selected poles, sorted by natural frequency
- `solution`: Observable containing the `EMASolution` computed from the selected poles, or `nothing` if the selection has changed since the last identification
- `refined`: Observable containing the `MLMMSolution` refined from `solution`, or `nothing` if there is none
"""
struct EMAApp{S, P <: Observable, E <: Observable, R <: Observable}
    screen::S
    poles::P
    solution::E
    refined::R
end

Base.wait(app::EMAApp) = wait(app.screen)
Base.show(io::IO, app::EMAApp) = print(io, "EMAApp: $(length(app.poles[])) selected poles, solution ", isnothing(app.solution[]) ? "not computed" : "computed", ", MLMM refinement ", isnothing(app.refined[]) ? "not computed" : "computed")

"""
    ema_app(prob::EMAProblem; max_order = 30, dpi = [1, 1], window_input = hanning, window_output = window_input, bs = 1024)

Launch an interactive application to perform an experimental modal analysis

The poles are selected on a stabilization diagram, automatically (see `poles_selection`) or by clicking on them. A click on a selected pole removes it. The mode shapes and residues are then computed, and the reconstructed FRFs are compared with the measured ones. The modal model can finally be refined with `MLMM()`.

**Inputs**
- `prob::EMAProblem`: EMA problem, for instance built from a file with `frf_from_uff`. If the variance of the FRFs is given, the uncertainties of the natural frequencies and damping ratios are displayed (95 % confidence intervals).
- `max_order::Int`: Initial maximum model order of the stabilization diagram (default: 30)
- `dpi`: Driving point indices (default: [1, 1])
- `window_input`, `window_output`, `bs`: Windows and block size used to estimate the FRFs, see `poles_variance`. They are only used to compute the uncertainties.

**Output**
- `app`: Object giving access to the results while the window is open or after it has been closed
    * `app.poles[]`: Selected poles
    * `app.solution[]`: `EMASolution` obtained from these poles, or `nothing` if the selection has changed since the last identification
    * `app.refined[]`: `MLMMSolution`, or `nothing` if the current solution has not been refined
    * `app.screen`: Window of the app

The function returns immediately. In a script, use `wait(app)` to wait until the window is closed.
"""
function ema_app(prob::EMAProblem; max_order::Int = 30, dpi = [1, 1], window_input = hanning, window_output = window_input, bs::Int = 1024)
    max_order ≥ 2 || throw(ArgumentError("max_order must be at least equal to 2"))

    (; frf, freq, quantity) = prob
    no, ni = size(frf)[1:2]
    1 ≤ dpi[1] ≤ no && 1 ≤ dpi[2] ≤ ni || throw(ArgumentError("The driving point indices must correspond to an output and an input of the FRFs"))

    windows = (; window_input, window_output, bs)
    factor = quantity_factor.(quantity, 2π*freq)        # Conversion of the admittance to the measured quantity
    name = Dict(Displacement() => "Admittance (dB, ref. 1 m/N)", Velocity() => "Mobility (dB, ref. 1 m/s/N)", Acceleration() => "Accelerance (dB, ref. 1 m/s²/N)")[quantity]

    compute_diagram(order, alg, tol_fn, tol_ξ, min_mac) = DiagramPoles(stabilization(prob, order, alg, stabcrit = [tol_fn/100, tol_ξ/100], min_mac = min_mac), alg)
    identify(diagram, selection) = identify_modes(prob, selection, diagram.alg; dpi, windows...)
    function refine(id, selection)
        id.selection == selection || throw(ArgumentError("identify the modes first"))
        isnothing(id.solution) && throw(ArgumentError("no pole is selected"))
        return (; id, mlmm = solve(prob, id.solution.poles, MLMM(); dpi, windows...))
    end

    ## Application
    results = Ref{Any}()
    screen = launch_app("Experimental modal analysis", size = (1600, 1000)) do fig
        # Graphs
        graphs = GridLayout(fig[2, 1])
        ax_s = Axis(graphs[1, 1]; ylabel = "Model order", title = "Click on a pole to select it or to remove it", yticklabelspace = 45., xgridvisible = false, ygridvisible = false, AXIS_STYLE...)
        ax_H = Axis(graphs[3, 1]; ylabel = name, yticklabelspace = 45., AXIS_STYLE...)
        ax_φ = Axis(graphs[4, 1]; xlabel = "Frequency (Hz)", ylabel = "Phase (°)", yticks = -180:90:180, yticklabelspace = 45., AXIS_STYLE...)
        linkxaxes!(ax_s, ax_H, ax_φ)

        # Control panel
        side = GridLayout(fig[2, 2])
        panel = control_panel(side[1, 1], padding = (18., 18., 14., 14.))
        parameters, show_all, response, input = stabilization_controls!(panel, [("LSCF", LSCF()), ("pLSCF", pLSCF()), ("LSCE", LSCE())], max_order,
            (("Output", no, dpi[1]), ("Input", ni, dpi[2])))

        # Computations
        commands = GridLayout(side[2, 1], halign = :left)
        diagram, = add_run_button!(compute_diagram, commands[1, 1], "Compute diagram", parameters...)
        selection = Observable(preselect_poles(diagram[]))
        on(d -> selection[] = update_selection(selection[], d), diagram)
        selectors = GridLayout(commands[1, 2], halign = :left)
        add_button!(() -> selection[] = preselect_poles(diagram[]), selectors[1, 1], "Select automatically")
        add_button!(() -> selection[] = SelectedPole[], selectors[1, 2], "Clear")
        id, = add_run_button!(identify, commands[2, 1], "Identify modes", diagram, selection)
        refinement, = add_run_button!(refine, commands[2, 2], "Refine (MLMM)", id, selection, result = Observable{Any}(nothing))
        colgap!(commands, 24.)
        rowgap!(commands, 10.)

        # Results that correspond to the current selection
        solution = Observable{Any}(nothing)
        refined = Observable{Any}(nothing)
        onany(id, selection, refinement, update = true) do identified, selected, r
            current = identified.selection == selected
            solution[] = current ? identified.solution : nothing
            refined[] = current && !isnothing(r) && r.id === identified ? r.mlmm : nothing
        end
        results[] = (lift(s -> ComplexF64[p.pole for p in s], selection), solution, refined)

        # Stabilization diagram
        stabilization_axis!(ax_s, graphs[2, 1], diagram, selection, show_all, freq, frf)

        # Measured and reconstructed FRFs
        level(x) = x > 0 && isfinite(x) ? 20log10(x) : NaN
        reconstruct(sol, i, j) = isnothing(sol) ? fill(complex(NaN), length(freq)) :
            vec(frf_reconstruction(sol.res[:, [i], [j]], sol.poles, freq; lr = sol.lr[[i], [j]], ur = sol.ur[[i], [j]], quantity))
        curves = ((lift((i, j) -> frf[i, j, :].*factor, response, input), Cycled(1), :solid, "Measured"),
                  (lift(reconstruct, solution, response, input), colorant"#e36837", :dash, "Identified"),
                  (lift((r, i, j) -> reconstruct(isnothing(r) ? nothing : r.sol, i, j), refined, response, input), :black, :dot, "Refined (MLMM)"))
        for (H, color, linestyle, label) in curves
            lines!(ax_H, lift(h -> Point2f.(freq, level.(abs.(h))), H); color, linestyle, label, linewidth = 2.)
            lines!(ax_φ, lift(h -> Point2f.(freq, rad2deg.(angle.(h))), H); color, linestyle, linewidth = 2.)
        end
        on(h -> ylims!(ax_H, dB_limits(level.(abs.(h)))...), curves[1][1], update = true)
        ylims!(ax_φ, -190., 190.)
        Legend(graphs[5, 1], ax_H, orientation = :horizontal, halign = :left, framevisible = false, tellwidth = false, labelsize = 14.)
        foreach(ax -> mark_modes!(ax, selection), (ax_H, ax_φ))
        rowsize!(graphs, 1, Relative(0.45))
        rowsize!(graphs, 4, Relative(0.14))
        rowgap!(graphs, 8.)

        # Modal parameters. The last columns are empty without refinement
        table!(side[3, 1], lift((s, i, r) -> modes_table(s, i, r), selection, id, refined), (42., 135., 125., 140., 125.))

        # MAC matrix of the last solution
        last_solution = Observable{Any}(nothing)
        onany((sol, r) -> last_solution[] = isnothing(r) ? sol : r.sol, solution, refined, update = true)
        mac_axis!(side[4, 1], last_solution)

        rowgap!(side, 14.)
        colsize!(fig.layout, 2, Fixed(618.))
    end

    return EMAApp(screen, results[]...)
end
