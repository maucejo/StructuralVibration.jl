# Elements shared by `ema_app` and `oma_app`

"""
    stabilization_controls!(panel, methods, max_order, channels)

Add the parameters of the stabilization diagram and the menus of the displayed spectrum to the control panel

**Inputs**
- `panel`: GridLayout of the control panel
- `methods`: Vector of pairs (name, algorithm)
- `max_order`: Initial maximum order
- `channels`: Two tuples (label, number of channels, default channel)

**Outputs**
- `parameters`: Observables corresponding to the maximum order, the algorithm, the criteria on the frequency and on the damping (%), and the minimum MAC
- `show_all`: Observable indicating if the unstable poles are displayed
- `i`, `j`: Observables containing the selected channels
"""
function stabilization_controls!(panel, methods, max_order, channels)
    alg = add_menu!(panel[1, 1], panel[2, 1], "Method", methods)
    orders = 2:max(60, 2max_order)
    marks(values, range) = ([(v - first(range))/(last(range) - first(range)) for v in values], [string(v) for v in values])
    order = add_param!(panel, 1, 2, orders, max_order, v -> "Maximum order : $v", marks((first(orders), last(orders)÷2, last(orders)), orders)...)
    tol_fn = add_param!(panel, 2, 1, 0.1:0.1:5., 1., v -> "Frequency criterion : $v %", marks((0.1, 1., 5.), 0.1:0.1:5.)...)
    tol_ξ = add_param!(panel, 2, 2, 1.:1.:50., 5., v -> "Damping criterion : $v %", marks((1, 10, 50), 1:50)...)
    min_mac = add_param!(panel, 3, 1, 0.5:0.01:1., 0.95, v -> "Minimum MAC : $v", marks((0.5, 0.75, 1.), 0.5:0.01:1.)...)
    show_all = add_checkbox!(panel[6, 2], "Show unstable poles", checked = true)
    i, j = map(enumerate(channels)) do (c, (label, n, default))
        add_menu!(panel[7, c], panel[8, c], label, [(string(k), k) for k in 1:n], default = string(default))
    end
    for r in 1:7
        rowgap!(panel, r, isodd(r) ? 4. : 26.)
    end
    colgap!(panel, 1, 26.)

    return (order, alg, tol_fn, tol_ξ, min_mac), show_all, i, j
end

"""
    stabilization_axis!(ax, legend_position, diagram, selection, show_all, freq, spectrum)

Plot an interactive stabilization diagram: a click on a pole adds it to the selection or removes it

**Inputs**
- `ax`: Axis
- `legend_position`: Position of the legend, e.g. `fig[2, 1]`
- `diagram`: Observable containing the `DiagramPoles`
- `selection`: Observable containing the selected poles, modified by the clicks
- `show_all`: Observable indicating if the unstable poles are displayed
- `freq`: Frequencies (Hz)
- `spectrum`: Spectra whose power spectrum indicator function is displayed
"""
function stabilization_axis!(ax, legend_position, diagram, selection, show_all, freq, spectrum)
    lines!(ax, lift(d -> Point2f.(freq, scaled_psif(spectrum, length(d.stab.poles))), diagram), color = :gray75, linestyle = :solid, linewidth = 1.5, label = "PSIF (log scale)")
    categories = ((0, :red, :xcross, "Not stable"), (1, :blue, :circle, "Stable freq."),
                  (2, :darkorange, :diamond, "Stable freq. & damp."), (3, :green, :star4, "Stable freq., damp. & MAC"))
    for (level, color, marker, label) in categories
        points = lift(d -> [Point2f(f, p.order) for (f, p, l) in zip(d.fn, d.poles, d.level) if l == level], diagram)
        scatter!(ax, points; color, marker, label, markersize = 10., visible = level == 0 ? show_all : true)
    end
    scatter!(ax, lift(s -> [Point2f(natural_frequency(p), p.order) for p in s], selection), color = :transparent, strokecolor = :black, strokewidth = 2., markersize = 20., label = "Selected")
    Legend(legend_position, ax, orientation = :horizontal, nbanks = 2, halign = :left, framevisible = false, tellwidth = false, labelsize = 14.)
    on(d -> ylims!(ax, 0., length(d.stab.poles) + 1.), diagram, update = true)
    xlims!(ax, freq[1], freq[end])

    visible(level) = show_all[] || level > 0
    on_click!(ax) do f, order, scale
        p = nearest_pole(diagram[], f, order, scale; visible)
        isnothing(p) || (selection[] = toggle_pole(selection[], p))
    end
end

# Call `action(x, y, scale)` when the axis is clicked, where `scale` is the number of pixels per unit of each axis. A drag still zooms.
function on_click!(action, ax)
    register_interaction!(ax, :selection) do event::MouseEvent, ax
        event.type === MouseEventTypes.leftclick || return Consume(false)
        action(event.data[1], event.data[2], widths(ax.scene.viewport[])./widths(ax.finallimits[]))
        return Consume(true)
    end
end

# Vertical lines at the natural frequencies of the selected poles. The limits of the y-axis must be set, since Makie cannot compute them if no pole is selected.
mark_modes!(ax, selection) = vlines!(ax, lift(s -> natural_frequency.(s), selection), color = (:gray40, 0.5), linewidth = 1., linestyle = :dash, xautolimits = false)

"""
    table!(position, columns, widths)

Display a table, whose number of columns can change

**Inputs**
- `position`: Position in the figure
- `columns`: Observable containing a vector of (title, rows), with `length(widths)` elements at most
- `widths`: Widths of the columns
"""
function table!(position, columns, widths)
    table = GridLayout(position, halign = :left, valign = :top, tellwidth = false)
    for (c, width) in enumerate(widths)
        column(f) = lift(x -> c ≤ length(x) ? f(x[c]) : "", columns)
        Label(table[1, c], column(first), font = :bold, fontsize = 14., halign = :left, tellwidth = false)
        Label(table[2, c], column(x -> join(last(x), '\n')), fontsize = 14., halign = :left, justification = :left, tellwidth = false, color = :gray20)
        colsize!(table, c, Fixed(width))
    end
    colgap!(table, 6.)
    rowgap!(table, 4.)

    return table
end

"""
    mac_axis!(position, solution; colorbar = true)

Display the MAC matrix of the mode shapes of the modal model contained in the observable `solution`, equal to `nothing` if there is none
"""
function mac_axis!(position, solution; colorbar = true)
    mac_matrix = lift(sol -> isnothing(sol) ? fill(NaN, 1, 1) : Matrix{Float64}(mac(sol.ms, sol.ms)), solution)
    mode_ticks = lift(m -> (ticks = collect(1:cld(size(m, 1), 10):size(m, 1)); (Float64.(ticks), string.(ticks))), mac_matrix)

    graph = GridLayout(position, halign = :left)
    ax = Axis(graph[1, 1]; title = "MAC matrix", xlabel = "Mode", ylabel = "Mode", aspect = DataAspect(), xticks = mode_ticks, yticks = mode_ticks, AXIS_STYLE...)
    hm = heatmap!(ax, mac_matrix, colorrange = (0., 1.), colormap = :Blues)
    if colorbar
        Colorbar(graph[1, 2], hm)
        colsize!(graph, 1, Aspect(1, 1.))
    end
    on(m -> limits!(ax, 0.5, size(m, 1) + 0.5, 0.5, size(m, 2) + 0.5), mac_matrix, update = true)

    return ax
end
