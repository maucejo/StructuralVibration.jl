# Elements shared by `ema_app` and `oma_app`

"""
    stabilization_controls!(panel, methods, max_order, channels; min_prom = nothing)

Add the parameters of the stabilization diagram and the menus of the displayed spectrum to the control panel

**Inputs**
- `panel`: GridLayout of the control panel
- `methods`: Vector of pairs (name, algorithm)
- `max_order`: Initial maximum order
- `channels`: Two tuples (label, number of channels, default channel)
- `min_prom`: Initial minimum prominence of the peaks (dB), for the Sdof methods. If it is given, it replaces the checkbox in the panel (default: nothing)

**Outputs**
- `parameters`: Observables corresponding to the maximum order, the algorithm, the criteria on the frequency and on the damping (%), the minimum MAC, and the minimum prominence if `min_prom` is given
- `show_all`: Observable indicating if the unstable poles are displayed. If `min_prom` is given, its checkbox must be added with `add_unstable_checkbox!`.
- `i`, `j`: Observables containing the selected channels
"""
function stabilization_controls!(panel, methods, max_order, channels; min_prom = nothing)
    alg = add_menu!(panel[1, 1], panel[2, 1], "Method", methods)
    orders = 2:max(60, 2max_order)
    marks(values, range) = ([(v - first(range))/(last(range) - first(range)) for v in values], [string(v) for v in values])
    order = add_param!(panel, 1, 2, orders, max_order, v -> "Maximum order : $v", marks((first(orders), last(orders)÷2, last(orders)), orders)...)
    tol_fn = add_param!(panel, 2, 1, 0.1:0.1:5., 1., v -> "Frequency criterion : $v %", marks((0.1, 1., 5.), 0.1:0.1:5.)...)
    tol_ξ = add_param!(panel, 2, 2, 1.:1.:50., 5., v -> "Damping criterion : $v %", marks((1, 10, 50), 1:50)...)
    min_mac = add_param!(panel, 3, 1, 0.5:0.01:1., 0.95, v -> "Minimum MAC : $v", marks((0.5, 0.75, 1.), 0.5:0.01:1.)...)
    parameters = (order, alg, tol_fn, tol_ξ, min_mac)
    if isnothing(min_prom)
        show_all = add_unstable_checkbox!(panel[6, 2])
    else
        show_all = nothing
        prominence = add_param!(panel, 3, 2, 0.:0.5:40., min_prom, v -> "Peak prominence : $v dB", marks((0, 20, 40), 0:0.5:40)...)
        parameters = (parameters..., prominence)
    end
    i, j = map(enumerate(channels)) do (c, (label, n, default))
        add_menu!(panel[7, c], panel[8, c], label, [(string(k), k) for k in 1:n], default = string(default))
    end
    for r in 1:7
        rowgap!(panel, r, isodd(r) ? 4. : 26.)
    end
    colgap!(panel, 1, 26.)

    return parameters, show_all, i, j
end

add_unstable_checkbox!(position) = add_checkbox!(position, "Show unstable poles", checked = true)

"""
    stabilization_axis!(ax, legend_position, diagram, selection, show_all, freq, spectrum)

Plot an interactive diagram: a click on a pole adds it to the selection or removes it

It is either a stabilization diagram, or the average magnitude of the FRFs and its peaks for the Sdof methods

**Inputs**
- `ax`: Axis, whose title and vertical label depend on the type of diagram
- `legend_position`: Position of the legend, e.g. `fig[2, 1]`
- `diagram`: Observable containing the `DiagramPoles` or the `PeakDiagram`
- `selection`: Observable containing the selected poles, modified by the clicks
- `show_all`: Observable indicating if the unstable poles are displayed
- `freq`: Frequencies (Hz)
- `spectrum`: Spectra whose power spectrum indicator function is displayed
"""
function stabilization_axis!(ax, legend_position, diagram, selection, show_all, freq, spectrum)
    background = lines!(ax, lift(d -> Point2f.(freq, background_curve(d, spectrum)), diagram), color = :gray75, linestyle = :solid, linewidth = 1.5)
    categories = ((0, :red, :xcross, "Not stable"), (1, :blue, :circle, "Stable freq."),
                  (2, :darkorange, :diamond, "Stable freq. & damp."), (3, :green, :star4, "Stable freq., damp. & MAC"),
                  (PEAK_LEVEL, :blue, :circle, "Peaks"))
    markers = map(categories) do (level, color, marker, label)
        points = lift(d -> [Point2f(pole_position(d, p)...) for (p, l) in zip(d.poles, d.level) if l == level], diagram)
        scatter!(ax, points; color, marker, label, markersize = 10., visible = level == 0 ? show_all : true)
    end
    # The selection is updated before this observable if the diagram has changed
    selected = scatter!(ax, lift(s -> [Point2f(pole_position(diagram[], p)...) for p in s], selection), color = :transparent, strokecolor = :black, strokewidth = 2., markersize = 20., label = "Selected")

    # Legend, title and limits
    entries(d::DiagramPoles) = ([background, markers[1:4]..., selected], ["PSIF (log scale)", getindex.(categories[1:4], 4)..., "Selected"])
    entries(d::PeakDiagram) = ([background, markers[5], selected], ["Average magnitude of the FRFs", "Peaks", "Selected"])
    titles(d::DiagramPoles) = ("Model order", "Click on a pole to select it or to remove it")
    titles(d::PeakDiagram) = ("Admittance (dB)", "Click on a peak to select it or to remove it")
    legend = Ref{Any}(nothing)
    on(diagram, update = true) do d
        ylims!(ax, diagram_limits(d)...)
        ax.ylabel[], ax.title[] = titles(d)
        isnothing(legend[]) || delete!(legend[])
        legend[] = Legend(legend_position, entries(d)..., orientation = :horizontal, nbanks = 2, halign = :left, framevisible = false, tellwidth = false, labelsize = 14.)
    end
    xlims!(ax, freq[1], freq[end])

    visible(level) = show_all[] || level > 0
    on_click!(ax) do f, y, scale
        p = nearest_pole(diagram[], f, y, scale; visible)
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
    table!(position, views, shown)

Display one table among several ones

**Inputs**
- `position`: Position in the figure
- `views`: Tables that can be displayed. Each one is a tuple (columns, widths), where `columns` is an observable containing a vector of (title, rows), with `length(widths)` elements at most, and `widths` contains the widths of the columns.
- `shown`: Observable containing the index of the displayed table
"""
function table!(position, views, shown)
    table = GridLayout(position, halign = :left, valign = :top, tellwidth = false)
    ncols = maximum(v -> length(v[2]), views)
    columns = lift((k, tables...) -> tables[k], shown, first.(views)...)
    for c in 1:ncols
        column(f) = lift(x -> c ≤ length(x) ? f(x[c]) : "", columns)
        Label(table[1, c], column(first), font = :bold, fontsize = 14., halign = :left, tellwidth = false)
        Label(table[2, c], column(x -> join(last(x), '\n')), fontsize = 14., halign = :left, justification = :left, tellwidth = false, color = :gray20)
    end
    on(shown, update = true) do k
        widths = views[k][2]
        foreach(c -> colsize!(table, c, Fixed(c ≤ length(widths) ? widths[c] : 0.)), 1:ncols)
    end
    colgap!(table, 6.)
    rowgap!(table, 4.)

    return table
end

"""
    add_view_button!(position)

Add the button that switches between the table of the modal parameters and that of the indicators

**Output**
- `shown`: Observable equal to 1 (modal parameters) or 2 (indicators)
"""
function add_view_button!(position)
    shown = Observable(1)
    button = add_button!(() -> shown[] = 3 - shown[], position, "Indicators")
    on(k -> button.label[] = k == 1 ? "Indicators" : "Parameters", shown)

    return shown
end

"""
    mac_axis!(position, indicators)

Display the MAC matrix contained in the observable `indicators`, equal to `nothing` if there is no modal model. The values are written in the cells up to 8 modes.
"""
function mac_axis!(position, indicators)
    mac_matrix = lift(ind -> isnothing(ind) ? fill(NaN, 1, 1) : Matrix{Float64}(ind.mac), indicators)
    mode_ticks = lift(m -> (ticks = collect(1:cld(size(m, 1), 10):size(m, 1)); (Float64.(ticks), string.(ticks))), mac_matrix)

    ax = Axis(position; title = "MAC matrix", xlabel = "Mode", ylabel = "Mode", aspect = DataAspect(), xticks = mode_ticks, yticks = mode_ticks, AXIS_STYLE...)
    heatmap!(ax, mac_matrix, colorrange = (0., 1.), colormap = :Blues)

    # The positions, texts and colors are updated together, since their number depends on the number of modes
    function cells(m)
        idx = isnan(m[1]) || size(m, 1) > 8 ? CartesianIndex{2}[] : vec(CartesianIndices(m))
        return [Point2f(i[1], i[2]) for i in idx], [fixed_digits(m[i], 2) for i in idx], [m[i] > 0.5 ? colorant"white" : colorant"gray30" for i in idx]
    end
    positions, strings, colors = cells(mac_matrix[])
    values = text!(ax, positions, text = strings, color = colors, align = (:center, :center), fontsize = 11.)
    on(mac_matrix) do m
        positions, strings, colors = cells(m)
        Makie.update!(values, arg1 = positions, text = strings, color = colors)
    end

    on(m -> limits!(ax, 0.5, size(m, 1) + 0.5, 0.5, size(m, 2) + 0.5), mac_matrix, update = true)

    return ax
end


const SHAPE_COLORS = (Cycled(1), colorant"#e36837")

"""
    shape_axis!(position, geometry, title, first_shape, second_shape)

Display two mode shapes on the geometry of the structure. No interpolation is carried out between the channels if their positions are unknown.

**Inputs**
- `position`: Position in the figure
- `geometry::ShapeGeometry`: Geometry of the structure, see `shape_geometry`
- `title`: Observable containing the title
- `first_shape`, `second_shape`: Observables containing the mode shapes, which are empty if they are not available

**Output**
- `handles`: Plots of the two mode shapes, for the legend
"""
function shape_axis!(position, geometry::ChannelGeometry, title, first_shape, second_shape)
    (; n) = geometry
    ax = Axis(position; title, xlabel = "Channel", ylabel = "Amplitude", xticks = 1:cld(n, 10):n, yticks = -1:1, AXIS_STYLE...)
    hlines!(ax, 0., color = :gray60, linestyle = :solid, linewidth = 1.)
    linesegments!(ax, lift(ϕ -> [Point2f(i, y) for i in eachindex(ϕ) for y in (0., ϕ[i])], first_shape), color = SHAPE_COLORS[1], linestyle = :solid, linewidth = 2.)
    a = scatter!(ax, lift(ϕ -> Point2f.(eachindex(ϕ), ϕ), first_shape), color = SHAPE_COLORS[1])
    b = scatter!(ax, lift(ϕ -> Point2f.(eachindex(ϕ), ϕ), second_shape), color = :transparent, strokecolor = SHAPE_COLORS[2], strokewidth = 2., markersize = 13.)
    limits!(ax, 0.5, n + 0.5, -1.15, 1.15)

    return [a, b]
end

function shape_axis!(position, geometry::LineGeometry, title, first_shape, second_shape)
    (; x) = geometry
    idx = sortperm(x)
    points(ϕ) = isempty(ϕ) ? Point2f[] : Point2f.(x[idx], ϕ[idx])
    ax = Axis(position; title, xlabel = "Position", ylabel = "Amplitude", yticks = -1:1, AXIS_STYLE...)
    a = scatterlines!(ax, lift(points, first_shape), color = SHAPE_COLORS[1], linestyle = :solid)
    b = scatter!(ax, lift(points, second_shape), color = :transparent, strokecolor = SHAPE_COLORS[2], strokewidth = 2., markersize = 13.)
    limits!(ax, padded_limits(x)..., -1.15, 1.15)

    return [a, b]
end

function shape_axis!(position, geometry::SpaceGeometry, title, first_shape, second_shape)
    (; nodes, elts) = geometry
    edges = element_edges(elts)
    points(x) = [Point3f(p...) for p in eachrow(x)]
    deformed(ϕ) = isempty(ϕ) ? Point3f[] : points(deformed_nodes(geometry, ϕ))
    segments(p) = isempty(p) ? Point3f[] : [p[k] for e in edges for k in e]
    initial = points(nodes)

    ax = Axis3(position; title, aspect = :data, titlesize = 18., titlealign = :left, titlefont = :regular, protrusions = (0., 0., 0., 22.), viewmode = :fitzoom, perspectiveness = 0.)
    hidedecorations!(ax)
    hidespines!(ax)
    linesegments!(ax, segments(initial), color = :gray75, linestyle = :solid, linewidth = 1.)
    scatter!(ax, initial, color = :gray75, markersize = 5.)

    shape = lift(deformed, first_shape)
    # Without elements, the displacement of each channel is displayed
    linesegments!(ax, lift(p -> !isempty(edges) || isempty(p) ? segments(p) : [q for k in eachindex(p) for q in (initial[k], p[k])], shape), color = SHAPE_COLORS[1], linestyle = :solid, linewidth = 2.)
    a = scatter!(ax, shape, color = SHAPE_COLORS[1], markersize = 8.)
    b = scatter!(ax, lift(deformed, second_shape), color = :transparent, strokecolor = SHAPE_COLORS[2], strokewidth = 1.5, markersize = 11.)

    # The limits are the same for all the modes
    δ = 1.1display_scale(geometry)
    limits!(ax, [(minimum(x) - δ, maximum(x) + δ) for x in eachcol(nodes)]...)

    return [a, b]
end

"""
    mac_and_shapes!(position, indicators, geometry, shapes, labels, scaling)

Display the MAC matrix, and next to it the mode shapes, which are browsed with two buttons

**Inputs**
- `position`: Position in the figure
- `indicators`: Observable containing the `ModalIndicators`, or `nothing`
- `geometry::ShapeGeometry`: Geometry of the structure
- `shapes`: Observable containing the pairs of mode shapes, see `paired_shapes`
- `labels`: Labels of the two mode shapes
- `scaling`: Scaling of the mode shapes, displayed in the title
"""
function mac_and_shapes!(position, indicators, geometry, shapes, labels, scaling)
    layout = GridLayout(position, halign = :left)
    mac_axis!(layout[1, 1], indicators)

    graph = GridLayout(layout[1, 2])
    row = Observable(1)
    current(r, s) = clamp(r, 1, max(1, length(s)))
    title = lift((r, s) -> isempty(s) ? "No mode" : "Mode $(current(r, s)) ($scaling)", row, shapes)
    shape(k) = lift((r, s) -> isempty(s) ? Float64[] : s[current(r, s)][k], row, shapes)
    handles = shape_axis!(graph[1, 1], geometry, title, shape(1), shape(2))

    browse = GridLayout(graph[2, 1], tellwidth = false)
    change(step) = row[] = current(current(row[], shapes[]) + step, shapes[])
    add_button!(() -> change(-1), browse[1, 1], "Previous")
    add_button!(() -> change(1), browse[1, 2], "Next")
    Legend(graph[3, 1], handles, labels, orientation = :horizontal, framevisible = false, tellwidth = false, labelsize = 13., padding = (0., 0., 0., 0.))
    rowgap!(graph, 6.)
    colgap!(browse, 6.)
    colsize!(layout, 1, Fixed(205.))
    colsize!(layout, 2, Fixed(300.))
    colgap!(layout, 50.)

    return layout
end
