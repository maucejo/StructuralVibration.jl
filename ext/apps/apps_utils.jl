"""
    add_marks!(slider, fracs, labels; fontsize = 13., color = :gray40)

Display of graduations under a slider

**Inputs**
- `slider`: Slider object
- `fracs`: Fractions of the slider range where the graduations should be placed (between 0 and 1)
- `labels`: Labels corresponding to the graduations
- fontsize: Font size of the labels (default: 13)
- color: Color of the labels (default: :gray40)

**Output**
- Text objects corresponding to the graduations
"""
function add_marks!(slider, fracs, labels; fontsize = 13., color = :gray40)
    positions = lift(slider.layoutobservables.computedbbox) do bb
        h = height(bb)
        Point2f[(left(bb) + h/2 + f*(width(bb) - h), bottom(bb) - 5.) for f in fracs]
    end
    text!(slider.blockscene, positions, text = labels, align = (:center, :top), fontsize = fontsize, color = color)
end

"""
    add_slider!(panel, row, col, range, startvalue, format, fracs, labels; deps = (), offset = 0)

Add a parameter to the control panel (current value + slider + graduations) and return its slider

Use it instead of `add_param!` when the slider itself is needed, e.g. to set its value with `set_close_to!`

**Inputs**
- See `add_param!`

**Output**
- `slider`: Slider object of the parameter
"""
function add_slider!(panel, row, col, range, startvalue, format, fracs, labels; deps = (), offset = 0)
    label_row = 2row - 1 + offset

    slider = Slider(panel[label_row + 1, col], range = range, startvalue = startvalue, linewidth = 12.,
                    color_active = colorant"#7fc4e8", color_active_dimmed = colorant"#b5dcf1", color_inactive = colorant"#e9e9e9")
    Label(panel[label_row, col], lift(format, slider.value, deps...), halign = :left, fontsize = 16., color = :gray20)
    add_marks!(slider, fracs, labels)

    return slider
end

"""
    add_param!(panel, row, col, range, startvalue, format, fracs, labels; deps = (), offset = 0)
    add_param!(panel, row, range, startvalue, format, fracs, labels; deps = (), offset = 0)

Add a parameter to the control panel: current value + slider + graduations

**Inputs**
- `panel`: GridLayout object corresponding to the control panel
- `row`: Index of the parameter row in the panel (each parameter row spans two rows of the grid)
- `col`: Column of the panel where the parameter should be added (default: 1)
- `range`: Range of the parameter (as a UnitRange or StepRange)
- `startvalue`: Initial value of the parameter
- `format`: Function to format the current value of the parameter for display
- `fracs`: Fractions of the slider range where the graduations should be placed (between 0 and 1)
- `labels`: Labels corresponding to the graduations
- `deps`: Additional observables passed to `format` after the value of the parameter (default: `()`)
- `offset`: Number of grid rows reserved above the parameters (default: 0)

**Output**
- `slider.value`: Observable corresponding to the current value of the parameter
"""
add_param!(panel, row, col, range, startvalue, format, fracs, labels; kwargs...) = add_slider!(panel, row, col, range, startvalue, format, fracs, labels; kwargs...).value

add_param!(panel, row, range, startvalue, format, fracs, labels; kwargs...) = add_param!(panel, row, 1, range, startvalue, format, fracs, labels; kwargs...)

"""
    create_menu!(label_position, menu_position, label, options; default, direction = automatic, tellwidth = false)

Add a menu and its label to the control panel and return the menu

Use it instead of `add_menu!` when the menu itself is needed, e.g. to select an option with `select_option!`

**Inputs**
- `label_position`, `menu_position`: Positions of the label and of the menu in the panel, e.g. `panel[1, 1]` and `panel[2, 1]`
- `label`: Label of the menu
- `options`: Vector of pairs (name, value)
- `default`: Name of the option selected initially (default: first option)
- `direction`: Direction in which the menu opens, `:up` or `:down` (default: automatic)
- `tellwidth`: Take the width of the label into account in the layout of the panel (default: false)

**Output**
- `menu`: Menu object
"""
function create_menu!(label_position, menu_position, label, options; default = first(first(options)), direction = Makie.automatic, tellwidth = false)
    Label(label_position, label, halign = :left, tellwidth = tellwidth, fontsize = 16., color = :gray20)

    return Menu(menu_position, options = options, default = default, fontsize = 15., direction = direction)
end

"""
    add_menu!(label_position, menu_position, label, options; kwargs...)

Add a menu and its label to the control panel

**Inputs**
- See `create_menu!`

**Output**
- `selection`: Observable corresponding to the value of the selected option
"""
add_menu!(label_position, menu_position, label, options; kwargs...) = create_menu!(label_position, menu_position, label, options; kwargs...).selection

"""
    select_option!(menu, value)

Select the option of a menu created by `create_menu!`, given its value
"""
function select_option!(menu, value)
    i = findfirst(option -> last(option) == value, menu.options[])
    isnothing(i) && throw(ArgumentError("The value $value is not in the menu"))
    menu.i_selected[] = i
end

"""
    add_checkbox!(position, label; checked = false)

Add a checkbox and its label to the control panel

**Inputs**
- `position`: Position in the panel, e.g. `panel[1, 1]`
- `label`: Label of the checkbox
- `checked`: Initial state (default: false)

**Output**
- `checked`: Observable corresponding to the state of the checkbox
"""
function add_checkbox!(position, label; checked = false)
    layout = GridLayout(position, halign = :left)
    checkbox = Checkbox(layout[1, 1], checked = checked, size = 18., checkboxcolor_checked = colorant"#7fc4e8",
        checkboxstrokecolor_checked = colorant"#7fc4e8", checkboxstrokecolor_unchecked = :gray40)
    Label(layout[1, 2], label, fontsize = 16., color = :gray20)
    colgap!(layout, 8.)

    return checkbox.checked
end

"""
    add_button!(action, position, label)

Add a button to the control panel

**Inputs**
- `action`: Function without argument, called when the button is clicked
- `position`: Position in the panel, e.g. `panel[1, 1]`
- `label`: Label of the button

**Output**
- `button`: Button object
"""
function add_button!(action, position, label)
    button = Button(position, label = label, fontsize = 15., buttoncolor = colorant"#e9e9e9")
    on(_ -> action(), button.clicks)

    return button
end

"""
    add_run_button!(compute, position, label, inputs...; result = nothing)

Add a button that launches a long computation, together with its status

The computation is run once when the app is created, then only when the button is clicked, and not each time a parameter is changed. The window remains responsive during the computation if Julia is started with several threads. If the computation fails, the previous result is kept and the error is displayed.

**Inputs**
- `compute`: Function called with the values of `inputs`. It must not modify the figure. Random numbers must be drawn from the default generator.
- `position`: Position in the panel, e.g. `panel[1, 1]`
- `label`: Label of the button
- `inputs`: Observables corresponding to the parameters of the computation
- `result`: Observable that receives the results, e.g. `Observable{Any}(nothing)`. If it is given, the computation is not run when the app is created (default: nothing)

**Outputs**
- `result`: Observable containing the last result
- `status`: Observable containing the state of the result (`:ready`, `:outdated`, `:running` or `:failed`)
- `run!`: Function without argument that launches the computation, as a click on the button. It has no effect during a computation.
"""
function add_run_button!(compute, position, label, inputs...; result = nothing)
    current() = map(to_value, inputs)

    launched = isnothing(result)
    computed = Ref{Any}(launched ? current() : nothing)      # Parameters of the last result, whose types can change
    if launched
        result = Observable{Any}(compute(computed[]...))        # The type of the result can depend on the parameters
    end
    status = Observable(launched ? :ready : :outdated)
    message = Observable(launched ? "Up to date" : "Not computed")

    function update_status(state, text)
        message[] = text
        status[] = state
    end
    function update_status()
        if isnothing(computed[])
            update_status(:outdated, "Not computed")
        elseif current() == computed[]
            update_status(:ready, "Up to date")
        else
            update_status(:outdated, "Parameters changed")
        end
    end

    function run!()
        status[] == :running && return
        update_status(:running, "Computing...")

        values = current()
        @async try
            sleep(0.05)     # Display the status before the computation
            result[] = fetch(Threads.@spawn compute(values...))
            computed[] = values
            update_status()
        catch e
            cause = e isa TaskFailedException ? e.task.exception : e
            @error "The computation failed" exception = (cause, catch_backtrace())
            update_status(:failed, "Failed: " * first(split(sprint(showerror, cause), '\n')))
        end
    end

    layout = GridLayout(position, halign = :left)
    add_button!(run!, layout[1, 1], label)
    Label(layout[1, 2], message, fontsize = 15., color = lift(s -> s == :ready ? colorant"gray40" : colorant"#e36837", status))
    colgap!(layout, 12.)

    onany((_...) -> status[] == :running || update_status(), inputs...)

    return result, status, run!
end

"""
    control_panel(position; padding = 18., kwargs...)

Create a framed control panel

**Inputs**
- `position`: Position in the figure, e.g. `fig[2, 2]`
- `padding`: Margin between the frame and the content, either a number or a tuple (left, right, bottom, top) (default: 18)
- `kwargs`: Keywords of the `GridLayout`, e.g. `tellheight = false`

**Output**
- `panel`: GridLayout in which the parameters are added (see `add_param!`, `add_menu!`, `add_checkbox!`, `add_button!` and `add_run_button!`)
"""
function control_panel(position; padding = 18., kwargs...)
    frame = GridLayout(position; kwargs...)
    Box(frame[1, 1], color = :transparent, strokewidth = 1., strokecolor = :gray30, cornerradius = 6.)

    return GridLayout(frame[1, 1], alignmode = Outside(padding...))
end

"""
    autoscale!(ax, x, frozen)

Adapt the limits of the y-axis to the curves `x`, unless the scale is frozen. It is adapted again when released.

**Inputs**
- `ax`: Axis
- `x`: Observable containing the curves
- `frozen`: Observable indicating if the scale is frozen (see `add_checkbox!`)
"""
function autoscale!(ax, x, frozen)
    onany(x, frozen, update = true) do xs, fixed
        fixed || ylims!(ax, padded_limits(xs)...)
    end
end

# Style of the axes
const AXIS_STYLE = (xlabelsize = 18., ylabelsize = 18., xticklabelsize = 14., yticklabelsize = 14.,
    titlesize = 18., titlealign = :left, titlefont = :regular, topspinevisible = false, rightspinevisible = false)

"""
    launch_app(build!, title; size, titlesize = 34.)

Create the window of an app and display it

**Inputs**
- `build!`: Function adding the content of the app to the figure, called with the figure. The first row, over two columns, is reserved for the title.
- `title`: Title of the app and of the window
- `size`: Size of the window
- `titlesize`: Font size of the title (default: 34)

**Output**
- `screen`: Window of the app
"""
function launch_app(build!, title; size, titlesize = 34.)
    GLMakie.activate!(title = title)
    theme = theme_choice(:makie, fonts = (regular = "Lato", bold = "Lato Bold"))

    fig = with_theme(theme) do
        fig = Figure(size = size, figure_padding = 30.)
        Label(fig[1, 1:2], title, fontsize = titlesize, halign = :left, tellwidth = false, color = :gray20)
        build!(fig)

        fig
    end

    return display(fig)
end
