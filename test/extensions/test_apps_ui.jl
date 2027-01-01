# Components of the interactive apps. To be run by hand, since GLMakie requires a display:
#
# julia --project=docs test/extensions/test_apps_ui.jl
using StructuralVibration, GLMakie, Random, Test

const Apps = Base.get_extension(StructuralVibration, :SVAppsExt)

# The windows are not shown
GLMakie.activate!(visible = false)

# Wait until the condition is true, for 10 s at most
wait_for(condition) = timedwait(condition, 10., pollint = 0.01) == :ok

@testset "Apps - Components" begin
    fig = Figure()
    panel = Apps.control_panel(fig[1, 1], padding = (10., 10., 5., 5.))

    choice = Apps.add_menu!(panel[1, 1], panel[2, 1], "Method", [("A", 1), ("B", 2)], default = "B")
    @test choice[] == 2
    @test Apps.add_menu!(panel[1, 2], panel[2, 2], "Method", [("A", 1), ("B", 2)])[] == 1

    frozen = Apps.add_checkbox!(panel[3, 1], "Freeze")
    @test !frozen[]

    clicks = Ref(0)
    button = Apps.add_button!(() -> clicks[] += 1, panel[3, 2], "Button")
    notify(button.clicks)
    @test clicks[] == 1

    # Automatic scaling, unless it is frozen
    ax = Axis(fig[1, 2])
    x = Observable([0., 10.])
    Apps.autoscale!(ax, x, frozen)
    limits() = (r = ax.finallimits[]; (r.origin[2], r.origin[2] + r.widths[2]))
    @test all(limits() .≈ (-0.5, 10.5))
    frozen[] = true
    x[] = [0., 20.]
    @test all(limits() .≈ (-0.5, 10.5))
    frozen[] = false
    @test all(limits() .≈ (-1., 21.))
end

@testset "Apps - Run button" begin
    fig = Figure()
    a, b = Observable(1.), Observable(2.)
    ncalls = Threads.Atomic{Int}(0)
    gate = Base.Event()
    function compute(a, b)
        Threads.atomic_add!(ncalls, 1)
        a == 10. && wait(gate)
        a < 0 && throw(ArgumentError("negative"))
        return a + b
    end

    result, status, run! = Apps.add_run_button!(compute, fig[1, 1], "Compute", a, b)
    button = only(filter(c -> c isa Button, fig.content))
    click() = notify(button.clicks)
    @test result[] == 3. && status[] == :ready

    # The parameters are modified: no computation before the click
    a[] = 5.
    @test result[] == 3. && status[] == :outdated && ncalls[] == 1
    a[] = 1.
    @test status[] == :ready
    a[] = 5.
    click()
    @test status[] == :running
    @test wait_for(() -> status[] == :ready)
    @test result[] == 7. && ncalls[] == 2

    # Clicks and modifications during a computation
    a[] = 10.
    click()
    @test wait_for(() -> ncalls[] == 3)
    click()
    b[] = 3.
    @test status[] == :running
    notify(gate)
    @test wait_for(() -> status[] == :outdated)
    @test result[] == 12. && ncalls[] == 3

    # Failure: the previous result is kept
    a[] = -1.
    @test_logs (:error,) begin
        click()
        @test wait_for(() -> status[] == :failed)
    end
    @test result[] == 12.
    a[] = 2.
    click()
    @test wait_for(() -> status[] == :ready)
    @test result[] == 5.

    # Launch without the button
    b[] = 4.
    run!()
    @test wait_for(() -> status[] == :ready)
    @test result[] == 6.

    # Parameters whose type changes
    alg = Observable{Any}(NoFilter())
    result, status, run! = Apps.add_run_button!(a -> string(typeof(a)), fig[2, 1], "Compute", alg)
    alg[] = ButterworthFilter(10.)
    run!()
    @test wait_for(() -> status[] == :ready)
    @test occursin("Butterworth", result[])
end

@testset "Apps - Measurement" begin
    measurement_app()
    blocks = current_figure().content
    labels() = [b.text[] for b in blocks if b isa Label && b.text[] isa String]
    ready() = "Up to date" in labels()
    button(name) = only(filter(b -> b isa Button && b.label[] == name, blocks))
    menus = filter(b -> b isa Menu, blocks)
    selected(value) = any(m -> m.selection[] == value, menus)
    @test ready()

    # Scenarios
    for (name, setup, comment) in StructuralVibration.measurement_scenarios()
        notify(button(name).clicks)
        @test wait_for(ready)
        @test comment in labels()
        @test all(selected, (setup.excitation, setup.filter, setup.range, setup.nbits, setup.bs, setup.window))
        @test any(startswith("Overload"), labels()) == (name == "Overload")
    end

    # Each option of the menus
    for menu in menus, i in eachindex(menu.options[])
        menu.i_selected[] = i
        notify(button("Measure").clicks)
        @test wait_for(ready)
    end
    GLMakie.closeall()

    # Other sampling rate
    @test measurement_app(1000) isa GLMakie.Screen
    GLMakie.closeall()
end

@testset "Apps - EMA" begin
    Random.seed!(1)
    freq = 5.:0.25:60.
    poles = modal2poles([20., 42., 47.], [0.02, 0.01, 0.015])
    res = mode2residues([1. 0.6 -0.8; 0.9 -1. 0.5; 0.4 0.7 1.; -0.5 0.8 0.6], poles, 1:4, 1:2)[1]
    H = frf_reconstruction(res, poles, freq, quantity = Acceleration())
    varH = fill(1e-6*sum(abs2, H)/length(H), size(H))
    H += sqrt.(varH).*randn(ComplexF64, size(H))

    app = ema_app(EMAProblem(H, freq, quantity = Acceleration(), varfrf = varH), max_order = 15, dpi = [2, 2])
    fig = current_figure()
    button(name) = only(filter(b -> b isa Button && b.label[] == name, fig.content))
    has_text(text) = any(l -> l isa Label && l.text[] isa String && contains(l.text[], text), fig.content)
    menus = filter(b -> b isa Menu, fig.content)
    diagram = first(filter(b -> b isa Axis, fig.content))

    # Click on the diagram, at a few pixels from a pole
    function click(f, order)
        sleep(0.5)      # Two close clicks are a double click
        position = Makie.project(diagram.scene, Point2f(f, order)) .+ minimum(diagram.scene.viewport[]) .+ 3
        e = events(fig)
        e.mouseposition[] = Tuple(position)
        e.mousebutton[] = Makie.MouseButtonEvent(Mouse.left, Mouse.press)
        e.mousebutton[] = Makie.MouseButtonEvent(Mouse.left, Mouse.release)
    end

    # Automatic selection and identification when the app is launched
    fn(p) = abs.(p)/2π
    @test fn(app.poles[]) ≈ [20., 42., 47.] rtol = 1e-3
    @test app.solution[].poles == app.poles[] && isnothing(app.refined[])
    @test has_text("±") && !has_text("f MLMM")

    # Refinement
    notify(button("Refine (MLMM)").clicks)
    @test wait_for(() -> !isnothing(app.refined[]))
    @test app.refined[].converged && has_text("f MLMM")
    @test fn(app.refined[].sol.poles) ≈ [20., 42., 47.] rtol = 1e-3

    # Indicators of the modes, instead of their parameters
    @test app.indicators[] isa ModalIndicators && app.refined_indicators[] isa ModalIndicators
    @test !has_text("MPC") && length(app.refined_indicators[].mpc) == 3
    notify(button("Indicators").clicks)
    @test has_text("MPC") && has_text("MOV") && !has_text("f MLMM")
    notify(button("Parameters").clicks)
    @test !has_text("MPC") && has_text("f MLMM")
    frf_axis = filter(b -> b isa Axis, fig.content)[2]
    @test startswith(frf_axis.title[], "FRAC") && contains(frf_axis.title[], "refined")

    # Displayed mode shape, before and after the refinement
    shape = filter(b -> b isa Axis, fig.content)[end]
    notify(button("Next").clicks)
    @test startswith(shape.title[], "Mode 2 ")
    amplitudes = [[p[2] for p in s[1][]] for s in shape.scene.plots if s isa Scatter]
    for (ϕ, sol) in zip(amplitudes, (app.solution[], app.refined[].sol))
        @test abs.(ϕ) ≈ abs.(sol.ms[:, 2])/maximum(abs, sol.ms[:, 2])
    end
    @test amplitudes[1] ≈ amplitudes[2] rtol = 0.05

    # Position in the diagram of the second selected pole
    marks = only(filter(p -> p isa Scatter && p.label[] == "Selected", diagram.scene.plots))
    target = marks[1][][2]
    initial = app.poles[]
    click(target...)
    @test app.poles[] == initial[[1, 3]]
    @test isnothing(app.solution[]) && isnothing(app.refined[])
    @test isnothing(app.indicators[]) && isnothing(app.refined_indicators[]) && isempty(strip(frf_axis.title[])) && shape.title[] == "No mode"

    # No refinement of a model that does not correspond to the selection
    @test_logs (:error,) match_mode = :any begin
        notify(button("Refine (MLMM)").clicks)
        @test wait_for(() -> has_text("Failed"))
    end

    # Click far from the poles, then on the removed pole
    click(30., 1.)
    @test app.poles[] == initial[[1, 3]]
    notify(button("Identify modes").clicks)
    @test wait_for(() -> !isnothing(app.solution[]))
    @test app.solution[].poles == initial[[1, 3]]
    click(target...)
    @test app.poles[] == initial && isnothing(app.solution[])

    notify(button("Clear").clicks)
    @test isempty(app.poles[])
    notify(button("Identify modes").clicks)
    @test wait_for(() -> !has_text("Computing"))
    @test isnothing(app.solution[])
    notify(button("Select automatically").clicks)
    @test app.poles[] == initial

    # Other methods, outputs and inputs
    for (i, alg) in enumerate((LSCF(), pLSCF(), LSCE()))
        menus[1].i_selected[] = i
        notify(button("Compute diagram").clicks)
        @test wait_for(() -> !has_text("Computing"))
        notify(button("Identify modes").clicks)
        @test wait_for(() -> !isnothing(app.solution[]))
        ref = poles_selection(stabilization(EMAProblem(H, freq, quantity = Acceleration()), 15, alg)).poles
        @test fn(app.solution[].poles) ≈ fn(ref) rtol = 1e-3
    end

    # Sdof methods: the peaks of the average magnitude are selected instead of the poles of a stabilization diagram
    legend_labels() = [e.label[] for l in fig.content if l isa Legend for (_, entries) in l.entrygroups[] for e in entries]
    @test "Not stable" in legend_labels() && diagram.ylabel[] == "Model order"
    for (i, alg) in enumerate((PeakPicking(), CircleFit(), LSFit()))
        menus[1].i_selected[] = i + 3
        notify(button("Compute diagram").clicks)
        @test wait_for(() -> !has_text("Computing"))
        @test "Peaks" in legend_labels() && !("Not stable" in legend_labels()) && diagram.ylabel[] == "Admittance (dB)"
        notify(button("Identify modes").clicks)
        @test wait_for(() -> !isnothing(app.solution[]))
        @test app.solution[].poles ≈ poles_extraction(EMAProblem(H, freq, quantity = Acceleration()), alg, min_prom = 5.)
        peak = marks[1][][2]
        poles = app.poles[]
        click(peak...)
        @test app.poles[] == poles[[1, 3]] && isnothing(app.solution[])
        click(peak...)
        @test app.poles[] == poles && !isnothing(app.solution[])
    end
    notify(button("Refine (MLMM)").clicks)
    @test wait_for(() -> !isnothing(app.refined[]))
    @test fn(app.refined[].sol.poles) ≈ [20., 42., 47.] rtol = 1e-3
    @test Makie.colorbuffer(app.screen) isa AbstractMatrix

    # Back to a stabilization diagram
    menus[1].i_selected[] = 1
    notify(button("Compute diagram").clicks)
    @test wait_for(() -> !has_text("Computing"))
    @test "Not stable" in legend_labels()
    @test fn(app.poles[]) ≈ [20., 42., 47.] rtol = 1e-3
    notify(button("Identify modes").clicks)
    @test wait_for(() -> !isnothing(app.solution[]))

    for menu in menus[2:3], i in eachindex(menu.options[])
        menu.i_selected[] = i
    end
    @test Makie.colorbuffer(app.screen) isa AbstractMatrix

    # The results remain available after the window has been closed
    GLMakie.closeall()
    @test length(app.solution[].poles) == 3
    @test contains(sprint(show, app), "3 selected poles")

    # Minimal problem: one FRF, without variance
    app = ema_app(EMAProblem(H[1:1, 1:1, :], freq), max_order = 10)
    @test app.solution[] isa Union{EMASolution, Nothing}
    @test Makie.colorbuffer(app.screen) isa AbstractMatrix
    GLMakie.closeall()

    # No stable pole when the app is launched
    app = ema_app(EMAProblem(H, freq), max_order = 2)
    @test isempty(app.poles[]) && isnothing(app.solution[])
    @test Makie.colorbuffer(app.screen) isa AbstractMatrix
    GLMakie.closeall()
    @test_throws ArgumentError ema_app(EMAProblem(H, freq), dpi = [5, 1])
    @test_throws ArgumentError ema_app(EMAProblem(H, freq), min_prom = -1.)

    # Geometry of the structure, for roving accelerometer and roving hammer tests
    for frf in (H, permutedims(H, (2, 1, 3)))
        app = ema_app(EMAProblem(frf, freq), max_order = 15, dpi = [2, 2], nodes = [0. 0.; 1. 0.; 1. 1.; 0. 1.], elts = [1:4])
        @test count(b -> b isa Axis3, current_figure().content) == 1 && length(app.solution[].poles) == 3
        @test Makie.colorbuffer(app.screen) isa AbstractMatrix
        GLMakie.closeall()
    end
    @test_throws DimensionMismatch ema_app(EMAProblem(H, freq), nodes = 1:3)
end

@testset "Apps - OMA" begin
    # Simply supported beam excited by independent white noises
    Random.seed!(1)
    L, b, h = 1., 0.03, 0.01
    beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
    x = 0.1:0.1:0.9
    fs = 2048
    t = (0:20fs-1)/fs
    ωn, kn = modefreq(beam, 800.)
    Φ = modeshape(beam, kn, x)
    n = length(ωn)
    y = solve(ForcedModalTimeProblem(ωn, Φ, 0.01*ones(n), Φ'*randn(length(x), length(t)), (zeros(n), zeros(n)), t)).u
    prob = OMAProblem(y, t, fs, fs, frange = [1., 500.])

    app = oma_app(prob, max_order = 10)
    fig = current_figure()
    button(name) = only(filter(b -> b isa Button && b.label[] == name, fig.content))
    has_text(text) = any(l -> l isa Label && l.text[] isa String && contains(l.text[], text), fig.content)
    menus = filter(b -> b isa Menu, fig.content)
    diagram, singular_values, _, _, shape = filter(b -> b isa Axis, fig.content)

    function click(ax, x, y)
        sleep(0.5)      # Two close clicks are a double click
        position = Makie.project(ax.scene, Point2f(x, y)) .+ minimum(ax.scene.viewport[]) .+ 3
        e = events(fig)
        e.mouseposition[] = Tuple(position)
        e.mousebutton[] = Makie.MouseButtonEvent(Mouse.left, Mouse.press)
        e.mousebutton[] = Makie.MouseButtonEvent(Mouse.left, Mouse.release)
    end
    selected(ax, label) = only(filter(p -> p isa Scatter && p.label[] == label, ax.scene.plots))[1][]

    # Automatic selection and identification when the app is launched
    nm = length(app.poles[])
    @test nm ≥ 2
    @test app.solution[].poles == app.poles[] && length(app.fsdd[].poles) == length(app.peaks[]) == nm
    @test has_text("FSDD") && contains(shape.title[], "not mass-normalized")

    # Indicators, which remain displayed when the selection changes
    @test length(app.indicators[].mpc) == length(app.fsdd_indicators[].mpc) == nm
    notify(button("Indicators").clicks)
    @test has_text("MPC FSDD") && !has_text("f FSDD")

    # Poles and peaks are selected independently
    initial, initial_peaks = app.poles[], app.peaks[]
    target = selected(diagram, "Selected")[1]
    click(diagram, target...)
    @test app.poles[] == initial[2:end] && isnothing(app.solution[])
    @test app.peaks[] == initial_peaks && !isnothing(app.fsdd[])
    @test isnothing(app.indicators[]) && !isnothing(app.fsdd_indicators[])
    click(diagram, target...)
    @test app.poles[] == initial

    target = selected(singular_values, "Selected peaks")[2]
    click(singular_values, target...)
    @test app.peaks[] == initial_peaks[[1; 3:nm]] && isnothing(app.fsdd[])
    click(singular_values, target...)
    @test app.peaks[] == initial_peaks
    notify(button("Identify with FSDD").clicks)
    @test wait_for(() -> !isnothing(app.fsdd[]))

    # Displayed mode shape
    for (name, mode) in (("Previous", 1), ("Next", 2), ("Previous", 1))
        notify(button(name).clicks)
        @test startswith(shape.title[], "Mode $mode ")
    end
    foreach(_ -> notify(button("Next").clicks), 1:20)
    @test startswith(shape.title[], "Mode $nm ")

    notify(button("Clear").clicks)
    @test isempty(app.poles[]) && isempty(app.peaks[]) && shape.title[] == "No mode"
    notify(button("Identify modes").clicks)
    notify(button("Identify with FSDD").clicks)
    @test wait_for(() -> !has_text("Computing"))
    @test isnothing(app.solution[]) && isnothing(app.fsdd[])

    # Other methods, outputs and references. DataSSI is tested below.
    for i in (1, 3, 4)
        menus[1].i_selected[] = i
        notify(button("Compute diagram").clicks)
        @test wait_for(() -> !has_text("Computing"))
        notify(button("Select automatically").clicks)
        notify(button("Identify modes").clicks)
        @test wait_for(() -> !has_text("Computing"))
        @test !has_text("Failed")
    end
    for menu in menus[2:3], i in eachindex(menu.options[])
        menu.i_selected[] = i
    end
    @test Makie.colorbuffer(app.screen) isa AbstractMatrix

    GLMakie.closeall()
    @test app.solution[] isa Union{OMASolution, Nothing}
    @test contains(sprint(show, app), "selected poles")

    # DataSSI on a short record
    short = 1:2fs
    app = oma_app(OMAProblem(y[1:3, short], t[short], fs, fs, frange = [1., 500.]), max_order = 4)
    fig = current_figure()
    first(filter(b -> b isa Menu, fig.content)).i_selected[] = 2
    notify(button("Compute diagram").clicks)
    @test wait_for(() -> !has_text("Computing"))
    @test !has_text("Failed")
    GLMakie.closeall()

    # No stable pole when the app is launched
    app = oma_app(OMAProblem(prob.fullspec, prob.freq), max_order = 2)
    @test isempty(app.poles[]) && isempty(app.peaks[]) && isnothing(app.solution[]) && isnothing(app.fsdd[])
    @test Makie.colorbuffer(app.screen) isa AbstractMatrix
    GLMakie.closeall()

    # Geometry of the structure: abscissas, points in a plane, with or without elements, and directions in space
    grid = [repeat(0.:2., 3) repeat(0.:2., inner = 3)]
    quads = [[1, 2, 5, 4], [2, 3, 6, 5], [4, 5, 8, 7], [5, 6, 9, 8]]
    for kwargs in ((; nodes = x), (; nodes = grid), (; nodes = grid, elts = quads), (; nodes = [grid ones(9)], directions = repeat([1. 0. 1.], 9)))
        app = oma_app(prob; max_order = 6, kwargs...)
        fig = current_figure()
        @test count(b -> b isa Axis3, fig.content) == (kwargs.nodes isa AbstractMatrix)
        notify(button("Next").clicks)
        notify(button("Clear").clicks)
        @test Makie.colorbuffer(app.screen) isa AbstractMatrix
        GLMakie.closeall()
    end
    @test_throws DimensionMismatch oma_app(prob, nodes = 1:3)

    # Spectral densities without time signals, with one reference
    app = oma_app(OMAProblem(prob.fullspec[:, 1:1, :], prob.freq))
    fig = current_figure()
    @test first.(first(filter(b -> b isa Menu, fig.content)).options[]) == ["LSCF", "pLSCF"]
    @test Makie.colorbuffer(app.screen) isa AbstractMatrix
    GLMakie.closeall()
end

@testset "Apps - Launch" begin
    for app in (free_response_1dof, forced_response_1dof, free_response_2dof, forced_response_2dof, newmark_2dof)
        screen = app()
        @test screen isa GLMakie.Screen

        # All the menus and sliders
        for block in current_figure().content
            block isa Menu && foreach(i -> block.i_selected[] = i, eachindex(block.options[]))
            block isa Slider && foreach(i -> set_close_to!(block, block.range[][i]), (1, length(block.range[])))
        end
        @test Makie.colorbuffer(screen) isa AbstractMatrix
        GLMakie.closeall()
    end
end
