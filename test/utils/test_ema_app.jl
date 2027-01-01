using StructuralVibration, LinearAlgebra, Random, Statistics, Test

import StructuralVibration: DiagramPoles, PeakDiagram, SelectedPole, background_curve, diagram_limits, pole_position, damping_ratio, identify_modes, indicators_table, modal_indicators, modes_table, natural_frequency, nearest_pole, preselect_poles, scaled_psif, toggle_pole, update_selection, with_uncertainty

Random.seed!(1)

# Noisy FRFs of 3 modes
ema_app_freq = 5.:0.25:60.
ema_app_poles = modal2poles([20., 42., 47.], [0.02, 0.01, 0.015])
function ema_app_problem(; noise = 1e-3, variance = true)
    ms = [1. 0.6 -0.8; 0.9 -1. 0.5; 0.4 0.7 1.; -0.5 0.8 0.6]
    res = mode2residues(ms, ema_app_poles, 1:4, 1:2)[1]
    H = frf_reconstruction(res, ema_app_poles, ema_app_freq)
    varH = fill(noise^2*mean(abs2, H), size(H))
    H += sqrt.(varH).*randn(ComplexF64, size(H))

    return variance ? EMAProblem(H, ema_app_freq, varfrf = varH) : EMAProblem(H, ema_app_freq)
end

@testset "EMA app - Selection of the poles" begin
    prob = ema_app_problem()
    stab = stabilization(prob, 15, LSCF())
    diagram = DiagramPoles(stab, LSCF())

    # All the valid poles, and only them
    @test length(diagram.poles) == sum(p -> count(isfinite, p), stab.poles)
    @test all(p -> p.pole in stab.poles[p.order], diagram.poles)
    @test count(==(3), diagram.level) == count(==(3), StructuralVibration.stability_level(stab))

    # Each pole is found from its position, even if the click is not accurate
    scale = (10., 20.)
    target = diagram.poles[findfirst(==(3), diagram.level)]
    f, order = natural_frequency(target), target.order
    @test all(p -> nearest_pole(diagram, natural_frequency(p), p.order, scale, radius = 1e-6) in filter(q -> q.order == p.order && natural_frequency(q) ≈ natural_frequency(p), diagram.poles), diagram.poles)
    @test nearest_pole(diagram, f + 0.1, order - 0.1, scale) == target

    # Distance in pixels, compared with an exhaustive search
    for _ in 1:100
        f0, order0 = 5 + 55rand(), 15rand()
        d = [hypot(10(fn - f0), 20(p.order - order0)) for (p, fn) in zip(diagram.poles, diagram.fn)]
        p = nearest_pole(diagram, f0, order0, scale)
        @test minimum(d) ≤ 15 ? p == diagram.poles[argmin(d)] : isnothing(p)
    end
    @test isnothing(nearest_pole(diagram, 1e4, 5, scale))

    # A hidden pole cannot be selected
    unstable = findfirst(==(0), diagram.level)
    hidden = diagram.poles[unstable]
    @test nearest_pole(diagram, diagram.fn[unstable], hidden.order, scale, radius = 1e-6) == hidden
    @test nearest_pole(diagram, diagram.fn[unstable], hidden.order, scale, radius = 1e-6, visible = >(0)) != hidden

    # Add and remove
    a, b, c = SelectedPole.(ema_app_poles, [3, 5, 4])
    selection = SelectedPole[]
    @test toggle_pole(selection, b) == [b] && isempty(selection)
    @test toggle_pole(toggle_pole([b], c), a) == [a, b, c]
    @test toggle_pole([a, b, c], b) == [a, c]
    @test toggle_pole(toggle_pole([a, c], b), b) == [a, c]
    @test toggle_pole([a], SelectedPole(a.pole, 7)) == [a, SelectedPole(a.pole, 7)]
    @test isempty(toggle_pole([a], a))
end

@testset "EMA app - Automatic selection" begin
    prob = ema_app_problem()
    for alg in (LSCF(), pLSCF(), LSCE())
        stab = stabilization(prob, 15, alg)
        diagram = DiagramPoles(stab, alg)
        selection = preselect_poles(diagram)

        @test length(selection) == length(poles_selection(stab).poles) == 3
        @test all(p -> p in diagram.poles[diagram.level .== 3], selection)
        @test allunique(selection) && issorted(selection, by = natural_frequency)
        @test natural_frequency.(selection) ≈ [20., 42., 47.] rtol = 1e-3
        @test damping_ratio.(selection) ≈ [0.02, 0.01, 0.015] rtol = 0.05

        # New criteria or new maximum order: the selection is kept, even if it has been modified
        larger = DiagramPoles(stabilization(prob, 18, alg, stabcrit = [0.005, 0.02]), alg)
        kept = update_selection(selection[1:2], larger)
        @test [p.order for p in kept] == [p.order for p in selection[1:2]]
        @test [p.pole for p in kept] ≈ [p.pole for p in selection[1:2]]
        @test isempty(update_selection(SelectedPole[], larger))
    end

    # New method, for which the poles are not the same
    other = DiagramPoles(stabilization(prob, 15, pLSCF()), pLSCF())
    selection = preselect_poles(DiagramPoles(stabilization(prob, 15, LSCF()), LSCF()))
    @test update_selection(selection, other) == preselect_poles(other)

    # No stable pole
    @test isempty(preselect_poles(DiagramPoles(stabilization(prob, 1, LSCF()), LSCF())))
end

@testset "EMA app - Identification" begin
    prob = ema_app_problem()
    for alg in (LSCF(), pLSCF(), LSCE())
        # All the poles of an order: same results as the functions of the package
        order = 8
        ref = solve(prob, order, alg)
        poles, varfn, varξn = poles_variance(prob, order, alg)
        selection = SelectedPole.(poles, order)
        id = identify_modes(prob, selection, alg)
        @test id.solution.poles == ref.poles
        @test id.solution.res ≈ ref.res
        @test abs.(id.solution.ms) ≈ abs.(ref.ms)
        @test id.varfn ≈ varfn && id.varξn ≈ varξn

        # Poles from different orders
        mixed = [selection[1]; preselect_poles(DiagramPoles(stabilization(prob, 15, alg), alg))[2:3]]
        id = identify_modes(prob, mixed, alg, window_input = rect)
        for (k, p) in enumerate(mixed)
            poles, varfn, varξn = poles_variance(prob, p.order, alg, window_input = rect)
            i = argmin(abs.(poles .- p.pole))
            @test id.varfn[k] ≈ varfn[i] && id.varξn[k] ≈ varξn[i]
        end
    end

    # Without variance, and without pole
    prob = ema_app_problem(variance = false)
    selection = preselect_poles(DiagramPoles(stabilization(prob, 15, LSCF()), LSCF()))
    id = identify_modes(prob, selection, LSCF())
    @test id.solution isa EMASolution && all(isnan, id.varfn) && all(isnan, id.varξn)
    id = identify_modes(prob, SelectedPole[], LSCF())
    @test isnothing(id.solution) && isempty(id.varfn)
end

@testset "EMA app - Table and indicator" begin
    @test with_uncertainty(20.123456, NaN) == "20.123"
    @test with_uncertainty(20.123456, (0.0123/1.96)^2) == "20.123 ± 0.012"
    @test with_uncertainty(1.0004, (0.0020/1.96)^2) == "1.0004 ± 0.0020"
    @test with_uncertainty(1234.4, (25/1.96)^2) == "1234 ± 25"

    prob = ema_app_problem()
    selection = preselect_poles(DiagramPoles(stabilization(prob, 15, LSCF()), LSCF()))
    id = identify_modes(prob, selection, LSCF())
    refined = solve(prob, id.solution.poles, MLMM())

    columns = modes_table(selection, id, nothing)
    @test first.(columns) == ["Mode", "f (Hz)", "ξ (%)"]
    @test all(c -> length(c[2]) == 3, columns)
    @test all(contains("±"), columns[2][2]) && startswith(columns[2][2][1], "20.0")

    # Before and after the refinement
    columns = modes_table(selection, id, refined)
    @test length(columns) == 5 && all(contains("±"), columns[4][2])
    @test columns[4][2][2] == with_uncertainty(abs(refined.sol.poles[2])/2π, refined.varfn[2])

    # Mode rejected by MLMM
    rejected = MLMMSolution(refined.sol, refined.varfn, refined.varξn, refined.cost0, refined.cost, refined.niter, refined.converged, [1, 3])
    @test modes_table(selection, id, rejected)[4][2][2] == "rejected"

    # Results that do not correspond to the selection are not displayed
    columns = modes_table(selection[1:2], id, refined)
    @test length(columns) == 3 && !any(contains("±"), columns[2][2])

    # Long table
    @test modes_table(selection, id, nothing, max_rows = 2)[1][2] == ["1", "2", "..."]

    # Same extrema as those of the indicator, whatever the unit
    level = scaled_psif(prob.frf, 30)
    @test extrema(level) == (0., 30.) && argmax(level) == argmax(psif(prob.frf))
    @test scaled_psif(1e-6prob.frf, 30) ≈ level
    @test scaled_psif(ones(ComplexF64, 1, 1, 4), 30) == fill(15., 4)
end

@testset "EMA app - Indicators" begin
    freq = ema_app_freq
    poles = ema_app_poles

    # Exact FRFs of complex modes, excited at the points 1 to 2: the indicators are those of the exact mode shapes
    ms = [1. 0.6 -0.8; 0.9 -1. 0.5; 0.4 0.7 1.; -0.5 0.8 0.6].*cis.([0. 0.1 0.; 0. -0.2 0.3; 0. 0.3 -0.4; 0. 0. 0.2])
    res = mode2residues(ms, poles, 1:4, 1:2)[1]
    for quantity in (Displacement(), Acceleration())
        H = frf_reconstruction(res, poles, freq; quantity)
        prob = EMAProblem(H, freq; quantity)
        id = identify_modes(prob, SelectedPole.(poles, 4), LSCF(), dpi = [2, 2])
        ind = id.indicators
        @test ind.mpc ≈ mpc(ms) && ind.mcf ≈ mcf(ms) && ind.mpd ≈ mpd(ms)
        @test mpc(id.solution.ms) ≈ ones(3) && ind.mpc[3] < 0.95       # The mode shapes of the solution are real
        @test ind.mof ≈ mof([20., 42., 47.], [0.02, 0.01, 0.015])
        @test ind.mac == mac(id.solution.ms, id.solution.ms)
        @test ind.frac ≈ ones(4, 2)

        # Missing mode: the FRAC is that of the measured quantity
        id = identify_modes(prob, SelectedPole.(poles[1:2], 4), LSCF())
        sol = id.solution
        @test id.indicators.frac ≈ frac(H, frf_reconstruction(sol.res, sol.poles, freq; sol.lr, sol.ur, quantity))
        @test maximum(id.indicators.frac) < 0.999
    end

    # The mass sensitivity of real modes is negative at all the points
    prob = ema_app_problem()
    selection = SelectedPole.(poles, 4)
    id = identify_modes(prob, selection, LSCF())
    @test id.indicators.mov ≈ ones(3)
    refined = solve(prob, poles, MLMM())
    @test modal_indicators(prob, refined.sol).mov ≈ ones(3)

    # One mode, and no mode
    single = identify_modes(prob, selection[1:1], LSCF()).indicators
    @test isnan(only(single.mof)) && size(single.mac) == (1, 1)
    @test isnothing(identify_modes(prob, SelectedPole[], LSCF()).indicators)

    # Table
    columns = indicators_table(poles, id.indicators)
    @test first.(columns) == ["Mode", "f (Hz)", "MPC", "MCF", "MPD (°)", "MOV", "MOF"]
    @test columns[2][2] == ["20.00", "42.00", "47.00"] && columns[6][2] == fill("1.000", 3)
    @test indicators_table(poles[1:1], single)[7][2] == ["-"]
    @test all(c -> length(c[2]) == 3 && c[2][3] == "...", indicators_table(poles, id.indicators, max_rows = 2))
    @test all(c -> isempty(c[2]), indicators_table(ComplexF64[], nothing))
end

@testset "EMA app - Sdof methods" begin
    prob = ema_app_problem()
    (; frf, freq) = prob
    peaks = [findfirst(==(f), freq) for f in (20., 42., 47.)]
    for alg in (PeakPicking(), CircleFit(), LSFit())
        # Poles given by the method at the peaks of the average magnitude
        diagram = PeakDiagram(prob, alg, 5.)
        @test diagram.fn == [20., 42., 47.]
        @test [p.pole for p in diagram.poles] == poles_extraction(prob, alg, pks_indices = copy(peaks))
        @test background_curve(diagram, frf) ≈ vec(20log10.(mean(abs, frf, dims = (1, 2))))
        ymin, ymax = diagram_limits(diagram)
        @test ymin < minimum(diagram.magnitude) && ymax > maximum(diagram.magnitude)

        # Selection of the peaks, whose position is not that of the pole
        selection = preselect_poles(diagram)
        @test [p.order for p in selection] == peaks
        f, y = pole_position(diagram, selection[2])
        @test f == 42. && y == diagram.magnitude[peaks[2]]
        @test nearest_pole(diagram, f + 0.1, y - 0.1, (10., 20.)) == selection[2]
        @test isnothing(nearest_pole(diagram, 30., y, (10., 20.)))

        # Same result as `solve`, which computes the residues for one input
        id = identify_modes(prob, selection, alg, dpi = [2, 2])
        ref = solve(prob, alg, dpi = [2, 2], pks_indices = copy(peaks))
        @test id.solution.poles == ref.poles && id.solution.ms ≈ ref.ms
        res, ci = mode2residues(ref.ms, ref.poles, 1:4, [2])
        @test id.solution.res[:, :, 2] ≈ res[:, :, 1] && id.solution.ci ≈ ci
        _, varfn, varξn = poles_variance(prob, alg, pks_indices = copy(peaks))
        @test id.varfn == varfn && id.varξn == varξn

        # The indicators of complexity are not available for real mode shapes
        ind = id.indicators
        @test all(isnan, [ind.mpc; ind.mcf; ind.mpd; ind.mov])
        @test ind.mac == mac(ref.ms, ref.ms) && size(ind.frac) == (4, 2)
        @test indicators_table(ref.poles, ind)[3][2] == ["-", "-", "-"]

        # Subset of the peaks
        @test identify_modes(prob, selection[[1, 3]], alg, dpi = [2, 2]).solution.poles == ref.poles[[1, 3]]
        @test isnothing(identify_modes(prob, SelectedPole[], alg).solution)
    end

    # Well-separated modes: the reconstructed FRFs are close to the measured ones, even for the input that is not the driving point
    diagram = PeakDiagram(prob, CircleFit(), 5.)
    selection = preselect_poles(diagram)
    @test minimum(identify_modes(prob, selection, CircleFit(), dpi = [2, 2]).indicators.frac) > 0.95

    # The selection is kept if another Sdof method is used or if more peaks are detected, but not from a stabilization diagram
    @test [p.order for p in update_selection(selection[[1, 3]], PeakDiagram(prob, PeakPicking(), 1.))] == peaks[[1, 3]]
    @test [p.order for p in update_selection([SelectedPole(ema_app_poles[1], 5)], diagram)] == peaks

    # The driving point is wrong: its FRF has a positive imaginary part for the second mode
    @test_throws ArgumentError identify_modes(prob, selection, CircleFit(), dpi = [2, 1])
    @test_throws ErrorException PeakDiagram(prob, CircleFit(), 200.)
end
