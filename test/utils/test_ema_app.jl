using StructuralVibration, LinearAlgebra, Random, Statistics, Test

import StructuralVibration: DiagramPoles, SelectedPole, damping_ratio, identify_modes, modes_table, natural_frequency, nearest_pole, preselect_poles, scaled_psif, toggle_pole, update_selection, with_uncertainty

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
