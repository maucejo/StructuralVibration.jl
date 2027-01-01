using StructuralVibration, LinearAlgebra, Random, Statistics, Test

import StructuralVibration: DiagramPoles, SelectedPole, identify_modes, modes_table, natural_frequency, nearest_peak, oma_methods, pair_modes, preselect_peaks, preselect_poles, singular_values, ssi_memory, toggle_peak, unit_shapes

Random.seed!(1)

# Simply supported beam excited by independent white noises
function oma_app_data()
    L, b, h = 1., 0.03, 0.01
    beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
    x = 0.1:0.1:0.9
    fs = 2048
    t = (0:20fs-1)/fs
    ωn, kn = modefreq(beam, 800.)
    Φ = modeshape(beam, kn, x)
    n = length(ωn)
    F = Φ'*randn(length(x), length(t))
    y = solve(ForcedModalTimeProblem(ωn, Φ, 0.01*ones(n), F, (zeros(n), zeros(n)), t)).u

    return y, t, fs, ωn[1:4]/2π, Φ[:, 1:4]
end
oma_app_y, oma_app_t, oma_app_fs, oma_app_fn, oma_app_Φ = oma_app_data()
oma_app_problem = OMAProblem(oma_app_y, oma_app_t, oma_app_fs, oma_app_fs, frange = [1., 500.])

@testset "OMA app - Selection of the peaks" begin
    freq = 0.:1.:100.
    sv = @. 1/((freq - 30)^2 + 1) + 2/((freq - 60)^2 + 1) + 0.1/((freq - 64)^2 + 0.1)
    @test nearest_peak(sv, freq, 31., width = 3.) == 31
    @test nearest_peak(sv, freq, 62., width = 5.) == 61     # The highest one
    @test nearest_peak(sv, freq, 64., width = 1.) == 65
    @test isnothing(nearest_peak(sv, freq, 45., width = 5.))
    @test nearest_peak(1e-9sv, freq, 31., width = 3.) == 31

    # The boundaries are not peaks
    @test isnothing(nearest_peak(collect(1.:10.), 1.:10., 10., width = 5.))

    # Add and remove
    peaks = Int[]
    @test toggle_peak(peaks, sv, freq, 59., 3.) == [61] && isempty(peaks)
    @test toggle_peak([61], sv, freq, 29., 3.) == [31, 61]
    @test toggle_peak([31, 61], sv, freq, 59., 3.) == [31]
    @test toggle_peak([61, 65], sv, freq, 64., 5.) == [61]  # The closest one
    @test toggle_peak([31], sv, freq, 45., 3.) == [31]

    # Peaks associated with poles, without duplicates
    poles = SelectedPole.(modal2poles([30.2, 59.5, 60.5], [0.01, 0.01, 0.01]), 3)
    @test preselect_peaks(sv, freq, poles) == [31, 61]
    @test isempty(preselect_peaks(sv, freq, SelectedPole[]))
end

@testset "OMA app - Singular values and mode shapes" begin
    # Rank 1 matrix
    u = randn(ComplexF64, 4)
    v = randn(ComplexF64, 3)
    G = cat(u*v', 2u*v', dims = 3)
    sv = singular_values(G)
    @test size(sv) == (3, 2)
    @test sv[1, :] ≈ norm(u)*norm(v)*[1, 2]
    @test maximum(sv[2:end, :]) < 1e-12*sv[1, 1]

    # The phase and the amplitude are arbitrary
    ϕ = [0.2 -1.; 1. 0.3; -0.5 0.9]
    for θ in (0., 0.4, π/2, 2.5, π)
        @test unit_shapes(3cis(θ)*ϕ) ≈ [0.2 1.; 1. -0.3; -0.5 -0.9]
    end
end

@testset "OMA app - Pairs and table" begin
    @test pair_modes([10., 20., 30.], [20.1, 40.]) == [(1, 0), (2, 1), (3, 0), (0, 2)]
    @test pair_modes([10., 10.2], [10.1999]) == [(1, 0), (2, 1)]
    @test pair_modes([10.], [11.]) == [(1, 0), (0, 1)]
    @test pair_modes(Float64[], [1., 2.]) == [(0, 1), (0, 2)]
    @test isempty(pair_modes(Float64[], Float64[]))

    poles = modal2poles([10., 20.], [0.01, 0.02])
    selection = SelectedPole.(poles, 4)
    sol(p, ms) = OMASolution(p, complex(ms), zeros(ComplexF64, length(p), 2, 2), zeros(ComplexF64, 2, 2), zeros(ComplexF64, 2, 2))
    solution = sol(poles, [1. 1.; 1. -1.])
    fsdd = sol(modal2poles([20.1, 30.], [0.02, 0.03]), [-1. 1.; 1. 0.])

    columns, pairs = modes_table(selection, nothing, nothing)
    @test first.(columns) == ["Mode", "f (Hz)", "ξ (%)"] && columns[2][2] == ["10.00", "20.00"] && columns[3][2] == ["1.00", "2.00"]
    columns, pairs = modes_table(selection, solution, fsdd)
    @test pairs == [(1, 0), (2, 1), (0, 2)]
    @test columns[2][2] == ["10.00", "20.00", "-"]
    @test columns[4][2] == ["-", "20.10", "30.00"]
    @test columns[6][2] == ["-", "1.000", "-"]
    @test modes_table(selection, nothing, fsdd)[1][6][2] == ["-", "-", "-"]
    @test modes_table(selection, solution, fsdd, max_rows = 1)[1][1][2] == ["1", "..."]
end

@testset "OMA app - Identification" begin
    prob = oma_app_problem
    sv = singular_values(prob.fullspec)

    # Without time signals, the SSI methods are not available
    @test first.(oma_methods(prob)) == ["CovSSI", "DataSSI", "LSCF", "pLSCF"]
    prob_csd = OMAProblem(prob.fullspec, prob.freq)
    @test first.(oma_methods(prob_csd)) == ["LSCF", "pLSCF"]

    # Exact poles: the mode shapes are known. The accuracy of the poles given by each method is tested in test_oma_analytical.jl
    selection = SelectedPole.(modal2poles(oma_app_fn, fill(0.01, 4)), [5, 8, 6, 7])
    for p in (prob, prob_csd)
        id = identify_modes(p, selection, pLSCF())
        (; poles, ms, res, lr, ur) = id.solution
        @test id.selection == selection && poles == [s.pole for s in selection]
        @test minimum(diag(mac(ms, oma_app_Φ))) > 0.99
        @test all(maximum(abs, real(ms), dims = 1) .≈ 1)

        # Consistency with the functions of the package
        @test res == mode_residues(p, poles) && (lr, ur) == compute_residuals(p, res, poles)
    end

    # From the diagram to the solution
    for (p, alg) in ((prob, CovSSI()), (prob, LSCF()), (prob, pLSCF()), (prob_csd, pLSCF()))
        stab = stabilization(p, 20, alg)
        diagram = DiagramPoles(stab, alg)
        @test length(diagram.poles) == sum(x -> count(isfinite, x), stab.poles)
        selection = preselect_poles(diagram)
        @test !isempty(selection) && selection ⊆ diagram.poles[diagram.level .== 3]
        @test identify_modes(p, selection, alg).solution.poles == [s.pole for s in selection]
        alg isa CovSSI && @test natural_frequency.(selection) ≈ oma_app_fn rtol = 1e-2
    end

    # FSDD
    peaks = preselect_peaks(sv[1, :], prob.freq, SelectedPole.(modal2poles(oma_app_fn, fill(0.01, 4)), 1))
    @test length(peaks) == 4
    id = identify_modes(prob, peaks, FSDD())
    @test id.selection == peaks
    @test id.solution.poles == modes_extraction(prob, FSDD(), pks_indices = peaks)[1]
    @test abs.(id.solution.poles)/2π ≈ oma_app_fn rtol = 2e-2
    @test minimum(diag(mac(id.solution.ms, oma_app_Φ))) > 0.99
    @test isempty(id.solution.res)

    # No mode
    @test isnothing(identify_modes(prob, SelectedPole[], CovSSI()).solution)
    @test isnothing(identify_modes(prob, Int[], FSDD()).solution)

    # The memory required by DataSSI is larger than that of its main matrices
    @test ssi_memory(prob, CovSSI(), 30) == ssi_memory(prob, pLSCF(), 30) == 0
    Yp, Yf = StructuralVibration.block_hankel(oma_app_y, oma_app_y, 2*11)
    @test sizeof(Yp) + sizeof(Yf) < ssi_memory(prob, DataSSI(), 10) < 10(sizeof(Yp) + sizeof(Yf))
end
