using StructuralVibration, LinearAlgebra, Random, Test
const SV = StructuralVibration

# Three modes, the first two being close to each other but having different mode shapes
sel_freq = 10.:0.125:200.
sel_fn = [50., 51., 120.]
sel_ξ = 0.01
sel_ms = [1. 1. 0.5; 1. -1. 0.8; 0.5 -0.6 1.; 0.9 0.7 -1.]
sel_H = solve(ModalFRFProblem(2π*sel_fn, sel_ξ, sel_freq, sel_ms, sel_ms[1:2, :])).u

sel_noisy(H, level) = H .+ level*norm(H)/√(2length(H)).*complex.(randn(size(H)), randn(size(H)))

# Direct computation of the reduced normal matrix of the pLSCF method, without using its structure
function direct_normal_matrix(H, freq, order)
    no, ni, nf = size(H)
    Δt = 1/2(freq[end] - freq[1])
    X = [cispi(-2(f - freq[1])*m*Δt) for f in freq, m in 0:order]

    return sum(1:no) do i
        Y = reduce(vcat, [-kron(transpose(X[f, :]), transpose(H[i, :, f])) for f in 1:nf])
        S = real(X'Y)
        real(Y'Y) - S'*(real(X'X)\S)
    end
end

@testset "LSCF and pLSCF - Normal equations" begin
    Random.seed!(1)
    H = sel_noisy(sel_H, 0.05)

    for Hl in (H, reshape(H, :, 1, size(H, 3))) # pLSCF and LSCF layouts
        ni = size(Hl, 2)
        T, V = SV.normal_equations(Hl, sel_freq, 12)

        # The matrices of the lower orders are included in those of the maximum order
        for order in (3, 12)
            n = ni*(order + 1)
            M = T[1:n, 1:n] - sum(V[:, 1:n, l]'V[:, 1:n, l] for l in 1:order+1)
            ref = direct_normal_matrix(Hl, sel_freq, order)
            @test norm(M - ref) < 1e-10*norm(ref)
        end
    end

    # The number of unknowns must be consistent with the number of frequency lines
    @test_throws ArgumentError SV.normal_equations(H[:, :, 1:5], sel_freq[1:5], 40)

    # Same poles whether the orders are computed together or separately
    prob = EMAProblem(H, sel_freq)
    for alg in (LSCF(), pLSCF())
        stab = stabilization(prob, 15, alg)
        for order in (4, 9, 15)
            p = filter(!isnan, stab.poles[order])
            @test p ≈ poles_extraction(prob, order, alg) rtol = 1e-8
        end
    end
end

@testset "Stabilization - MAC" begin
    prob = EMAProblem(sel_H, sel_freq)
    stab = stabilization(prob, 12, pLSCF())

    # Mode shapes at the highest order, for the measurement points
    valid = findall(!isnan, stab.poles[end])
    physical = [i for i in valid if minimum(abs.(stab.modefn[i, end] .- sel_fn)) < 1e-3]
    @test length(physical) == 3
    @test all(diag(mac(stab.modeshapes[end][:, physical], sel_ms)) .> 0.999)
    @test all(stab.mode_stabms[physical, end])

    # Roving hammer test: the mode shapes are those of the excitation points
    stab_h = stabilization(EMAProblem(permutedims(sel_H, (2, 1, 3)), sel_freq), 12, pLSCF())
    @test size(stab_h.modeshapes[end], 1) == 4
    @test stab_h.mode_stabms == stab.mode_stabms

    # Same natural frequencies, but different mode shapes
    @test SV.check_mac([50.], [50.], [1. 1.;]', [1. -1.;]', 0.95) == [false]
    @test SV.check_mac([50., NaN], [50., NaN], [1. NaN; 1. NaN], [2. NaN; 2. NaN], 0.95) == [true, false]

    # A single FRF gives no information on the mode shapes
    stab1 = stabilization(EMAProblem(sel_H[1:1, 1:1, :], sel_freq), 12, LSCF())
    @test all(stab1.mode_stabms[.!isnan.(stab1.modefn)])

    # Categories displayed in the stabilization diagram
    flags = [Bool[f d m] for f in 0:1, d in 0:1, m in 0:1]
    levels = map(flags) do (f, d, m)
        s = StabilizationAnalysis(prob, [[1. + 1im]], [50.;;], trues(1, 1) .& f, trues(1, 1) .& d, trues(1, 1) .& m, [ones(ComplexF64, 1, 1)])
        only(SV.stability_level(s))
    end
    @test levels == [f ? (d ? (m ? 3 : 2) : 1) : 0 for (f, d, m) in flags]

    @test_throws ArgumentError stabilization(prob, 12, LSCF(), min_mac = 2)
end

@testset "Automatic selection of the poles" begin
    Random.seed!(2)

    for alg in (LSCF(), pLSCF()), level in (0., 0.01)
        # Close modes are difficult to separate with LSCF, because of its common denominator
        stab = stabilization(EMAProblem(sel_noisy(sel_H, level), sel_freq), 40, alg)
        sel = poles_selection(stab)
        @test length(sel.poles) == 3
        f, ξ = poles2modal(sel.poles)
        @test f ≈ sel_fn rtol = 2e-3
        @test maximum(abs, ξ/sel_ξ .- 1) < 0.15
        @test all(12 .≤ sel.noccur .≤ 40)
        @test length(sel.stdfn) == length(sel.stdξn) == 3
    end

    stab = stabilization(EMAProblem(sel_noisy(sel_H, 0.01), sel_freq), 40, pLSCF())
    @test isempty(poles_selection(stab, min_ratio = 1.).poles)
    @test_throws ArgumentError poles_selection(stab, tol_fn = 0.)
    @test_throws ArgumentError poles_selection(stab, min_mac = 1.1)
    @test_throws ArgumentError poles_selection(stab, min_ratio = 0.)
end

@testset "Automatic selection - Clustering" begin
    v1, v2 = [1., 1.], [1., -1.]
    clusters(fn, orders, ms) = Set(Set.(SV.cluster_poles(fn, orders, ms, 3, 0.01, 0.95)))

    # Same frequencies, but different mode shapes
    @test clusters([50., 50., 50.1, 50.1], [1, 1, 2, 2], [v1, v2, v1, v2]) == Set([Set([1, 3]), Set([2, 4])])

    # Same mode shapes, but different frequencies
    @test clusters([50., 50.1, 52., 52.1], [1, 2, 1, 2], fill(v1, 4)) == Set([Set([1, 2]), Set([3, 4])])

    # Two poles of the same order cannot be in the same cluster: the closest one is retained
    @test clusters([50., 50.01, 50.3], [1, 2, 1], fill(v1, 3)) == Set([Set([1, 2]), Set([3])])
end
