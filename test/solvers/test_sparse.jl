using StructuralVibration, LinearAlgebra, SparseArrays, Test

@testset "Sparse matrices" begin
    # FE model of a simply supported beam
    L, b, h = 1., 0.03, 0.01
    beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
    mesh = OneDMesh(beam, 0., 10, :SS)
    K, M = apply_bc.(assembly(beam, mesh), Ref(mesh))
    C = rayleigh_damping_matrix(M, K, 1., 1e-6)
    Ks, Ms, Cs = sparse.((K, M, C))

    n = size(K, 1)
    t = range(0., step = 1e-7, length = 50)
    F = zeros(n, length(t))
    F[5, :] .= 1.
    x0 = zeros(n)
    x0[3] = 1e-3
    u0 = (x0, zeros(n))
    S = Matrix(1.0I, n, n)[[2, 5], :]
    freq = [10., 60.]
    rtol = 1e-8

    # The results must be dense, and identical to those obtained with dense matrices
    function check(sol_sparse, sol)
        for f in fieldnames(typeof(sol))
            x, x_ref = getfield(sol_sparse, f), getfield(sol, f)
            @test x isa Array
            @test x ≈ x_ref rtol = rtol
        end
    end

    @testset "Modes" begin
        ωn, Φn = eigenmode(K, M)
        ωs, Φs = eigenmode(Ks, Ms)
        @test ωs ≈ ωn
        @test abs.(Φs) ≈ abs.(Φn)
        @test Φs'*Ms*Φs ≈ I
    end

    @testset "Direct time solvers" begin
        for alg in (CentralDiff(), RK4(), Newmark(), FoxGoodwin(), HHT(), GeneralizedAlpha())
            sol = solve(DirectTimeProblem(K, M, C, F, u0, t), alg, progress = false)
            check(solve(DirectTimeProblem(Ks, Ms, Cs, F, u0, t), alg, progress = false), sol)
            check(solve(DirectTimeProblem(Ks, Ms, Cs, sparse(F), u0, t), alg, progress = false), sol)
        end

        # Free response
        sol = solve(DirectTimeProblem(K, M, C, u0, t), progress = false)
        check(solve(DirectTimeProblem(Ks, Ms, Cs, u0, t), progress = false), sol)
    end

    @testset "Direct frequency solvers" begin
        sol = solve(DirectFRFProblem(K, M, C, freq, S, S), progress = false)
        check(solve(DirectFRFProblem(Ks, Ms, Cs, freq, S, S), progress = false), sol)
        check(solve(DirectFRFProblem(Ks, Ms, Cs, freq, sparse(S), sparse(S)), progress = false), sol)

        sol = solve(DirectFreqProblem(K, M, C, F[:, 1:2], freq, S), progress = false)
        check(solve(DirectFreqProblem(Ks, Ms, Cs, F[:, 1:2], freq, S), progress = false), sol)
        check(solve(DirectFreqProblem(Ks, Ms, Cs, sparse(F[:, 1:2]), freq, sparse(S)), progress = false), sol)
    end

    @testset "State-space models" begin
        check(ss_model(Ks, Ms, Cs), ss_model(K, M, C))
        check(ss_model(Ks, Ms, Cs, 1e-5, GeneralizedAlpha()), ss_model(K, M, C, 1e-5, GeneralizedAlpha()))

        for alg in (ZOH(), FOH(), RK4(), GeneralizedAlpha())
            sol = solve(StateSpaceTimeProblem(K, M, C, F, u0, t), alg, progress = false)
            check(solve(StateSpaceTimeProblem(Ks, Ms, Cs, F, u0, t), alg, progress = false), sol)
            check(solve(StateSpaceTimeProblem(Ks, Ms, Cs, sparse(F), u0, t), alg, progress = false), sol)
        end
    end

    @testset "Modal time solvers" begin
        ξ = 0.01
        check(solve(FreeModalTimeProblem(Ks, Ms, ξ, u0, t)), solve(FreeModalTimeProblem(K, M, ξ, u0, t)))
        check(solve(HarmonicModalTimeProblem(Ks, Ms, ξ, F[:, 1], 10., u0, t)), solve(HarmonicModalTimeProblem(K, M, ξ, F[:, 1], 10., u0, t)))
        check(solve(ForcedModalTimeProblem(Ks, Ms, ξ, sparse(F), u0, t)), solve(ForcedModalTimeProblem(K, M, ξ, F, u0, t)))
        check(impulse_response(Ks, Ms, ξ, t), impulse_response(K, M, ξ, t))
    end
end
