using StructuralVibration, Test

@testset "Mode matching" begin
    # Orthogonal mode shapes
    Φ = [sin(m*π*i/20) for i in 1:19, m in 1:5]
    fn = [10., 40., 90., 160., 250.]

    # Modes 4, 2, 1 and 5 with an arbitrary scaling, mode 3 being missing, and a spurious mode
    perm = [4, 2, 1, 5]
    Ψ = [Φ[:, perm].*transpose([2cis(0.3), -1, 0.5cis(1.2), 3]) Φ[:, 1] + Φ[:, 3] + Φ[:, 5]]
    fe = [1.05fn[perm]; 100.]

    for m in (mode_matching(Ψ, Φ), mode_matching(Ψ, Φ, fe, fn))
        @test m.idx_ref == [1, 2, 4, 5]
        @test m.idx_exp == [3, 2, 1, 4]
        @test m.mac ≈ ones(4)
        @test m.unmatched_ref == [3]
        @test m.unmatched_exp == [5]
    end
    @test all(isnan, mode_matching(Ψ, Φ).dfn)
    @test mode_matching(Ψ, Φ, fe, fn).dfn ≈ fill(0.05, 4)

    # The natural frequencies are too different
    @test isempty(mode_matching(Ψ, Φ, fe, fn, tol_fn = 0.04).idx_ref)

    # Two modes having the same mode shape at the measurement points are distinguished by their natural frequencies
    Φs = [1. 1.; 1. 1.]
    m = mode_matching(Φs, Φs, [40.5, 10.2], [10., 40.])
    @test m.idx_exp == [2, 1]

    # Each mode is matched once, with the closest one
    m = mode_matching([Φ[:, 1] + 0.3Φ[:, 2] Φ[:, 1]], Φ)
    @test m.idx_exp == [2]
    @test m.unmatched_exp == [1]

    # Single mode shape given as a vector, and invalid mode
    @test mode_matching(Φ[:, 2], Φ).idx_ref == [2]
    @test mode_matching(fill(NaN, 19), Φ).unmatched_exp == [1]

    @test_throws DimensionMismatch mode_matching(Ψ, Φ, fe[1:2], fn)
    @test_throws ArgumentError mode_matching(Ψ, Φ, min_mac = 1.5)
    @test_throws ArgumentError mode_matching(Ψ, Φ, fe, fn, tol_fn = 0.)
end
