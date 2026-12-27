using StructuralVibration, LinearAlgebra, Test

@testset "c2d - Rigid-body modes" begin
    h = 1e-2

    # Free mass - Exact discretization of a double integrator
    m = 2.
    css = ss_model(zeros(1, 1), [m;;], zeros(1, 1))

    dss = c2d(css, h, ZOH())
    @test dss.Ad ≈ [1. h; 0. 1.]
    @test dss.Bd ≈ [h^2/2; h;;]/m

    dss = c2d(css, h, FOH())
    @test dss.Ad ≈ [1. h; 0. 1.]
    @test dss.Bd ≈ [h^2/3; h/2;;]/m
    @test dss.Bdp ≈ [h^2/6; h/2;;]/m

    # Two free masses connected by a spring, with a constant force applied to the first one.
    # Exact solution: motion of the center of mass + relative motion
    # The masses are chosen so that Ac is singular only up to round-off errors
    m1, m2, k, F0 = 1.3, 0.7, 1e4/3, 10.
    M = [m1 0.; 0. m2]
    K = [k -k; -k k]
    t = 0.:h:2.
    F = [fill(F0, 1, length(t)); zeros(1, length(t))]

    mt = m1 + m2
    μ = m1*m2/mt
    xg = @. F0*t^2/2mt
    r = @. F0*μ/(m1*k)*(1. - cos(√(k/μ)*t))
    x_exact = [(xg + m2*r/mt)'; (xg - m1*r/mt)']

    # The force is constant, so that both methods are exact
    prob = StateSpaceTimeProblem(ss_model(K, M, zeros(2, 2)), F, zeros(4), t)
    for alg in (ZOH(), FOH())
        @test solve(prob, alg, progress = false).u ≈ x_exact rtol = 1e-8
    end
end

@testset "c2d - Invertible system matrix" begin
    # Closed-form expressions, valid when Ac is invertible
    M = [2. 0.; 0. 1.]
    K = [3000. -1000.; -1000. 1000.]
    C = 0.01M + 1e-4K
    h = 1e-2
    css = ss_model(K, M, C)
    (; Ac, Bc) = css

    Ad = exp(Ac*h)
    B = (Ad - I)*(Ac\Bc)
    Bg = (Ad - Ac*h - I)*(Ac^2\Bc)/h

    dss = c2d(css, h)
    @test dss.Ad ≈ Ad rtol = 1e-10
    @test dss.Bd ≈ B rtol = 1e-10
    @test iszero(dss.Bdp)

    dss = c2d(css, h, FOH())
    @test dss.Ad ≈ Ad rtol = 1e-10
    @test dss.Bd ≈ B - Bg rtol = 1e-10
    @test dss.Bdp ≈ Bg rtol = 1e-10
end
