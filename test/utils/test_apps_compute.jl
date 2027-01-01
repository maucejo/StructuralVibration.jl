using StructuralVibration, LinearAlgebra, Test
import StructuralVibration as SV

# Computations of the interactive apps, tested without GLMakie
@testset "Apps - 1-DOF system" begin
    m, f0, ξ = 2., 5., 0.03
    ω0 = 2π*f0
    Ω = ω0*sqrt(1 - ξ^2)
    t = 0.:1e-3:2.

    x0, v0 = 0.5, -3.
    x = @. exp(-ξ*ω0*t)*(x0*cos(Ω*t) + (v0 + ξ*ω0*x0)/Ω*sin(Ω*t))
    @test SV.free_displacement_1dof(m, f0, ξ, x0, v0, t) ≈ x rtol = 1e-8

    # Transfer function and transmissibility, then steady-state response after the decay of the transient response
    f = 4.
    ω = 2π*f
    k, c = m*ω0^2, 2ξ*ω0*m
    H = 1/(k - m*ω^2 + im*ω*c)
    ts = 20.:1e-3:21.
    for (type_exc, ref) in ((ExternalForce(), H), (BaseMotion(), (k + im*ω*c)*H))
        @test SV.transfer_1dof(m, f0, ξ, [f], type_exc)[1] ≈ ref
        @test SV.forced_displacement_1dof(m, f0, ξ, 3., f, x0, v0, 0.:1e-3:21., type_exc)[20001:end] ≈ 3real.(ref*cis.(ω*ts)) rtol = 1e-6
    end
end

@testset "Apps - 2-DOF system" begin
    m1, m2, f1, f2, ξ = 1., 2., 5., 8., 0.02
    K = SV.chain_stiffness(m1, m2, f1, f2)
    M = SV.chain_mass(m1, m2)

    # If the mass 2 is clamped or if the mass 1 is clamped, the uncoupled frequency of the spring 2 is recovered
    @test sqrt(K[2, 2]/m2)/2π ≈ f2
    @test sqrt((K[1, 1] + K[1, 2])/m1)/2π ≈ f1

    # Characteristic equation of the coupled system
    fn = SV.coupled_frequencies(m1, m2, f1, f2)
    @test all(abs(det(K - (2π*fi)^2*M)) < 1e-9*det(K) for fi in fn)

    # Free response: matrix exponential. The damping matrix gives the damping ratio ξ to both modes
    S = sqrt(inv(M))
    C = 2ξ*(S\sqrt(Symmetric(S*K*S))/S)
    A = [zeros(2, 2) I(2); -M\K -M\C]
    x0, v0 = [0.1, -0.5], [2., 1.]
    t = 0.:0.01:1.
    x = reduce(hcat, [(exp(A*ti)*[x0; v0])[1:2] for ti in t])
    @test SV.free_displacement_2dof(m1, m2, f1, f2, ξ, x0, v0, t) ≈ x rtol = 1e-8

    # Transfer functions: inverse of the dynamic stiffness
    freq = [0., 3., 10.]
    H = SV.transfer_2dof(m1, m2, f1, f2, ξ, freq)
    for (i, fi) in enumerate(freq)
        ω = 2π*fi
        @test H[:, :, i] ≈ inv(K - ω^2*M + im*ω*C)
    end

    # Steady-state response, after the decay of the transient response (amplitude divided by 1e9)
    F = SV.force_vector(50., 1)
    @test F == [50., 0.]
    @test SV.force_vector(50., 2) == [0., 50.]
    ts = 0.:1e-2:46.
    steady = real.(H[:, :, 2]*F*transpose(cis.(2π*3*ts)))
    x = SV.forced_displacement_2dof(m1, m2, f1, f2, ξ, F, 3., x0, v0, ts)
    @test x[:, 4501:end] ≈ steady[:, 4501:end] rtol = 1e-6

    # Newmark method (average acceleration): second-order convergence towards the reference solution
    err = map((2e-3, 1e-3)) do Δt
        tn, xn, xref = SV.newmark_comparison(m1, m2, f1, f2, ξ, F, 3., x0, v0, 1., 0.5, 0.25, Δt)
        @test size(xn) == size(xref) == (2, length(tn))
        SV.relative_difference(xn, xref)
    end
    @test log2(err[1]/err[2]) ≈ 2 atol = 0.05
end

@testset "Apps - Stability of the Newmark method" begin
    # Spectral radius of the amplification matrix for one mode (u, v, a)
    function spectral_radius(ω, ξ, γ, β, h)
        L = [1. 0. -β*h^2; 0. 1. -γ*h; ω^2 2ξ*ω 1.]
        R = [1. h (0.5 - β)*h^2; 0. 1. (1 - γ)*h; 0. 0. 0.]

        return maximum(abs, eigvals(L\R))
    end

    f = 7.
    for ξ in (0., 0.05, 0.3), (γ, β) in ((0.5, 0.), (0.5, 1/6), (0.7, 0.1), (1.2, 0.3))
        Δtc = SV.newmark_critical_step(f, ξ, γ, β)
        @test spectral_radius(2π*f, ξ, γ, β, 0.999Δtc) < 1 + 1e-7
        @test spectral_radius(2π*f, ξ, γ, β, 1.001Δtc) > 1 + 1e-5
        @test SV.newmark_stability(γ, β) == "Conditional stability"
    end

    @test isnan(SV.newmark_critical_step(f, 0., 0.4, 0.3))
    @test spectral_radius(2π*f, 0., 0.4, 0.3, 1e-3) > 1
    @test SV.newmark_stability(0.4, 0.3) == "Unstable"
    @test isinf(SV.newmark_critical_step(f, 0., 0.5, 0.25))
    @test spectral_radius(2π*f, 0., 0.5, 0.25, 10.) < 1 + 1e-7
    @test occursin("real roots", SV.newmark_stability(0.8, 0.41))
    @test occursin("complex roots", SV.newmark_stability(0.8, 0.43))
end

@testset "Apps - Limits of the axes" begin
    @test all(SV.padded_limits([0. 10.; NaN Inf]) .≈ (-0.5, 10.5))
    @test all(SV.padded_limits([2., 2.]) .≈ (1.999, 2.001))
    @test SV.padded_limits([NaN]) == (-1., 1.)

    @test SV.dB_limits([-43., 12., -Inf, NaN]) == (-50., 20.)
    @test SV.dB_limits([-300., 0.]) == (-150., 0.)
    @test SV.dB_limits([-20., -20.]) == (-30., -10.)
    @test SV.dB_limits(Float64[]) == (-10., 10.)

    @test SV.decades([0., 0.02, 300., NaN]) == (-2, 3)
    @test SV.decades([10.]) == (0, 2)
    @test SV.decades([0.]) == (-1, 1)

    @test SV.negative_phase(cis(0.5)) ≈ 0.5 - 2π
    @test SV.negative_phase(cis(-0.5)) ≈ -0.5
    @test SV.negative_phase(1. + 0im) == 0.
    @test isnan(SV.negative_phase(complex(Inf)))
end
