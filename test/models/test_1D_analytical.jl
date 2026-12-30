using StructuralVibration, LinearAlgebra, Test

@testset "Simply supported - free beam" begin
    L = 1.
    beam = Beam(L, 3e-4, 2.5e-9, 2.1e11, 7850.)
    fmax = 2000.
    ωn, kn = modefreq(beam, fmax, :SF)
    n = length(ωn)

    # Rigid body mode, then roots of tan(kL) = tanh(kL)
    @test n > 6
    @test ωn[1] == 0. && kn[1] == 0.
    @test all(k -> isapprox(tan(k*L), tanh(k*L), atol = 1e-3), kn[2:end])

    # Finite element model
    mesh = OneDMesh(beam, 0., 100, :SF)
    K, M = assembly(beam, mesh)
    ωfe = eigenmode(Matrix(apply_bc(K, mesh)), Matrix(apply_bc(M, mesh)))[1][1:n]
    @test abs(ωfe[1]) < 1e-2*ωn[2]
    @test ωfe[2:end] ≈ ωn[2:end] rtol = 1e-4

    # Mass-normalized mode shapes (Simpson's rule)
    x = range(0., L, 2001)
    w = [i in (1, 2001) ? 1. : iseven(i) ? 4. : 2. for i in 1:2001]*step(x)/3
    ϕ = modeshape(beam, kn, x, :SF)
    @test all(isfinite, ϕ)
    @test beam.m*ϕ'*Diagonal(w)*ϕ ≈ I rtol = 1e-3
    @test maximum(abs, ϕ[1, :]) < 1e-10
    @test ϕ[:, 1] ≈ x*ϕ[end, 1]

    # The other modes do not depend on the presence of the rigid body mode
    @test modeshape(beam, kn[2:end], x, :SF) ≈ ϕ[:, 2:end]
end
