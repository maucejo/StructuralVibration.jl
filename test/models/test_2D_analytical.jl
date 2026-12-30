using StructuralVibration, LinearAlgebra, Test

@testset "Plates and membranes" begin
    L, b, h = 0.6, 0.4, 5e-3
    E, ρ, ν = 2.1e11, 7800., 0.3
    plate = Plate(L, b, h, E, ρ, ν)

    ms, Te = 0.3, 500.
    membrane = Membrane(L, b, ms, Te)

    # Analytical natural frequencies: simply supported plate and membrane fixed at its edges
    fplate(p, q) = π/2*sqrt(E*h^2/(12ρ*(1 - ν^2)))*((p/L)^2 + (q/b)^2)
    fmembrane(p, q) = sqrt(Te/ms)/2*sqrt((p/L)^2 + (q/b)^2)

    # Finite difference operators
    Δ(w, x, y, d) = (w(x + d, y) + w(x - d, y) + w(x, y + d) + w(x, y - d) - 4w(x, y))/d^2
    ΔΔ(w, x, y, d) = Δ((x, y) -> Δ(w, x, y, d), x, y, d)

    for (model, fref, fmax) in ((plate, fplate, 3000.), (membrane, fmembrane, 400.))
        ωn, kn, ind = modefreq(model, fmax)

        # All the modes up to fmax, sorted
        ref = sort([fref(p, q) for p in 1:100 for q in 1:100 if fref(p, q) ≤ fmax])
        @test length(ref) > 30
        @test ωn ≈ 2π*ref
        @test [fref(p, q) for (p, q) in eachcol(ind)] ≈ ref
        @test kn ≈ ind.*[π/L, π/b]

        # Mass-normalized mode shapes. The midpoint rule is exact for these functions.
        n = 60
        x = vec([(i - 0.5)*L/n for i in 1:n, _ in 1:n])
        y = vec([(j - 0.5)*b/n for _ in 1:n, j in 1:n])
        ϕ = modeshape(model, kn[:, 1:20], x, y)
        @test model.m*L*b/n^2*ϕ'ϕ ≈ I

        # Boundary conditions
        xb, yb = [0., L, L/3, L/3], [b/3, b/3, 0., b]
        @test maximum(abs, modeshape(model, kn[:, 1:20], xb, yb)) < 1e-12*maximum(abs, ϕ)

        # Equation of motion: D∇⁴w = mω²w for the plate, and -T∇²w = mω²w for the membrane
        for i in (1, 2, 5)
            w(x, y) = modeshape(model, kn[:, i:i], [x], [y])[1]
            x0, y0 = 0.23L, 0.31b
            K = model isa Plate ? E*h^3/12/(1 - ν^2)*ΔΔ(w, x0, y0, 2e-3) : -Te*Δ(w, x0, y0, 2e-3)
            @test K ≈ model.m*ωn[i]^2*w(x0, y0) rtol = 1e-3
        end
    end
end
