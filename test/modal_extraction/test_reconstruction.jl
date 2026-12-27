using StructuralVibration, Test

@testset "Reconstruction at 0 Hz" begin
    fn, ξ = [20., 50.], [0.01, 0.02]
    ms = [1. 0.5; -0.3 0.8]
    poles = modal2poles(fn, ξ)
    res = mode2residues(ms, poles, 1:2, 1:2)[1]
    freq = [0., 1e-3, 10., 35.]
    ω = reshape(2π*freq, 1, 1, :)

    # Without residuals: modal superposition, whose static value is Σ ϕϕ'/ωn²
    H = frf_reconstruction(res, poles, freq)
    @test H ≈ solve(ModalFRFProblem(2π*fn, ξ, freq, ms, ms)).u
    @test H[:, :, 1] ≈ ms*(ms'./(2π*fn).^2)
    @test frf_reconstruction(res, poles, freq, quantity = Velocity()) ≈ 1im*ω.*H
    @test frf_reconstruction(res, poles, freq, quantity = Acceleration()) ≈ -ω.^2 .*H

    # With residuals: one of the lower residuals is zero
    lr = ComplexF64[2 0; 1im 3]
    ur = ComplexF64[1 2; 3 4]*1e-5
    Hr = frf_reconstruction(res, poles, freq, lr = lr, ur = ur)
    @test Hr[:, :, 2:end] ≈ (H .- lr./ω.^2 .+ ur)[:, :, 2:end]
    @test isinf.(Hr[:, :, 1]) == (lr .!= 0)
    @test Hr[1, 2, 1] ≈ H[1, 2, 1] + ur[1, 2]

    Hv = frf_reconstruction(res, poles, freq, lr = lr, ur = ur, quantity = Velocity())
    @test Hv[:, :, 2:end] ≈ (1im*ω.*Hr)[:, :, 2:end]
    @test isinf.(Hv[:, :, 1]) == (lr .!= 0)

    # The accelerance tends to the lower residual, which is the inverse of a mass for a free structure
    Ha = frf_reconstruction(res, poles, freq, lr = lr, ur = ur, quantity = Acceleration())
    @test Ha[:, :, 2:end] ≈ (-ω.^2 .*Hr)[:, :, 2:end]
    @test Ha[:, :, 1] ≈ lr

    # Half-spectrum
    S = half_csd_reconstruction(res, poles, freq)
    @test S ≈ H
    Sr = half_csd_reconstruction(res, poles, freq, lr = lr, ur = ur)
    @test Sr[:, :, 2:end] ≈ (S .+ lr./(1im*ω) .+ 1im*ω.*ur)[:, :, 2:end]
    @test isinf.(Sr[:, :, 1]) == (lr .!= 0)
end
