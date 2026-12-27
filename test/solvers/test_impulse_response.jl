using StructuralVibration, LinearAlgebra, Test

@testset "Impulse response - Mdof" begin
    # System parameters
    M = Diagonal([2., 1.])
    K = [6. -2.; -2. 4.]
    ξn = [0.05, 0.02]
    t = 0.:1e-2:30.

    ωn, Φn = eigenmode(K, M)

    # Reference - Matrix exponential of the state-space matrix, with modal damping
    C = M*Φn*Diagonal(2ξn.*ωn)*Φn'*M
    A = [zeros(2, 2) I(2); -(M\K) -(M\C)]
    B = [zeros(2, 2); inv(M)]
    idx = 1:50:length(t)
    h_ref = stack((exp(A*t[i])*B)[1:2, :] for i in idx)

    # Physical data
    h = impulse_response(K, M, ξn, t).u
    @test size(h) == (2, 2, length(t))
    @test h[:, :, idx] ≈ h_ref rtol = 1e-10

    # Modal data - Natural angular frequencies (rad/s) and mass-normalized mode shapes
    @test impulse_response(ωn, Φn, ξn, t; ismodal = true).u ≈ h rtol = 1e-12

    # The response is the sum of the contributions of the modes
    h1 = impulse_response(K, M, ξn[1:1], t, 1).u
    h2 = impulse_response(ωn[2:2], Φn[:, 2:2], ξn[2:2], t; ismodal = true).u
    @test h1 + h2 ≈ h rtol = 1e-12

    # Scalar damping ratio
    @test impulse_response(K, M, 0.05, t).u ≈ impulse_response(K, M, [0.05, 0.05], t).u
    @test_throws ErrorException impulse_response(K, M, [0.05], t)
end
