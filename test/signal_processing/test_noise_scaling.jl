using StructuralVibration, LinearAlgebra, Statistics, Test

## Noise estimation and denoising - The results must not depend on the unit of the signal
t = range(0., 1., length = 1000)
x = [sin.(2π*5t)'; 0.2cos.(2π*3t)']
y = agwn(x, 25.)
σ² = vec(mean(abs2, x, dims = 2))/10^2.5     # Variance of the added noise

yc = agwn(x .* cis.(2π*2t'), 25.)            # Complex signal

scales = (1e-9, 1e-6, 1e-3, 1e3, 1e6)

@testset "Noise estimation - accuracy and scaling" begin
    for alg in (BayesianEst(), BayesianEst(UniformPrior()), GCVEst(), DerricoEst())
        v = varest(y, alg)
        @test v ≈ σ² rtol = 0.2

        for a in scales
            @test varest(a*y, alg) ≈ a^2*v rtol = 1e-4
        end
    end

    vc = varest(yc)
    for a in scales
        @test varest(a*yc) ≈ a^2*vc rtol = 1e-4
    end

    # Single channel
    @test varest(1e-6*y[1, :]) ≈ [1e-12*varest(y)[1]] rtol = 1e-4

    # Zero signal
    @test all(isfinite, varest(zeros(100)))
end

@testset "Denoising - scaling" begin
    for alg in (BayesDenoising(), KalmanDenoising())
        xd = denoising(y, alg)
        @test norm(xd - x) < norm(y - x)
        @test denoising(1e-6*y, alg) ≈ 1e-6*xd rtol = 1e-3
    end
end
