using StructuralVibration, Test

@testset "Modal density" begin
    string = Strings(5., 3e-4, 1e4, 2698.)
    beam = Beam(1., 3e-4, 2.5e-9, 2.1e11, 7850.)

    @testset "Asymptotic values" begin
        # String: fn = nc/2L, i.e. a constant density 2L/c
        c = sqrt(1e4/(2698*3e-4))
        @test modal_density(string) ≈ 2*5/c

        # The integral of the density is the number of modes: N(f) = L*k(f)/π for a string and a simply supported beam
        for (model, fmax) in ((string, 2e3), (beam, 1e5))
            fn = modefreq(model, fmax)[1]/2π
            n = length(fn)
            @test n > 60

            df = fmax/100_000
            md = model isa Beam ? f -> modal_density(model, f) : f -> modal_density(model)
            # Midpoint rule
            @test sum(md, df/2:df:fn[end])*df ≈ n rtol = 5e-3
        end

        # Plate and membrane: Weyl's law with its boundary correction, N(f) = Sk²/4π - Pk/4π + 1/4
        S, P = 0.6*0.4, 2*(0.6 + 0.4)
        for (model, fmax) in ((Plate(0.6, 0.4, 5e-3, 2.1e11, 7800., 0.3), 2e5), (Membrane(0.6, 0.4, 0.3, 500.), 4e3))
            n = length(modefreq(model, fmax)[1])
            k = wave_parameters(model, fmax)[3]
            # Constant density for a plate, and proportional to the frequency for a membrane
            N = model isa Plate ? modal_density(model)*fmax : modal_density(model, fmax)*fmax/2
            @test n > 300
            @test N - P*k/4π + 1/4 ≈ n rtol = 1e-2
        end
    end

    @testset "Estimation from the frequencies" begin
        # String: N(f) is linear, all the methods are exact
        fn = modefreq(string, 1e3)[1]/2π
        for alg in (FDFit(), FDFit(2), PolyFit(), Lowess(), CSFit())
            md, freqs = modal_density(reverse(fn), alg)
            @test freqs == fn
            @test md ≈ fill(modal_density(string), length(fn))
        end
        @test modal_density(fn) == modal_density(fn, Lowess())

        # Beam: density proportional to 1/√f, compared far from both ends of the frequency range
        fn = modefreq(beam, 2e5)[1]/2π
        ref = modal_density.(Ref(beam), fn)
        idx = length(fn)÷5:4length(fn)÷5
        relerr(alg) = maximum(abs, modal_density(fn, alg)[1][idx]./ref[idx] .- 1)

        # The frequencies are proportional to n², for which the central difference is exact
        @test relerr(FDFit()) < 1e-10
        @test relerr(CSFit()) < 1e-4
        @test relerr(Lowess(0.1)) < 0.03

        # A cubic polynomial only gives the trend
        md = modal_density(fn, PolyFit())[1]
        @test sum((md[2:end] + md[1:end-1]).*diff(fn))/2 ≈ length(fn) - 1 rtol = 0.05

        @test_throws ArgumentError modal_density([1.], FDFit())
        @test_throws ArgumentError modal_density([0., 1.], CSFit())
    end
end
