using StructuralVibration, Test

@testset "Shock response spectrum" begin
    # Half-sine shock
    A = 10.
    T = 0.011
    shock = HalfSine(A, 0., T)
    t = 0.:1e-5:0.4
    algs = (BasicSRS(), RecursiveIntSRS(), RecursiveFiltSRS(), SmallwoodSRS())
    type_srs(instance, amplitude = :abs) = (; instance, amplitude)

    @testset "Undamped oscillator" begin
        # The absolute acceleration is A/(1 - r^2)*(sin(Ωt) - r*sin(ω0*t)) during the shock, with r = Ω/ω0, then a free vibration
        freq = [2., 10., 40., 60., 100., 200.]
        Ω = π/T
        τ = range(0., T, 100_001)
        primary = map(freq) do f
            r = Ω/(2π*f)
            maximum(abs, @. A/(1 - r^2)*(sin(Ω*τ) - r*sin(2π*f*τ)))
        end
        residual = map(freq) do f
            r = Ω/(2π*f)
            abs(2A*r*cos(π*f*T)/(1 - r^2))
        end

        for alg in algs
            @test srs(shock, freq, t, 0., alg, type_srs = type_srs(:primary)) ≈ primary rtol = 1e-4
            @test srs(shock, freq, t, 0., alg, type_srs = type_srs(:secondary)) ≈ residual rtol = 1e-4

            # The free vibration is symmetric
            for amplitude in (:pos, :neg)
                @test srs(shock, freq[4:6], t, 0., alg, type_srs = type_srs(:secondary, amplitude)) ≈ residual[4:6] rtol = 1e-3
            end
        end
    end

    @testset "Asymptotes" begin
        for alg in algs
            # Low frequencies: velocity step ΔV = 2AT/π after the shock, i.e. a residual response equal to ω0*ΔV
            f = [0.5, 1.]
            tl = 0.:2e-5:1.5
            @test srs(shock, f, tl, 0., alg, type_srs = type_srs(:secondary)) ≈ 2π*f*2A*T/π rtol = 1e-3

            # During the shock, the mass does not move: response proportional to the displacement AT²/π of the base
            @test srs(shock, f, tl, 0., alg, type_srs = type_srs(:primary)) ≈ (2π*f).^2*A*T^2/π rtol = 1e-3

            # High frequencies: the mass follows the base
            @test srs(shock, [2000.], 0.:2e-6:0.02, 0.05, alg, type_srs = type_srs(:primary)) ≈ [A] rtol = 0.02
        end
    end

    @testset "Agreement of the algorithms" begin
        freq = [5., 20., 50., 100., 200.]
        for ξ in (0.01, 0.05, 0.2), instance in (:primary, :secondary), amplitude in (:abs, :pos, :neg)
            # The response is positive during the shock at low frequencies: nothing to compare
            instance == :primary && amplitude == :neg && continue

            ref = srs(shock, freq, t, ξ, RecursiveIntSRS(), type_srs = type_srs(instance, amplitude))

            # Both algorithms are exact for a piecewise linear acceleration
            @test srs(shock, freq, t, ξ, SmallwoodSRS(), type_srs = type_srs(instance, amplitude)) ≈ ref rtol = 1e-8

            for alg in (BasicSRS(), RecursiveFiltSRS())
                @test srs(shock, freq, t, ξ, alg, type_srs = type_srs(instance, amplitude)) ≈ ref rtol = 5e-3
            end
        end

        # Default values, integer frequencies, proportionality
        @test srs(shock, 5:5:20, t) == srs(shock, 5.:5.:20., t)
        @test srs(shock, freq, t) == srs(shock, freq, t, 0.05, SmallwoodSRS(), type_srs = type_srs(:primary))
        @test srs(HalfSine(3A, 0., T), freq, t) ≈ 3srs(shock, freq, t)
    end
end
