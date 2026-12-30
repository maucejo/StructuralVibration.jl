using StructuralVibration, UFFFiles, Test

# Record written independently of `frf_to_uff`
function uff_record(data; func_type = 4, resp = (1, 3), ref = (1, 3), x0 = 10., dx = 0.5, num = 12, denom = 13, x = Float64[])
    dtype = eltype(data) <: Complex ? 6 : 4
    return Dataset58("a", "b", "c", "d", "e", func_type, 0, 0, 0, "NONE", resp..., "NONE", ref...,
                     dtype, length(data), isempty(x) ? 1 : 0, x0, dx, 0., func_type == 1 ? 17 : 18, 0, 0, 0, "x", "x",
                     num, 0, 0, 0, "num", "num", denom, 0, 0, 0, "denom", "denom", 0, 0, 0, 0, "z", "z", x, data)
end

uff_freq = 10.:0.5:60.
uff_ms = [1. 0.8; -0.7 1.; 0.5 0.6]
uff_H = solve(ModalFRFProblem(2π*[20., 40.], [0.02, 0.01], uff_freq, uff_ms, uff_ms[1:2, :])).u
uff_outputs, uff_inputs = [(1, 3), (2, 1), (5, 3)], [(1, 3), (2, 1)]

@testset "UFF - Writing and reading FRFs" begin
    coh = 0.5 .+ 0.5abs.(uff_H)./maximum(abs, uff_H)

    mktempdir() do dir
        file = joinpath(dir, "test.uff")
        for q in (Displacement(), Velocity(), Acceleration()), binary in (false, true)
            frf_to_uff(file, uff_H, uff_freq, quantity = q, output_dofs = uff_outputs, input_dofs = uff_inputs, coh = coh, binary = binary)
            data = @test_logs frf_from_uff(file) # No warning, even for the coherence functions, which have no unit
            @test data.frf ≈ uff_H rtol = 1e-10
            @test data.coh ≈ coh rtol = 1e-10
            @test data.freq ≈ uff_freq
            @test data.quantity == q
            @test (data.output_dofs, data.input_dofs) == (uff_outputs, uff_inputs)
        end

        # Default degrees of freedom, without coherence
        frf_to_uff(file, uff_H, uff_freq)
        data = frf_from_uff(file)
        @test isempty(data.coh)
        @test data.output_dofs == [(1, 3), (2, 3), (3, 3)]

        # The structure can be written again
        frf_to_uff(file, data)
        @test frf_from_uff(file).frf ≈ uff_H rtol = 1e-10

        # Identification from the file
        poles = poles_extraction(EMAProblem(data, frange = [12., 58.]), 10, LSCF())
        @test poles2modal(poles)[1] ≈ [20., 40.] rtol = 1e-3

        @test_throws ArgumentError frf_to_uff(file, uff_H, [uff_freq[1:end-1]; 100.])
        @test_throws DimensionMismatch frf_to_uff(file, uff_H, uff_freq[1:end-1])
        @test_throws DimensionMismatch frf_to_uff(file, uff_H, uff_freq, coh = coh[1:2, :, :])
        @test_throws DimensionMismatch frf_to_uff(file, uff_H, uff_freq, output_dofs = [(1, 3)])
    end
end

@testset "UFF - Reading FRFs" begin
    h = uff_H[1, 1, :]

    # Accelerance in mm/s²/mN: the units are those of the preceding dataset 164
    mm = Dataset164(5, "MM", 2, 1e3, 1e3)
    @test frf_from_uff([mm, uff_record(h)]).frf[1, 1, :] ≈ h
    lbf_in = Dataset164(7, "IN", 2, 39.37007874015748, 0.224808943099711)
    rec = uff_record(h)
    @test frf_from_uff([lbf_in, rec]).frf[1, 1, :] ≈ h*0.0254/4.4482216152605 rtol = 1e-10
    @test rec.data == h # The input is not modified

    # Negative directions: hammer impact along -Z and response along +Z
    recs = [uff_record(-h, ref = (1, -3)), uff_record(h, resp = (2, 3), ref = (1, -3))]
    data = frf_from_uff(recs)
    @test data.input_dofs == [(1, 3)]
    @test data.frf[:, 1, :] ≈ transpose([h -h])
    data = frf_from_uff(recs, positive_dir = false)
    @test data.input_dofs == [(1, -3)]
    @test data.frf[:, 1, :] ≈ transpose([-h h])

    # The order of the records has no influence
    recs = [uff_record(uff_H[i, j, :], resp = uff_outputs[i], ref = uff_inputs[j]) for i in 1:3, j in 1:2]
    data = frf_from_uff(vec(recs)[[4, 2, 6, 1, 5, 3]])
    @test data.frf ≈ uff_H
    @test data.quantity == Acceleration()

    # Uneven spacing
    x = [10.; 11.; 13:111.]
    @test frf_from_uff([uff_record(h, x = x)]).freq ≈ x

    # Quantity not specified in the file
    unknown = [uff_record(h, num = 0, denom = 0)]
    @test_throws ArgumentError frf_from_uff(unknown)
    @test frf_from_uff(unknown, quantity = Velocity()).quantity == Velocity()

    # Inconsistent data
    @test_throws ArgumentError frf_from_uff([uff_record(h, func_type = 12)])
    @test_throws ArgumentError frf_from_uff([uff_record(h), uff_record(h)])
    @test_throws ArgumentError frf_from_uff(vec(recs)[1:5])
    @test_throws ArgumentError frf_from_uff([uff_record(h), uff_record(h, resp = (2, 3), dx = 0.6)])
    @test_throws ArgumentError frf_from_uff([uff_record(h), uff_record(h, resp = (2, 3), num = 8)])
    data = @test_logs (:warn,) frf_from_uff([vec(recs); uff_record(ones(length(h)), func_type = 6, num = 0, denom = 0)])
    @test isempty(data.coh)
end

@testset "UFF - Time signals" begin
    y = [sin.(0:0.1:10)'; cos.(0:0.1:10)'; ones(1, 101)]
    recs = [uff_record(y[i, :], func_type = 1, resp = r, ref = (0, 0), x0 = 0., dx = 1e-3, num = n, denom = 0)
            for (i, r, n) in ((1, (1, 3), 13), (2, (4, -3), 12), (3, (2, 1), 0))]

    mktempdir() do dir
        file = joinpath(dir, "signals.unv")
        writeuff(file, recs)
        data = signals_from_uff(file)
        @test data.signals ≈ [1, -1, 1].*y
        @test data.t ≈ 0:1e-3:0.1
        @test data.types == [:force, :acceleration, :unknown]
        @test data.dofs == [(1, 3), (4, 3), (2, 1)]
    end
    @test signals_from_uff(recs, positive_dir = false).signals ≈ y
    @test_throws ArgumentError signals_from_uff([uff_record(uff_H[1, 1, :])])
end
