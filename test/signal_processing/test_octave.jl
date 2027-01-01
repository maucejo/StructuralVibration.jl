using StructuralVibration, Random, Statistics, Test
import DSP

@testset "Octave bands - Frequencies" begin
    # Nominal frequencies of the audio range
    bands = octave_bands(Octave(), 31.5, 16e3)
    @test bands.fnom == [31.5, 63., 125., 250., 500., 1000., 2000., 4000., 8000., 16000.]
    bands3 = octave_bands(ThirdOctave(), 20., 20e3)
    @test length(bands3.fc) == 31
    @test bands3.fnom[1:12] == [20., 25., 31.5, 40., 50., 63., 80., 100., 125., 160., 200., 250.]
    @test bands3.fnom[end] == 20000.
    @test octave_bands(ThirdOctave(), 1., 2.).fnom == [1., 1.25, 1.6, 2.]

    # The nominal frequencies differ from the exact ones by less than 1 %
    @test maximum(abs, bands3.fnom./bands3.fc .- 1) < 0.01

    # Exact values in base 10: 10 one-third-octave bands per decade
    @test bands3.fc ≈ 10 .^((13:43)/10)
    @test 1000. ∈ bands.fc && 1000. ∈ bands3.fc

    for b in (1, 2, 3, 6, 12, 24)
        (; fc, fl, fu) = octave_bands(FractionalOctave(b), 15., 12e3)
        G = 10^0.3

        # Contiguous bands of constant relative width, geometrically centered
        @test fu[1:end-1] ≈ fl[2:end]
        @test fu./fl ≈ fill(G^(1/b), length(fc))
        @test fc ≈ sqrt.(fl.*fu)

        # The range is covered, without any unnecessary band
        @test fl[1] ≤ 15. < fu[1] && fl[end] < 12e3 ≤ fu[end]

        # 1000 Hz is a mid-band frequency if b is odd, and a band-edge frequency if b is even
        @test any(≈(1000.), isodd(b) ? fc : fl)
    end

    # Limits exactly equal to band-edge frequencies
    @test octave_bands(ThirdOctave(), bands3.fl[4], bands3.fu[7]).fc ≈ bands3.fc[4:7]

    # Equivalent types
    @test octave_bands(FractionalOctave(1), 20., 5e3).fnom == octave_bands(Octave(), 20., 5e3).fnom
    @test octave_bands(FractionalOctave(3), 20., 5e3).fc == octave_bands(ThirdOctave(), 20., 5e3).fc

    @test_throws ArgumentError FractionalOctave(0)
    @test_throws ArgumentError octave_bands(Octave(), 0., 100.)
    @test_throws ArgumentError octave_bands(Octave(), 100., 50.)
end

@testset "Octave spectrum - Integration of the PSD" begin
    freq = 0.:0.5:2000.
    frange = [10., 1500.]

    # Constant PSD
    for type in (Octave(), ThirdOctave(), FractionalOctave(6))
        p, (; fl, fu) = octave_spectrum(fill(2., length(freq)), freq, type; frange)
        @test p ≈ 2(fu - fl)
        @test fu[end] ≤ freq[end] + 0.25
    end

    # Slope of 3 dB per octave for a white noise
    p, _ = octave_spectrum(ones(length(freq)), freq, Octave(); frange)
    @test diff(to_dB(p, type = :power)) ≈ fill(3., length(p) - 1)

    # Contiguous bands: the sum is the integral over the whole range, where the lines at both ends are cut
    pxx = @. 1 + sin(freq/50)^2 + 1e4/(1e4 + (freq - 300)^2)
    p, (; fl, fu) = octave_spectrum(pxx, freq, ThirdOctave(); frange)
    f = range(fl[1], fu[end], length = 2_000_001)
    midpoints = @. (f[1:end-1] + f[2:end])/2
    @test sum(p) ≈ sum(pxx[round(Int, x/0.5) + 1] for x in midpoints)*step(f) rtol = 1e-5

    # Three one-third-octave bands are equal to one octave band
    p1, b1 = octave_spectrum(pxx, freq, Octave(), frange = [20., 900.])
    p3, b3 = octave_spectrum(pxx, freq, ThirdOctave(), frange = [b1.fl[1], b1.fu[end]])
    @test length(p3) == 3length(p1)
    @test vec(sum(reshape(p3, 3, :), dims = 1)) ≈ p1
    @test b3.fc[2:3:end] ≈ b1.fc

    # The first line of freq is not necessarily at 0 Hz
    k = 11:length(freq)
    @test octave_spectrum(pxx[k], freq[k], ThirdOctave(); frange)[1] ≈ p

    # Several channels, scaling
    P = [pxx'; 3pxx']
    pc = octave_spectrum(P, freq; frange)[1]
    @test pc ≈ [p'; 3p']
    @test octave_spectrum(1e-12pxx, freq; frange)[1] ≈ 1e-12p

    # Only the bands entirely covered: Δf/2 < fl (without 0 Hz) and fu < fmax + Δf/2
    p, (; fl, fu) = @test_logs (:warn,) octave_spectrum(pxx, freq, ThirdOctave())
    @test 0.25 ≤ fl[1] < 0.25*10^0.1
    @test 2000.25/10^0.1 < fu[end] ≤ 2000.25

    # The content at 0 Hz has no influence
    pxx0 = [1e6; pxx[2:end]]
    @test @test_logs((:warn,), octave_spectrum(pxx0, freq))[1] == p

    # Warning below three lines per band: one-third octave of width 0.23fc, i.e. fc < 6.5 Hz here
    @test_logs octave_spectrum(pxx, freq, frange = [8., 100.])
    @test_logs (:warn,) octave_spectrum(pxx, freq, frange = [6.3, 100.])

    @test_throws DimensionMismatch octave_spectrum(pxx[1:end-1], freq)
    @test_throws ArgumentError octave_spectrum(pxx, [freq[1:end-1]; 3000.])
    @test_throws ArgumentError octave_spectrum(pxx, freq, frange = [100., 10.])
    @test_throws ArgumentError octave_spectrum(pxx, freq, frange = [5000., 10000.])
    @test_throws ArgumentError octave_spectrum(ones(3), [100., 101., 102.], Octave())
end

@testset "Octave spectrum - Other spectra" begin
    # Sum of sine waves: mean square value A^2/2 in each band
    fs = 4096
    bs = 8192
    t = (0:4bs - 1)/fs
    A = [1., 3., 0.5]
    f0 = [125.5, 250., 1000.]
    x = sum(a*sin.(2π*f*t .+ 0.3) for (a, f) in zip(A, f0))
    frange = [100., 1250.]

    function check(p, bands; rtol = 1e-3)
        idx = [findfirst(@. bands.fl ≤ f < bands.fu) for f in f0]
        @test p[idx] ≈ A.^2/2 rtol = rtol
        @test sum(p) ≈ sum(abs2, A)/2 rtol = rtol
    end

    for window in (rect, hanning, flattop)
        # Complex amplitudes. Without overlap, the sine waves have the same phase in all the blocks.
        y, freq = spectrum(x, bs, window, fs = fs, overlap = 0.)
        check(octave_spectrum(y, freq; scaling = :amplitude, window, frange)...)
        check(octave_spectrum(abs.(y), freq; scaling = :amplitude, window, frange)...)

        # Every scaling of welch. The energy is the mean square value multiplied by the duration of a block.
        for scaling in (:psd, :spectrum, :linear)
            check(octave_spectrum(welch(x, bs, window; fs, scaling)..., ThirdOctave(); scaling, window, frange)...)
        end
        p, bands = octave_spectrum(welch(x, bs, window; fs, scaling = :esd)..., ThirdOctave(); scaling = :esd, frange)
        check(p*fs/bs, bands)
    end

    # Broadband signal: same result whatever the scaling
    x = randn(MersenneTwister(1), 2^17)
    pxx, freq = welch(x, bs, fs = fs)
    ref = octave_spectrum(pxx, freq; frange)[1]
    for scaling in (:spectrum, :linear)
        @test octave_spectrum(welch(x, bs; fs, scaling)..., ThirdOctave(); scaling, window = hanning, frange)[1] ≈ ref rtol = 1e-3
    end

    # Equivalent noise bandwidths of the literature: Hann 1.50, Hamming 1.36, Blackman 1.73 (Harris, 1978)
    for (window, B) in ((rect, 1.), (hanning, 1.5), (hamming, 1.36), (blackman, 1.73))
        p = octave_spectrum(ones(length(freq)), freq; scaling = :spectrum, window, frange)[1]
        @test octave_spectrum(ones(length(freq)), freq; scaling = :spectrum, frange)[1]./p ≈ fill(B, length(p)) rtol = 5e-3
    end

    # Several channels
    y = spectrum(x, bs, fs = fs)[1]
    p = octave_spectrum(y, freq; scaling = :amplitude, frange)[1]
    @test octave_spectrum([transpose(y); 2im*transpose(y)], freq; scaling = :amplitude, frange)[1] ≈ [p'; 4p']

    @test_throws ArgumentError octave_spectrum(y, freq)
    @test_throws ArgumentError octave_spectrum(pxx, freq, scaling = :unknown)
end

@testset "Octave average" begin
    freq = 0.:0.5:2000.
    frange = [20., 1500.]

    # Constant and linear functions
    xm, (; fl, fu) = octave_average(fill(0.3, length(freq)), freq; frange)
    @test xm ≈ fill(0.3, length(fl))
    freqd = 0.:0.01:200.
    xm, (; fl, fu) = octave_average(freqd, freqd, Octave(), frange = [20., 100.])
    @test xm ≈ (fl + fu)/2 rtol = 1e-5

    # Response to a force of constant PSD: ratio of the mean square values
    H = solve(SdofFRFProblem(Sdof(1., 200., 0.05), freq)).u
    Sff = fill(4., length(freq))
    pf = octave_spectrum(Sff, freq; frange)[1]
    pr = octave_spectrum(abs2.(H).*Sff, freq; frange)[1]
    Hm = octave_average(abs2.(H), freq; frange)[1]
    @test Hm ≈ pr./pf

    # The average does not depend on the frequency resolution, contrary to the sum of the lines
    fine = 0.:0.1:2000.
    Hf = solve(SdofFRFProblem(Sdof(1., 200., 0.05), fine)).u
    @test octave_average(abs2.(Hf), fine; frange)[1] ≈ Hm rtol = 1e-2

    # FRF matrix (no, ni, nf)
    X = [i*j*abs2(h) for i in 1:2, j in 1:3, h in H]
    Xm = octave_average(X, freq; frange)[1]
    @test size(Xm) == (2, 3, length(Hm))
    @test Xm[2, 3, :] ≈ 6Hm

    @test_throws ArgumentError octave_average(H, freq)
    @test_throws DimensionMismatch octave_average(abs2.(H)[1:end-1], freq)
end

@testset "Octave spectrum - Time signals" begin
    fs = 8192
    bs = 8192
    n = 2^19
    t = (0:n-1)/fs

    # Sine wave at the center of a band
    A = 3.
    pxx, freq = welch(A*sin.(2π*500.3*t), bs, fs = fs)
    p, (; fnom) = octave_spectrum(pxx, freq, frange = [100., 2000.])
    i = findfirst(==(500.), fnom)
    @test p[i] ≈ A^2/2 rtol = 1e-3
    @test sum(p) - p[i] < 1e-3*p[i]

    # Independent reference: RMS value of the signal filtered in the band. The noise bandwidth of a Butterworth filter of order 8 is 0.6 % larger than that of the band, the rest being due to the finite duration and to the slope of the PSD.
    rng = MersenneTwister(1)
    for color in (:white, :pink)
        x = excitation(ColoredNoise(0., 0., 2t[end], color = color), t; rng)
        pxx, freq = welch(x, bs, fs = fs, overlap = 0.5)
        p, (; fl, fu) = octave_spectrum(pxx, freq, frange = [100., 2000.])
        ref = map(zip(fl, fu)) do (f1, f2)
            mean(abs2, DSP.filt(DSP.digitalfilter(DSP.Bandpass(f1, f2), DSP.Butterworth(8); fs), x))
        end
        @test p ≈ ref rtol = 0.02
        @test maximum(abs, p./ref .- 1) < 0.05
    end
end
