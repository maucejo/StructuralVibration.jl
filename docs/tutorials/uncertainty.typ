#import "/_lib/ui.typ": *
#show: page.with(
  title: [Uncertainty of a modal analysis],
  summary: "Compute the uncertainty of measured FRFs, then of the identified poles and mode shapes.",
)
#metadata((title: "Uncertainty of a modal analysis", summary: "Compute the uncertainty of measured FRFs, then of the identified poles and mode shapes.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

#note(title: [In this tutorial])[
- #strong[You will learn] how to compute the uncertainty of the FRFs from a single test, how to propagate it to the natural frequencies, damping ratios and mode shapes, and what these uncertainties do not tell.
- #strong[Prerequisites]: the #link("ema_workflow.html")[Experimental modal analysis] tutorial. The #link("virtual_testing.html")[virtual testing] tutorial explains how FRFs are estimated.
- #strong[Duration]: about 25 minutes.
]

If a modal test is repeated, the measurement noise changes, and so do the FRFs and the modal parameters. A natural frequency of 191.5 Hz is therefore of limited use without its uncertainty: is a shift of 0.1 Hz after a modification of the structure significant, or is it due to the noise?

Repeating the test many times would answer the question, but is rarely possible. Fortunately, the coherence and the number of averages of a #strong[single test] are sufficient to estimate the scatter of the results, by computing successively:

+ the FRFs and their variance, from the measured signals;
+ the poles and their variances, from the FRFs;
+ the mode shapes and their variances, from the FRFs and the poles.

Because we work here with synthetic data, we can also repeat the test, and check each step of this chain.

= Step 1 -- The test

The structure is a simply supported steel beam, equipped with 13 accelerometers and excited by a shaker at $x$ = 0.15 m, i.e.~at the location of the 3rd accelerometer.

```julia
#| results: hide
# Structure
L, b, h = 0.7, 0.03, 0.01
beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
ξ = 0.01

# Test setup
x_acc = collect(0.05:0.05:0.65)   # 13 accelerometers
x_exc = [0.15]                    # Shaker location = 3rd accelerometer
dpi = [3, 1]                      # Driving point: (accelerometer 3, shaker 1)

# Exact modal basis, including modes above the analysis band
ωn, kn = modefreq(beam, 4000.)
Φ_acc = modeshape(beam, kn, x_acc)
Φ_exc = modeshape(beam, kn, x_exc)

# Acquisition: 20 blocks of 4 s
fs, bs, navg = 2048, 8192, 20
freq = FFTParameters(fs, bs).freq
t = range(0., step = 1/fs, length = navg*bs)
```

The shaker delivers a #strong[burst random] excitation: the force is random during the first half of each block, then zero, so that the response vanishes before the next block. There is no leakage, and no window is needed.

The function `run_test` simulates one complete test. The noise added to the accelerations has a signal-to-noise ratio of 10 dB, which is a rather poor measurement.

```julia
#| results: hide
using Random, FFTW

burst = BurstRandom(0., 0., navg*bs/fs, 1., period = bs/fs)

# Exact accelerances at the frequency lines of the whole signal
H_signal = solve(ModalFRFProblem(ωn, ξ, rfftfreq(length(t), fs), Φ_acc, Φ_exc),
                 quantity = Acceleration(), progress = false).u[:, 1, :]

function run_test()
    force = reshape(excitation(burst, t), 1, :)
    acc = irfft(H_signal.*rfft(force, 2), length(t), 2)

    return force, agwn(acc, 10., rst = false)
end

Random.seed!(1)
force, acc = run_test()
```

#note[
The response is computed here in the frequency domain, which is exact for a sampled signal whose response vanishes at the end. The time solvers would also be suitable, with a higher sampling rate to make their discretization error negligible compared to the small uncertainties studied below.
]

= Step 2 -- Uncertainty of the FRFs

The FRFs are estimated with the $H_1$ estimator, together with the coherence $gamma^2$. Their variance is then computed by `frf_variance`:

$ sigma_H^2(f) = (1 - gamma^2(f))/(gamma^2(f) (n_"avg" - 1)) |H_1(f)|^2 $

where $n_"avg"$ is the number of averages. The lower the coherence, the larger the uncertainty.

```julia
#| results: hide
H, _, coh = tfestimate(force, acc, bs, rect, fs = fs)
varH = frf_variance(H, coh, navg)
```

`varH` is the variance of the #strong[complex] FRF, i.e.~the sum of the variances of its real and imaginary parts. As long as $sigma_H$ is small compared to $|H|$, the standard deviation of the magnitude is thus approximately $sigma_H\/sqrt(2)$, and the bounds of its 95 % interval are $|H| plus.minus 1.96 sigma_H\/sqrt(2)$.

Where the response is weak, the lower bound can be negative, although a magnitude cannot. `frf_interval` computes intervals whose bounds are always positive, and that account for the fact that the variance is itself estimated from a limited number of averages, through the number of degrees of freedom `dof` (see #link("../signal_processing/index.html#sec-frf-interval")[Credible intervals]).

```julia
H_exact = solve(ModalFRFProblem(ωn, ξ, freq, Φ_acc, Φ_exc), quantity = Acceleration(), progress = false).u

dof = 2(navg - 1)
(; lower, upper) = frf_interval(H, varH, dof = dof).magnitude

fig = Figure(size = (700, 550))
ax1 = Axis(fig[1, 1], ylabel = "Accelerance (dB, ref: 1 m/s²/N)", title = "Accelerometer at x = $(x_acc[9]) m")
ax2 = Axis(fig[2, 1], xlabel = "Frequency (Hz)", ylabel = "Coherence")
band!(ax1, freq, to_dB.(lower[9, 1, :]), to_dB.(upper[9, 1, :]), color = (:orange, 0.5), label = "95 % credible interval")
lines!(ax1, freq, to_dB.(H[9, 1, :]), linewidth = 1, label = "Estimated H₁")
lines!(ax1, freq, to_dB.(H_exact[9, 1, :]), color = :black, linestyle = :dash, label = "Exact")
lines!(ax2, freq, coh[9, 1, :])
xlims!(ax1, 20., 790.)
xlims!(ax2, 20., 790.)
ylims!(ax1, -50., 50.)
ylims!(ax2, 0., 1.05)
axislegend(ax1, position = :rb)
rowsize!(fig.layout, 2, Relative(0.25))
fig
```

The interval is very narrow at the resonances, where the coherence is close to 1, and wide between them, where the noise dominates.

#warning(title: [Number of averages])[
`navg` is the number of #strong[independent] blocks. If the blocks overlap, e.g.~with a continuous random excitation, use the effective number of averages:

```jl
H, freq, coh = tfestimate(x, y, bs, hanning, fs = fs, overlap = 0.5)
navg = effective_averages(length(x), bs, hanning, overlap = 0.5)
varH = frf_variance(H, coh, navg)
```

With a single block, the coherence is always equal to 1, and nothing can be said about the uncertainty.
]

= Step 3 -- Checking with repeated tests

A 95 % interval must contain the exact value in about 95 % of the cases. Let us repeat the test 100 times, and check the variance computed from each test.

```julia
using Statistics

function estimate_frf()
    force, acc = run_test()
    H, _, coh = tfestimate(force, acc, bs, rect, fs = fs)

    return H, frf_variance(H, coh, navg)
end

tests = [estimate_frf() for _ in 1:100]

band = 20. .≤ freq .≤ 790.

function is_inside(Hi, vi)
    (; lower, upper) = frf_interval(Hi, vi, dof = dof).magnitude

    return lower .≤ abs.(H_exact) .≤ upper
end

inside = [mean(is_inside(Hi, vi)[:, :, band]) for (Hi, vi) in tests]
σ_tests = std(first.(tests))              # Scatter over the 100 tests
ratio = median((sqrt.(varH)./σ_tests)[:, :, band])

println("Exact magnitude inside the interval: ", round(100mean(inside), digits = 1), " %")
println("Computed / observed standard deviation (median): ", round(ratio, digits = 2))
```

The rate is slightly lower than 95 %, because of the frequency lines where the exact magnitude is lower than $sigma_H$, mainly close to the antiresonances. There, the signal is drowned in the noise: the measurement only gives an upper bound of the magnitude, and the lower bound is not reliable. For the other lines, i.e.~about 90 % of them, the rate is 95 %.

The variance computed from one test is a good prediction of the scatter of the FRFs. It can now be propagated to the modal parameters.

= Step 4 -- Uncertainty of the poles

The variance of the FRFs is given to the `EMAProblem`. The poles are then extracted with `poles_variance` instead of `poles_extraction`: the poles are the same, but the variances of the natural frequencies and damping ratios are also returned. The model order is chosen from a stabilization diagram, as in the #link("ema_workflow.html")[EMA tutorial].

```julia
#| results: hide
order = 30
frange = [20., 790.]
prob = EMAProblem(H, freq, frange = frange, quantity = Acceleration(), varfrf = varH)

poles, varfn, varξn = poles_variance(prob, order, LSCF(), window_input = rect)
fn_id, ξn_id = poles2modal(poles)
```

#warning(title: [Give the window used for the FRFs])[
A window correlates the errors of neighboring frequency lines, which changes the variance of the poles. The keyword `window_input` must therefore be the window given to `tfestimate`: `rect` here, `hanning` by default.
]

```julia
#| results: typst
nmodes = length(poles)
fn_exact = ωn[1:nmodes]/2π

data = hcat(string.(1:nmodes), round.(fn_exact, digits = 3), round.(fn_id, digits = 3), round.(1.96sqrt.(varfn), digits = 3),
            round.(100ξn_id, digits = 3), round.(196sqrt.(varξn), digits = 3))

pretty_table(
    data,
    column_labels = ["Mode", "f exact (Hz)", "f identified (Hz)", "± 95 % (Hz)", "ξ identified (%)", "± 95 % (%)"],
    alignment = :c
)
```

Despite the noise, the uncertainties are small: each pole is identified from 13 FRFs and thousands of frequency lines. As always, the damping ratios are relatively much more uncertain than the natural frequencies.

But the exact frequencies are outside the intervals. For the last mode, the error is even about 50 times larger than the half-width of the interval. Is the computed variance wrong?

= Step 5 -- Scatter is not error

To answer, the poles are identified from each of the 100 tests. We compare the standard deviation computed from the first test alone with the scatter of the 100 results, then with the #strong[bias], i.e.~the difference between the mean of the results and the exact value.

```julia
#| results: hide
problems = [EMAProblem(Hi, freq, frange = frange, quantity = Acceleration(), varfrf = vi) for (Hi, vi) in tests]
fn_tests = [poles2modal(poles_extraction(p, order, LSCF()))[1] for p in problems]
```

```julia
#| results: typst
data = hcat(string.(1:nmodes), round.(sqrt.(varfn), sigdigits = 2), round.(std(fn_tests), sigdigits = 2),
            round.(mean(fn_tests) .- fn_exact, sigdigits = 2))

pretty_table(
    data,
    column_labels = ["Mode", "σ from one test (Hz)", "σ from 100 tests (Hz)", "Bias (Hz)"],
    alignment = :c
)
```

The variance is correct: it predicts the scatter of the results. But the LSCF method is #strong[biased] when the FRFs are noisy: repeating the test always gives nearly the same, slightly wrong, frequency.

#warning(title: [What the variance does not contain])[
The variances only describe the #strong[random errors], i.e.~what would change if the test were repeated. They do not include:

- the bias of the identification method, which depends on the noise and on the model order;
- the bias of the FRFs: leakage, noise on the force ($H_1$ estimator), calibration of the sensors;
- the errors of the model: missing or superfluous mode, nonlinearities, mass of the sensors, boundary conditions.

A narrow interval is a proof of repeatability, not of accuracy.
]

= Step 6 -- Reducing the bias with MLMM

The variance of the FRFs is useful for more than the uncertainty: it also tells which frequency lines can be trusted. The #link("../modal_extraction/index.html#sec-mlmm")[MLMM method] refines the poles by fitting the modal model to the FRFs, each line being weighted by its variance. It also returns the variances of the refined poles.

```julia
#| results: hide
mlmm = solve(prob, poles, MLMM(), window_input = rect)
fn_mlmm, ξn_mlmm = poles2modal(mlmm.sol.poles)
```

```julia
fig = Figure(size = (700, 550))
for i in 1:nmodes
    row, col = fldmod1(i, 2)
    axi = Axis(fig[row, col], title = "Mode $i – $(round(fn_exact[i], digits = 1)) Hz", ylabel = col == 1 ? "Error on f (Hz)" : "",
               xticks = (1:2, ["LSCF", "MLMM"]))
    err = [fn_id[i], fn_mlmm[i]] .- fn_exact[i]
    hlines!(axi, 0., color = :black, linestyle = :dash)
    errorbars!(axi, 1:2, err, 1.96*[sqrt(varfn[i]), sqrt(mlmm.varfn[i])], whiskerwidth = 12, linewidth = 2, color = [:orange, :steelblue])
    scatter!(axi, 1:2, err, markersize = 12, color = [:orange, :steelblue])
    xlims!(axi, 0.5, 2.5)
end
fig
```

The bias is now negligible, and the uncertainty is lower. The repeated tests confirm it:

```julia
function coverage(solutions)
    inside_f = [abs.(poles2modal(s.sol.poles)[1] .- fn_exact) .≤ 1.96sqrt.(s.varfn) for s in solutions]
    inside_ξ = [abs.(poles2modal(s.sol.poles)[2] .- ξ) .≤ 1.96sqrt.(s.varξn) for s in solutions]

    return mean(mean.(inside_f)), mean(mean.(inside_ξ))
end

refined = [solve(p, poles, MLMM(), window_input = rect) for p in problems]
cover_f, cover_ξ = coverage(refined)

println("Exact natural frequency inside the interval: ", round(100cover_f, digits = 1), " %")
println("Exact damping ratio inside the interval: ", round(100cover_ξ, digits = 1), " %")
```

The rates are close to the expected value of 95 %, but slightly lower. Part of the difference is due to the limited number of simulated tests. The rest comes from the variance of the FRFs, which is itself estimated from 20 averages only: the intervals are a little too narrow, and become more accurate with more averages. This result holds because the model is suited to the data. With real measurements, the errors of the model remain.

= Step 7 -- Uncertainty of the mode shapes

The variances of the mode shapes are computed by `modeshapes_variance`. The order and the algorithm used to extract the poles must be given, so that the errors of the poles are propagated to the mode shapes. With `RealModes()` and `real_normalized = true`, the mode shapes are real and scaled to unit modal mass.

```julia
#| results: hide
kw = (dpi = dpi, modetype = RealModes(), real_normalized = true, window_input = rect)
Φ_id, varΦ = modeshapes_variance(prob, poles, order, LSCF(); kw...)
```

The mode shapes are plotted with the envelope of their 95 % confidence intervals. The envelope is only defined at the accelerometers, and is drawn with straight lines between them: only the points must be compared with the exact mode shapes.

```julia
Φ_exact = Φ_acc[:, 1:nmodes]
x_fine = range(0., L, length = 200)
Φ_fine = modeshape(beam, kn[1:nmodes], x_fine)

fig = Figure(size = (700, 600))
for i in 1:nmodes
    row, col = fldmod1(i, 2)
    axi = Axis(fig[row, col], title = "Mode $i – $(round(fn_id[i], digits = 1)) Hz", xlabel = row == 2 ? "Position (m)" : "", ylabel = col == 1 ? "Mode shape" : "")
    envelope = 1.96sqrt.(varΦ[:, i])
    band!(axi, x_acc, Φ_id[:, i] .- envelope, Φ_id[:, i] .+ envelope, color = (:orange, 0.8), label = "95 % confidence interval")
    lines!(axi, x_fine, Φ_fine[:, i], color = :black, linestyle = :dash, linewidth = 0.75, label = "Exact")
    scatter!(axi, x_acc, Φ_id[:, i], markersize = 5, label = "Identified")
    xlims!(axi, 0., L)
    i == 1 && Legend(fig[3, 1:2], axi, orientation = :horizontal)
end
fig
```

The envelope is only visible for the first mode, whose uncertainty reaches about 1 % of the maximum amplitude. For the other modes, it is hardly wider than the lines: despite the noise, the mode shapes are accurately identified. To see the intervals in detail, we plot the errors with respect to the exact mode shapes.

```julia
fig = Figure(size = (700, 550))
for i in 1:nmodes
    row, col = fldmod1(i, 2)
    axi = Axis(fig[row, col], title = "Mode $i", xlabel = row == 2 ? "Position (m)" : "", ylabel = col == 1 ? "Error on the mode shape" : "")
    hlines!(axi, 0., color = :black, linestyle = :dash)
    errorbars!(axi, x_acc, Φ_id[:, i] .- Φ_exact[:, i], 1.96sqrt.(varΦ[:, i]), whiskerwidth = 8, linewidth = 2)
    scatter!(axi, x_acc, Φ_id[:, i] .- Φ_exact[:, i])
    xlims!(axi, 0., L)
end
fig
```

As for the poles, the intervals describe the scatter, not the bias of the method. Let us compare their standard deviations (root mean square over the 13 accelerometers) with those of the repeated tests, and look at what happens if the order and the algorithm are omitted.

```julia
#| results: hide
function identify_modeshapes(p)
    λ = poles_extraction(p, order, LSCF())
    Ψ = modeshape_extraction(mode_residues(p, λ), λ, LSCF(); dpi = dpi, modetype = RealModes())[1]

    return real_normalization(Ψ)
end

σΦ_tests = std(identify_modeshapes.(problems))
_, varΦ_fixed = modeshapes_variance(prob, poles; kw...)      # Poles assumed to be exact
```

```julia
#| results: typst
rms(x) = sqrt(mean(abs2, x))
σ_rms(σ) = [round(1e3rms(σ[:, i]), digits = 2) for i in 1:nmodes]

data = hcat(string.(1:nmodes), σ_rms(σΦ_tests), σ_rms(sqrt.(varΦ)), σ_rms(sqrt.(varΦ_fixed)))

pretty_table(
    data,
    column_labels = ["Mode", "100 tests (×10⁻³)", "One test (×10⁻³)", "Poles assumed exact (×10⁻³)"],
    alignment = :c
)
```

#tip(title: [Do not forget the errors of the poles])[
The amplitude of a resonance peak depends on both the residue and the damping ratio. An error on the damping ratio is therefore transferred to the mode shape. If the order and the algorithm are omitted, this effect is ignored and the uncertainty is underestimated: moderately here, but strongly in other cases (see #link("../modal_extraction/index.html#sec-residues-variance")[Uncertainty of the residues and mode shapes]).
]

= Step 8 -- How many averages?

The variances are inversely proportional to the number of averages: to divide the uncertainty by 2, the test must last 4 times longer. The variance obtained from a short test can thus be used to plan the next one, e.g.~to reach a standard deviation of 0.001 Hz on the third natural frequency with MLMM:

```julia
σ_target = 1e-3
navg_target = ceil(Int, 1 + (navg - 1)*mlmm.varfn[3]/σ_target^2)

println("σ with ", navg, " averages: ", round(sqrt(mlmm.varfn[3]), sigdigits = 2), " Hz")
println("Averages needed to reach ", σ_target, " Hz: ", navg_target)
```

The bias, on the other hand, is not controlled by this rule. Once the uncertainty is small compared to it, additional averages are of little use.

= Summary

The uncertainty of a modal analysis is obtained from a single test:

+ Estimate the FRFs and the coherence (`tfestimate`), with several averages.
+ Compute the variance of the FRFs (`frf_variance`), with the effective number of averages if the blocks overlap (`effective_averages`), and their intervals (`frf_interval`).
+ Give it to the `EMAProblem` with the keyword `varfrf`.
+ Extract the poles and their variances (`poles_variance`), or refine them (`MLMM`), with the window used for the FRFs.
+ Compute the mode shapes and their variances (`modeshapes_variance`), with the order and the algorithm used for the poles.
+ Remember that these variances measure the repeatability of the test. Compare several methods and model orders to detect a bias.

#note(title: [Several shakers])[
If several correlated inputs act simultaneously, the variance of each FRF is not sufficient. Use `frf_covariance` and the keyword `covfrf` of `EMAProblem` (see #link("../modal_extraction/index.html#sec-poles-variance")[Uncertainty of the poles]).
]

#strong[Reference pages]: #link("../signal_processing/index.html")[Signal processing], #link("../modal_extraction/index.html")[Modal extraction].
