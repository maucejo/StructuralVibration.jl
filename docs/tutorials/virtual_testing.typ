#import "/_lib/ui.typ": *
#show: page.with(
  title: [From model to virtual measurement],
  summary: "Simulate an impact test from start to finish: structure, hammer, noise and estimated FRFs.",
)
#metadata((title: "From model to virtual measurement", summary: "Simulate an impact test from start to finish: structure, hammer, noise and estimated FRFs.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

#note(title: [In this tutorial])[
- #strong[You will learn] how to simulate a complete impact hammer test (excitation, time responses, measurement noise, FRF estimation) and how the test parameters affect the quality of the measured FRFs.
- #strong[Prerequisites]: the #link("getting_started.html")[Getting started] page.
- #strong[Duration]: about 20 minutes.
]

The main purpose of `StructuralVibration.jl` is to generate #strong[realistic synthetic data], for which the ground truth is known. In this tutorial, we reproduce numerically what an experimentalist does in the lab: hitting a beam with an impact hammer, recording the force and the accelerations, and estimating the Frequency Response Functions (FRFs).

= Step 1 -- The structure and the test setup

The structure is a simply supported steel beam. Three accelerometers are placed at $x$ = 0.2, 0.5 and 0.7 m, and the beam is hit at $x$ = 0.35 m.

```julia
#| results: hide
# Structure
L, b, h = 1., 0.03, 0.01
beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
ξ = 0.01                                 # Modal damping ratio

# Test setup
x_acc = [0.2, 0.5, 0.7]                  # Accelerometer locations (m)
x_hit = [0.35]                           # Impact location (m)
```

The acquisition is defined by the sampling rate `fs` and the block size `bs`. `FFTParameters` derives the time vector of one block and the frequency vector. As on a real analyzer, the useful bandwidth is limited to `fs/2.56` to leave room for the anti-aliasing filter.

```julia
fs = 8192                                # Sampling rate (Hz)
bs = 8192                                # Block size → 1 s per block
fft_params = FFTParameters(fs, bs)
tb, freq = fft_params.t, fft_params.freq

println("Frequency resolution: ", fft_params.df, " Hz")
println("Useful bandwidth: ", freq[end], " Hz")
```

The beam is described by its modal basis. We keep all the modes up to the Nyquist frequency, so that the modes located above the analysis band also contribute to the response, as in reality.

```julia
#| results: hide
ωn, kn = modefreq(beam, fs/2)
Φ_acc = modeshape(beam, kn, x_acc)       # Mode shapes at the accelerometers
Φ_hit = modeshape(beam, kn, x_hit)       # Mode shapes at the impact point
nmodes = length(ωn)
```

```julia
println("Natural frequencies below 1 kHz (Hz): ", round.(ωn[ωn .< 2π*1000]/2π, digits = 1))
```

= Step 2 -- Choosing the hammer tip

An impact hammer excites a frequency band whose width is inversely proportional to the impact duration, which is controlled by the hardness of the tip. The `Hammer` excitation reproduces this behaviour through its parameter `θ`: the smaller `θ`, the shorter the impact.

```julia
using FFTW

tips = [("Soft tip (θ = 0.6 ms)", 6e-4), ("Medium tip (θ = 0.1 ms)", 1e-4), ("Hard tip (θ = 0.05 ms)", 5e-5)]

fig = Figure()
ax1 = Axis(fig[2, 1], xlabel = "Time (ms)", ylabel = "Force (N)")
ax2 = Axis(fig[2, 2], xlabel = "Frequency (Hz)", ylabel = "Force spectrum (dB)")
for (name, θ) in tips
    F = excitation(Hammer(100., 0., 9.7, θ), tb)
    S = abs.(rfft(F))[1:length(freq)]
    lines!(ax1, 1e3tb, F, label = name)
    lines!(ax2, freq, 20log10.(S/S[1]), label = name)
end
xlims!(ax1, 0., 15.)
xlims!(ax2, 0., 1000.)
ylims!(ax2, -60., 5.)
Legend(fig[1, 1:2], ax1, orientation = :horizontal)
fig
```

To measure the beam up to 1 kHz, the force spectrum must remain as flat as possible over this band: we choose the #strong[hard tip]. With the soft tip, the force spectrum has already lost 30 dB at 250 Hz, and the corresponding FRFs would be dominated by noise above a few hundred Hz.

#tip(title: [Rule of thumb])[
Choose the tip so that the force spectrum loses less than 10--20 dB over the frequency band of interest.
]

= Step 3 -- Simulating the impacts

A real test consists of several impacts, one per acquisition block, which are then averaged. The amplitude of a human hit is never exactly the same: we draw it randomly between 80 and 120 N.

```julia
#| results: hide
using Random
Random.seed!(1)

navg = 10 # Number of impacts (averages)
impact = excitation(Hammer(1., 0., 9.7, 5e-5), tb) # Unit impact at the start of a block
amplitudes = 80. .+ 40. .* rand(navg)

force_signal = reduce(vcat, [A*impact for A in amplitudes])
t = range(0., step = fft_params.dt, length = length(force_signal))
```

The accelerations are computed by modal superposition. The modal participation factors are obtained by projecting the force on the mode shapes at the impact point.

```julia
#| results: hide
F = reshape(force_signal, 1, :)                     # One row per excitation point
u0 = (zeros(nmodes), zeros(nmodes))                 # Beam at rest
prob = ForcedModalTimeProblem(ωn, Φ_acc, ξ, Φ_hit'*F, u0, t)
acc_signal = solve(prob).ddu                        # One row per accelerometer
```

= Step 4 -- Adding measurement noise

Every measurement chain adds noise. We add a Gaussian white noise with a signal-to-noise ratio (SNR) of 40 dB on the force and 30 dB on the accelerations.

```julia
#| results: hide
force_meas = agwn(force_signal, 40., rst = false)
acc_meas = agwn(acc_signal, 30., rst = false)
```

#note[
By default, `agwn` resets its random number generator (`rst = true`), so that the same noise is generated at each call. This is convenient for reproducibility, but it would here generate the same noise sequence on the force and on the accelerations. Setting `rst = false` uses the global generator instead, which we have seeded with `Random.seed!` above.
]

#tip[
To simulate the sensors and the acquisition system in more detail (bandwidth, aliasing, quantization, synchronization), see #link("../models/measurement.html")[Measurement chain].
]

```julia
fig = Figure()
ax1 = Axis(fig[1, 1], ylabel = "Force (N)", title = "Measured signals – first 3 impacts")
ax2 = Axis(fig[2, 1], xlabel = "Time (s)", ylabel = "Acceleration (m/s²)")
idx = 1:3bs
lines!(ax1, t[idx], force_meas[idx])
lines!(ax2, t[idx], acc_meas[2, idx])
xlims!(ax1, 0., t[3bs])
xlims!(ax2, 0., t[3bs])
fig
```

= Step 5 -- Estimating the FRFs

The FRFs are estimated block by block and averaged with the $H_1$ estimator, $H_1(f) = G_(y x)(f)\/G_(x x)(f)$, with $G_(y x) = E\[Y X^(*)\]$ the cross-spectrum between the output and the input,, which minimizes the influence of the noise on the output. `tfestimate` also returns the #strong[coherence] $gamma^2(f)in\[0,1\]$, which measures the fraction of the output that is linearly explained by the input: values close to 1 indicate a reliable estimate.

The response of the beam has almost vanished at the end of each block (1 s), so a rectangular window can be used without significant leakage.

```julia
#| results: hide
H1, _, coh = tfestimate(reshape(force_meas, 1, :), acc_meas, bs, rect, fs = fs)

# Exact accelerances for comparison
H_exact = solve(ModalFRFProblem(ωn, ξ, freq, Φ_acc, Φ_hit), quantity = Acceleration(), progress = false).u
```

```julia
fig = Figure(size = (700, 700))
ax1 = Axis(fig[1, 1], ylabel = "Accelerance (dB, ref: 1 m/s²/N)", title = "Accelerometer at x = 0.5 m")
ax2 = Axis(fig[2, 1], ylabel = "Phase (°)", yticks = -180:90:180)
ax3 = Axis(fig[3, 1], xlabel = "Frequency (Hz)", ylabel = "Coherence")
lines!(ax1, freq, to_dB.(H1[2, 1, :]), label = "Estimated H₁")
lines!(ax1, freq, to_dB.(H_exact[2, 1, :]), linestyle = :dash, label = "Exact")
lines!(ax2, freq, rad2deg.(angle.(H1[2, 1, :])))
lines!(ax2, freq, rad2deg.(angle.(H_exact[2, 1, :])), linestyle = :dash)
lines!(ax3, freq, coh[2, 1, :])
for ax in (ax1, ax2, ax3)
    xlims!(ax, 0., 1000.)
end
ylims!(ax3, 0., 1.05)
axislegend(ax1, position = :rb)
rowsize!(fig.layout, 3, Relative(0.2))
fig
```

The estimated FRF closely follows the exact one, in amplitude and in phase. The phase of an accelerance jumps by -180° at each resonance and by +180° at each anti-resonance. The coherence drops at the anti-resonances, where the response is weak and therefore dominated by noise: this is the typical signature of a good measurement.

Note that modes 2 and 4 (94 and 375 Hz) are missing from this FRF: mid-span is a #strong[node] of all the even modes of a simply supported beam. This is why a modal test always uses several measurement points.

= Step 6 -- Why averaging matters

Let us compare the estimates obtained with a single impact and with all ten impacts.

```julia
#| results: hide
using Statistics

band = 5. .< freq .< 1000.
function frf_error(H)
    ΔdB = to_dB.(H[:, 1, band]) .- to_dB.(H_exact[:, 1, band])
    return median(abs, ΔdB)
end

H1_single, _, coh_single = tfestimate(reshape(force_meas[1:bs], 1, :), acc_meas[:, 1:bs], bs, rect, fs = fs)
```

```julia
println("1 impact   → median error = ", round(frf_error(H1_single), digits = 2), " dB, mean coherence = ", round(mean(coh_single[:, 1, band]), digits = 3))
println("10 impacts → median error = ", round(frf_error(H1), digits = 2), " dB, mean coherence = ", round(mean(coh[:, 1, band]), digits = 3))
```

#warning(title: [Pitfall])[
With a single block, the coherence is #strong[identically equal to 1], whatever the quality of the measurement: it carries no information. The coherence only becomes meaningful when several blocks are averaged. In practice, 5 to 10 impacts are a good starting point.
]

= Step 7 -- Impact testing windows

Towards the end of each block, the response has almost vanished and the acceleration signal is mostly noise. Impact testing therefore commonly relies on two dedicated windows:

- a #strong[force window] on the input, equal to 1 during the impact and 0 afterwards, which removes the noise recorded on the force channel between impacts;
- an #strong[exponential window] on the output, which attenuates the end of the block, where the signal-to-noise ratio is poor. It also forces the response to vanish at the end of the block, which is the classical remedy when the block is too short to let the response decay (leakage).

`tfestimate` accepts a different window for the input and for the output. Following Fladung and Rost, the exponential decay of the force window is set equal to that of the exponential window.

```julia
#| results: hide
ε = 0.05 # Value of the exponential windows at the end of the block
win_force(N) = force(N, 0.01, ε) # Force window: 1 % of the block, then zero
win_exp(N) = exponential(N, ε)

H1_w, _, coh_w = tfestimate(reshape(force_meas, 1, :), acc_meas, bs, win_force, win_exp, fs = fs)
```

```julia
println("Rectangular windows    → median error = ", round(frf_error(H1), digits = 2), " dB, mean coherence = ", round(mean(coh[:, 1, band]), digits = 3))
println("Force + exponential    → median error = ", round(frf_error(H1_w), digits = 2), " dB, mean coherence = ", round(mean(coh_w[:, 1, band]), digits = 3))
```

The windows improve the coherence, but they are not free. Multiplying the response by $e^(- t\/tau)$ is equivalent to measuring a #strong[more damped structure]: each mode receives an additional damping ratio
$
xi_n^(upright("add")) = 1/(tau thin omega_n),#h(2em) upright("with") quad tau = T_(upright("block"))/ln(1\/epsilon) .
$
The natural frequencies are not affected, but the identified damping ratios must be corrected. Let us check this by identifying the modes (see the #link("ema_workflow.html")[EMA tutorial]) from both estimates.

#note[
For a modal system, the free response of a given mode $n$ is proportional to $e^(- xi_n omega_n t)$. Multiplying it by an exponential window $e^(- t\/tau)$ is equivalent to measuring a system with a damping ratio $tilde(xi)_n = xi_n + 1\/(tau omega_n)$. We can therefore correct the identified damping ratios by subtracting $xi_n^(upright("add")) = 1\/(tau omega_n)$.
]

```julia
#| results: typst
function identify(H)
    stab = stabilization(EMAProblem(H, collect(freq), quantity = Acceleration(), frange = [5., 1000.]), 20, LSCF())
    p = stab.poles[end]
    return poles2modal(p[.!isnan.(p)])
end

fn_r, ξn_r = identify(H1)
fn_w, ξn_w = identify(H1_w)

τ = (bs - 1)/fs/log(1/ε)
ξn_add = 1 ./ (τ*2π*fn_w)

data = hcat(string.(eachindex(fn_w)),round.(100ξn_r, digits = 2), round.(100ξn_w, digits = 2),
            round.(100(ξn_w .- ξn_add), digits = 2))

pretty_table(
    data,
    column_labels = ["Mode", "ξ rect (%)", "ξ windowed (%)", "ξ windowed, corrected (%)"],
    alignment = :c
)
```

After correction, the damping ratios are recovered (exact value: 1 %), except for the first mode. For this mode, the added damping (about 2 %) is larger than the physical one, so that the corrected value is very sensitive to small estimation errors.

#tip(title: [Rule of thumb])[
Use the mildest exponential window that does the job (the largest `ε`), and always correct the identified damping ratios. If the block is long enough for the response to decay, the exponential window is not needed.
]

= Summary

A virtual impact hammer test follows these steps:

+ Choose the hammer tip (`Hammer`) so that the excited frequency band covers the frequency range of interest.
+ Simulate several impacts of random amplitude and compute the responses (`ForcedModalTimeProblem`).
+ Add measurement noise to the force and to the responses (`agwn`, with `rst = false` to get independent noise sequences).
+ Estimate the FRFs and the coherence with the $H_1$ estimator (`tfestimate`), averaging several blocks: with a single block, the coherence is meaningless.
+ If needed, apply a force window on the input and an exponential window on the output, and correct the identified damping ratios for the damping added by the exponential window.

#strong[Next step]: these FRFs are exactly the input of an experimental modal analysis. See #link("ema_workflow.html")[Experimental modal analysis].

#strong[Reference pages]: #link("../models/excitation.html")[Excitation models], #link("../models/noise.html")[Noise models], #link("../solvers/modal_time_solvers.html")[Modal time solvers], #link("../signal_processing/index.html")[Signal processing].
