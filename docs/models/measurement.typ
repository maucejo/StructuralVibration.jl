#import "/_lib/ui.typ": *
#show: page.with(
  title: [Measurement chain],
  summary: "Simulate the sensors, the anti-aliasing filter, the synchronization errors and the converter of a real test.",
)
#metadata((title: "Measurement chain", summary: "Simulate the sensors, the anti-aliasing filter, the synchronization errors and the converter of a real test.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

The #link("noise.html")[noise models] are sufficient to test the robustness of a method to random errors. However, real measurements are also affected by the sensors and by the acquisition system: calibration errors, limited bandwidth, aliasing, saturation, quantization, or poor synchronization of the channels. Most of these errors are not random, and are not reduced by averaging. The function `acquire` simulates the complete measurement chain.

= Principle

The physical signals, simulated with a high sampling rate, are successively modified by the following elements.

+ #strong[Sensor.] The frequency response of the sensor, relative to its nominal sensitivity, is:
  $
  H_s (f) = (1 + epsilon) thin (j f)/(f_"min" + j f) thin 1/(1 - (f/f_"res")^2 + 2 j xi_"res" f/f_"res"),
  $
  where $epsilon$ is the calibration error, $f_"min"$ the cut-off frequency of the high-pass filter of an IEPE sensor, and $f_"res"$ and $xi_"res"$ the frequency and the damping ratio of its resonance. The signal is then limited to the measurement range, and a white noise, defined by its amplitude spectral density, is added.

+ #strong[Anti-aliasing filter.] The default filter represents that of a delta-sigma converter: it does not modify the signals up to $f_s\/2.56$, and suppresses all the components that would be folded back into this band.

+ #strong[Sampling.] The actual sampling instants of a channel are:
  $
  t_k = k/(f_s (1 + epsilon_c)) - tau + delta_k,
  $
  where $epsilon_c$ is the relative error of the clock, $tau$ the delay of the channel and $delta_k$ a random error (jitter). The recorded signals are associated with the nominal instants $k\/f_s$. The physical signals are computed at the instants $t_k$ by a band-limited interpolation.

+ #strong[Converter.] The voltage is limited to the full scale $plus.minus V_"max"$, and rounded to a multiple of the quantization step $q = 2 V_"max"\/2^N$ for a converter of $N$ bits. The error is approximately a white noise of variance $q^2\/12$. For a sine wave using the full scale, the signal-to-noise ratio is thus $6.02 N + 1.76$ dB.

Finally, the voltages are divided by the nominal sensitivities of the sensors.

= API

#api("acquire")[
```julia
#| echo: false
#| results: typst
apidoc(@doc acquire)
```
]

#api("Sensor")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Sensor)
```
]

#api("AcquisitionSystem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc AcquisitionSystem)
```
]

#api("AcquiredSignals")[
```julia
#| echo: false
#| results: typst
apidoc(@doc AcquiredSignals)
```
]

#api("LinearPhaseFilter")[
```julia
#| echo: false
#| results: typst
apidoc(@doc LinearPhaseFilter)
```
]

#api("ButterworthFilter")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ButterworthFilter)
```
]

#api("NoFilter")[
```julia
#| echo: false
#| results: typst
apidoc(@doc NoFilter)
```
]

= Example

A beam is excited by a shaker with a random force. The force and the acceleration of one point are simulated at 16384 Hz, whereas the acquisition system works at 2048 Hz. The modes are computed up to 2500 Hz, i.e.~above the Nyquist frequency of the acquisition system, in order to reproduce the aliasing.

```julia
#| results: hide
using Random
Random.seed!(1)

# Structure
beam = Beam(1., 3e-4, 2.5e-9, 2.1e11, 7850.)
ξ = 0.01
ωn, kn = modefreq(beam, 2500.)
ϕ_acc = modeshape(beam, kn, [0.35])     # Accelerometer
ϕ_exc = modeshape(beam, kn, [0.2])      # Shaker
nmodes = length(ωn)

# Physical signals
t = 0.:1/16384:60.
F = excitation(ColoredNoise(0., 0., t[end], 10., color = :white), t)
prob = ForcedModalTimeProblem(ωn, ϕ_acc, ξ*ones(nmodes), ϕ_exc'*F', (zeros(nmodes), zeros(nmodes)), t)
x = [F'; solve(prob).ddu]
```

The same sensors are connected to three acquisition systems: a correct one, a second one whose channels are not synchronized, the acceleration being delayed by 0.2 ms, and a third one without anti-aliasing filter.

```julia
#| results: hide
sensors = [Sensor(sensitivity = 0.02, fres = 20e3, noise = 1e-3),                 # Force sensor (V/N)
           Sensor(sensitivity = 0.01, fmin = 0.5, fres = 20e3, noise = 1e-3)]     # Accelerometer (V/(m/s²))

fs = 2048
systems = [
    "Correct" => AcquisitionSystem(fs, range = 5.),
    "Delay" => AcquisitionSystem(fs, range = 5., delay = [0., 2e-4]),
    "No filter" => AcquisitionSystem(fs, range = 5., filter = NoFilter())
]

frfs = map(systems) do (name, daq)
    data = acquire(x, t, sensors, daq)
    H, freq, coh = tfestimate(data.signals[1:1, :], data.signals[2:2, :], 4096, hanning, fs = fs, overlap = 0.5)
    (; name, H = H[1, 1, :], freq, coh = coh[1, 1, :], data.overload)
end

# Exact accelerance
freq = frfs[1].freq
Href = solve(ModalFRFProblem(ωn, ξ, freq, ϕ_acc, ϕ_exc), quantity = Acceleration()).u[1, 1, :]
```

```julia
#| echo: false
fig = Figure(size = (800, 750))
ax1 = Axis(fig[1, 1], ylabel = "Magnitude (dB)", title = "Estimated accelerance")
ax2 = Axis(fig[2, 1], ylabel = "Phase error (°)")
ax3 = Axis(fig[3, 1], xlabel = "Frequency (Hz)", ylabel = "Coherence")

idx = 10. .≤ freq .≤ 800.
f = freq[idx]
for (res, color) in zip(reverse(frfs), (:orange, :red, :blue))
    lines!(ax1, f, 20log10.(abs.(res.H[idx])), label = res.name; color)
    lines!(ax2, f, rad2deg.(angle.(res.H[idx]./Href[idx])); color)
    lines!(ax3, f, res.coh[idx]; color)
end
lines!(ax1, f, 20log10.(abs.(Href[idx])), color = :black, linestyle = :dash, label = "Exact")
for ax in (ax1, ax2, ax3)
    xlims!(ax, 10., 800.)
end
ylims!(ax2, -90., 90.)
Legend(fig[0, 1], ax1, orientation = :horizontal)
display(fig);
```

- With the correct system, the exact FRF is recovered in the analysis band.
- The delay $tau$ leads to a phase error equal to $-360 f tau$ degrees, i.e.~-58° at 800 Hz. The coherence remains close to 1: it #strong[does not detect] this error, which modifies the identified residues and mode shapes.
- Without anti-aliasing filter, the modes located above the Nyquist frequency are folded back into the analysis band. Here, the coherence decreases, since the force and the acceleration are both affected by the aliasing.

#tip[
The measured signals can be used by all the functions of the package. For instance, the influence of the measurement chain on the identified modal parameters is obtained with `EMAProblem(H, freq, quantity = Acceleration())`.
]
