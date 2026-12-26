#import "/_lib/ui.typ": *
#show: page.with(
  title: [Noise models],
  summary: "Add realistic measurement noise to simulated signals.",
)
#metadata((title: "Noise models", summary: "Add realistic measurement noise to simulated signals.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

In real-world applications, the noise is always present in the measured data. The noise can be due to various reasons such as the sensor noise, the environmental noise, the quantization noise, etc. The noise can be modeled as a random process. The package implements various type of noise in order to cover a wide range of practical situations.

= Additive Gaussian White noise

When a signal, real or complex, $x$ is corrupted by an additive Gaussian white noise $n$, the measured signal $y$ can be written as:
$
y = x + n
$
where $n tilde.op cal(N)(n\|0,sigma^2)$

#api("agwn")[
```julia
#| echo: false
#| results: typst
apidoc(@doc agwn)
```
]

```julia
#| results: hide
# Noiseless signal
Δt = 1e-4
t = 0:Δt:1
x = sin.(2π*5*t)

# Signal to noise ratio
snr_dB = 25.

# Noisy signal
y = agwn(x, snr_dB)
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1],
          xlabel = "Time (s)",
          ylabel = "Signal",
          title = "Additive Gaussian White Noise")
nsig = lines!(ax, t, y, color = :red)
osig = lines!(ax, t, x, linewidth = 2)
xlims!(ax, 0, 1)
Legend(fig[1, 2], [osig, nsig], ["Original signal", "Noisy signal"])
display(fig);
```

= Additive Colored noise

When a signal, real or complex, $x$ is corrupted by an additive colored noise $n$, the measured signal $y$ can be written as:
$
y = x + n,
$
where $n$ is a colored noise defined as in #link("../models/excitation.html#sec-colored-noise")[Excitation models - Colored noise].

#api("acn - Real signal")[
```julia
#| echo: false
#| results: typst
apidoc(@doc acn(x::VecOrMat{Real}, snr_dB::Real, fs::Real, color::Symbol))
```
]

#api("acn - Complex signal")[
```julia
#| echo: false
#| results: typst
apidoc(@doc acn(x::VecOrMat{Complex}, snr_dB::Real, freq::AbstractVector, color::Symbol))
```
]

```julia
#| results: hide
# Noiseless signal
Δt = 1e-4
fs = 1/Δt
t = 0:Δt:1
x = sin.(2π*5*t)

# Signal to noise ratio
snr_dB = 25.

# Noisy signal
y = acn(x, snr_dB, fs, :blue)
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1],
          xlabel = "Time (s)",
          ylabel = "Signal",
          title = "Additive Colored Noise")
nsig = lines!(ax, t, y, color = :red)
osig = lines!(ax, t, x, linewidth = 2)
xlims!(ax, 0, 1)
Legend(fig[1, 2], [osig, nsig], ["Original signal", "Noisy signal"])
display(fig);
```

= Multiplicative Gaussian White noise

When a signal, real or complex, $x$ is corrupted by a multiplicative Gaussian white noise $n$, the measured signal $y$ can be written as:
$
y =(1 + n)x
$

#api("mgwn")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mgwn)
```
]

```julia
#| results: hide
# Noiseless signal
Δt = 1e-4
t = 0:Δt:1
x = sin.(2π*5*t)

# Signal to noise ratio
snr_dB = 25.

# Noisy signal
y = mgwn(x, snr_dB)
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1],
          xlabel = "Time (s)",
          ylabel = "Signal",
          title = "Multiplicative Gaussian White Noise")
nsig = lines!(ax, t, y, color = :red)
osig = lines!(ax, t, x, linewidth = 2)
xlims!(ax, 0, 1)
Legend(fig[1, 2], [osig, nsig], ["Original signal", "Noisy signal"])
display(fig);
```

= Mixed noise

When a signal, real or complex, $x$ is corrupted by a mixed noise $n$, the measured signal $y$ can be written as:
$
y =(1 + n_m)x + n_a
$
where $n_m$ is a multiplicative Gaussian white noise and $n_a$ is an additive Gaussian white noise.

#api("mixed_noise")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mixed_noise)
```
]

```julia
#| results: hide
# Noiseless signal
Δt = 1e-4
t = 0:Δt:1
x = sin.(2π*5*t)

# Signal to noise ratio
snr_dB = 25.

# Noisy signal
y = mixed_noise(x, snr_dB)
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1],
          xlabel = "Time (s)",
          ylabel = "Signal",
          title = "Mixed Noise")
nsig = lines!(ax, t, y, color = :red)
osig = lines!(ax, t, x, linewidth = 2)
xlims!(ax, 0, 1)
Legend(fig[1, 2], [osig, nsig], ["Original signal", "Noisy signal"])
display(fig);
```
