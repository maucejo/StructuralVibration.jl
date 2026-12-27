#import "/_lib/ui.typ": *
#show: page.with(
  title: [Other processings],
  summary: "Detrending, differentiation and other everyday operations on signals.",
)
#metadata((title: "Other processings", summary: "Detrending, differentiation and other everyday operations on signals.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

Other signal processing methods are available in `StructuralVibration.jl`.

= Detrending

Detrending is the process of removing trends from a signal. This is useful when you want to analyze the fluctuations around a trend. The `detrend` function can be used to remove linear or polynomial trends from a signal.

== API

#api("detrend")[
```julia
#| echo: false
#| results: typst
apidoc(@doc detrend)
```
]

== Example

```julia
#| results: hide
# Signal 1
x1 = -0.5:0.01:0.5
y1 = @. sin(π*x1) + 0.25
y1_const = detrend(x1, y1, 0)
y1_lin = detrend(x1, y1, 1)

# Signal 2
x2 = 0:0.1:20
y2 = @. 3sin(x2) + x2
y2_const = detrend(x2, y2, 0)
y2_lin = detrend(x2, y2, 1)
```

```julia
#| echo: false
fig = Figure()
ax1 = Axis(fig[1, 1], ylabel = "signal", title = "sin(πt) + 0.25")
ax2 = Axis(fig[2, 1], xlabel = "x", ylabel = "signal", title = "3sin(x) + x")
hlines!(ax1, 0, color = :black, linewidth = 0.5)
vlines!(ax1, 0, color = :black, linewidth = 0.5)
lines!(ax1, x1, y1, label = "Original")
lines!(ax1, x1, y1_const, label = "Constant trend")
lines!(ax1, x1, y1_lin, label = "Linear trend")
xlims!(ax1, x1[1], x1[end])

hlines!(ax2, 0, color = :black, linewidth = 0.5)
lines!(ax2, x2, y2, label = "Original")
lines!(ax2, x2, y2_const, label = "Constant trend")
lines!(ax2, x2, y2_lin, label = "Linear trend")
xlims!(ax2, x2[1], x2[end])

Legend(fig[:, 2], ax1)

display(fig);
```

= Gradient

The gradient of a signal is the rate of change of the signal with respect to time. Julia has a lot of packages for computing the gradient of a signal. The `gradient` function in `StructuralVibration.jl` is a simple helper function built around the `gradient` function in `Interpolations.jl`.

== API

#api("gradient")[
```julia
#| echo: false
#| results: typst
apidoc(@doc gradient)
```
]

== Example

```julia
#| results: hide
# Signal
x = LinRange(0., 3π, 100)
y = sin.(x)

# True gradient
dy = cos.(x)

# Estimated gradient
dy_approx = gradient(y, x)
```

```julia
#| echo: false
fig1 = Figure()
ax1 = Axis(fig1[1, 1], xlabel = "x", ylabel = "signal")
lines!(ax1, x, dy, label = "cos(x)")
lines!(ax1, x, dy_approx, linestyle = :dash, label = "gradient")
xlims!(ax1, x[1], x[end])
axislegend(ax1, position = :rt)

display(fig1);
```

#note[
Being based on interpolation, `gradient` is not robust against noise. For robust gradient estimation, you can compute the gradient of the signal denoised by the `denoising` function by using one of the numerous Julia differentiation packages if the signal is smooth enough (at least class $C^2$). If the latter condition is not satisfied, you can for instance use #link("https://adrianhill.de/NoiseRobustDifferentiation.jl/stable/")[NoiseRobustDifferentiation.jl], which implements the Total variation regularized numerical differentiation method @chartrand2011.
]

= Amplitude of a signal

In vibration measurements, the amplitude of a signal $x(t)$ (displacement, velocity or acceleration) can be defined in different ways:

- #strong[Peak value]: $x_(p e a k) = max(\|x(t)\|)$. It is often used for short-duration phenomena (e.g.~shocks), but does not account for the time evolution of the vibration.

- #strong[Peak-to-peak value]: $x_(p - p) = max(x(t))- min(x(t))$. It is often used for displacement measurements, to be compared with a critical displacement.

- #strong[Root mean square (RMS) value]:
  $
  x_(R M S) = sqrt(1 / T integral_0^top x^2(t)thin d t)
  $
  It is related to the vibratory energy and accounts for the time evolution of the signal.

== API

#api("peak_value")[
```julia
#| echo: false
#| results: typst
apidoc(@doc peak_value)
```
]

#api("peak2peak")[
```julia
#| echo: false
#| results: typst
apidoc(@doc peak2peak)
```
]

#api("rms_value")[
```julia
#| echo: false
#| results: typst
apidoc(@doc rms_value)
```
]

== Example

```julia
#| eval: false
# Signal
fs = 1000
t = (0:fs - 1)/fs
x = @. 2sin(2π*5t) + 0.5

# Amplitudes
x_peak = peak_value(x)
x_pp = peak2peak(x)
x_rms = rms_value(x)

x_peak, x_pp, x_rms
```

= Phase unwrapping

The phase of a complex signal (FRF, spectrum, …) computed with `angle` is wrapped in the interval $(- pi,pi\]$, which leads to artificial jumps of $2 pi$. The `unwrap_phase` function removes these jumps to obtain a continuous phase.

#warning[
The unwrapping must always be performed in radians. Converting the phase to degrees #strong[before] unwrapping it leads to wrong results. To get the unwrapped phase in degrees, use the `deg = true` keyword argument.
]

== API

#api("unwrap_phase")[
```julia
#| echo: false
#| results: typst
apidoc(@doc unwrap_phase)
```
]

== Example

```julia
#| results: hide
# FRF of a delayed system
freq = 0:0.5:100
τ = 0.02
H = @. exp(-2im*π*freq*τ)

# Wrapped and unwrapped phases
ϕ_wrapped = rad2deg.(angle.(H))
ϕ_unwrapped = unwrap_phase(H, deg = true)
```

```julia
#| echo: false
fig_ϕ = Figure()
ax_ϕ = Axis(fig_ϕ[1, 1], xlabel = "Frequency (Hz)", ylabel = "Phase (deg)")
lines!(ax_ϕ, freq, ϕ_wrapped, label = "Wrapped")
lines!(ax_ϕ, freq, ϕ_unwrapped, label = "Unwrapped", linestyle = :dash)
axislegend(ax_ϕ, position = :lb)
xlims!(ax_ϕ, freq[1], freq[end])

display(fig_ϕ);
```

= Decibel conversion

The `to_dB` function converts a signal to decibels with respect to a reference value. Two cases must be distinguished:

- #strong[Amplitude (root-power) quantities] (displacement, velocity, acceleration, pressure, FRF, RMS values, …):
  $
  L = 20 log_10 (frac(\|X\|, X_(r e f)))
  $

- #strong[Power (energy) quantities] (squared amplitude, power, energy, PSD, autospectrum, …):
  $
  L = 10 log_10 (frac(\|X\|, X_(r e f)))
  $

In both cases, $X_(r e f)$ is expressed in the same unit as $X$. For a power quantity, the reference is therefore the square of the amplitude reference, so that both definitions lead to the same level.

Usual reference values can be obtained with the `ref_dB` function.

== API

#api("to_dB")[
```julia
#| echo: false
#| results: typst
apidoc(@doc to_dB)
```
]

#api("ref_dB")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ref_dB)
```
]

== Example

```julia
#| eval: false
# Acceleration amplitude of 1 mm/s² (ref = 1 µm/s²)
L_amp = to_dB(1e-3, 1e-6)

# Same quantity expressed as a power quantity (ref = (1 µm/s²)²)
L_pow = to_dB((1e-3)^2, (1e-6)^2, type = :power)

# Using the usual reference values
L_ref = to_dB(1e-3, ref_dB(:acceleration))

L_amp, L_pow, L_ref
```
