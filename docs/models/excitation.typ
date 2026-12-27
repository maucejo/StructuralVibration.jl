#import "/_lib/ui.typ": *
#show: page.with(
  title: [Excitation models],
  summary: "Impacts, sweeps, sines, pulses and random signals to excite your models.",
)
#metadata((title: "Excitation models", summary: "Impacts, sweeps, sines, pulses and random signals to excite your models.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

= Available models

To define an excitation, two steps must be followed:

+ Initialize an excitation type:

  ```julia
  #| eval: false
  exc_type = MyExcitation(params...)
  ```

+ Compute the excitation signal corresponding to the given excitation type over a given duration `t` (See #link(<sec-exc-api>)[`excitation` function] for details):

  ```julia
  #| eval: false
  F = excitation(exc_type, t)
  ```

== Rectangular signal

The rectangular signal is defined by the following equation:
$
F(t) = cases(delim: "{", F_0 & upright("if ") t in\[t_(upright("start"))\,t_(upright("start")) + T\], 0 & upright("otherwise")),
$
where $F_0$ is the amplitude of the signal, $t_(upright("start"))$ is the start time of the signal, and $T$ is the duration of the signal.

#api("Rectangle")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Rectangle)
```
]

```julia
#| results: hide
# Time parameters
Δt = 1e-3
t = 0.:Δt:10.

# Excitation parameters
F0 = 1.
tstart = 2.5
duration = 5.

# Initialize Rectangle type
rect = Rectangle(F0, tstart, duration)

# Compute the excitation
F_rect = excitation(rect, t)
```

```julia
#| echo: false
fig_rect = Figure()
ax_rect = Axis(fig_rect[1, 1], xlabel = "Time (s)", ylabel = "Excitation signal", title = "Rectangle")
lines!(ax_rect, t, F_rect)
xlims!(ax_rect, t[1], t[end])

display(fig_rect);
```

== Triangle signal

The triangle signal is defined by the following equation:
$
F(t) = cases(delim: "{", frac(2 F_0, T) (t - t_(upright("start"))) & upright("if ") t in\[t_(upright("start"))\,t_m\], F_0 - frac(2 F_0, T)(t - t_m) & upright("if ") t in\[t_m\,t_(upright("start")) + T\], 0 & upright("otherwise")),
$
where $F_0$ is the amplitude of the signal, $t_(upright("start"))$ is the start time of the signal, $T$ is the duration of the signal and $t_m = t_(upright("start")) + T\/2$ is the time at which the signal reaches its maximum value.

#api("Triangle")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Triangle)
```
]

```julia
#| results: hide
# Time parameters
Δt = 1e-3
t = 0.:Δt:10.

# Excitation parameters
F0 = 1.
tstart = 2.5
duration = 5.

# Initialize Triangle type
tri = Triangle(F0, tstart, duration)

# Compute the excitation
F_tri = excitation(tri, t)
```

```julia
#| echo: false
fig_tri = Figure()
ax_tri = Axis(fig_tri[1, 1], xlabel = "Time (s)", ylabel = "Excitation signal", title = "Triangle")
lines!(ax_tri, t, F_tri)
xlims!(ax_tri, t[1], t[end])

display(fig_tri);
```

== Hammer impact

The hammer impact signal is supposed to have the shape of a Gamma distribution
$
F(t) = cases(delim: "{", F_0 (frac(t_h, p theta))^p upright("exp") (- t_h / theta + p)\, & upright("if ") t gt.eq t_(upright("start")), 0\, & upright("otherwise")),
$
where $F_0$ is the amplitude of the signal, $t_h = t - t_(upright("start"))$ is the time since the impact, $p$ is the shape parameter, and $theta$ is the scale parameter.

#api("Hammer")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Hammer)
```
]

```julia
#| results: hide
# Time parameters
Δt = 1e-5
t = 0.:Δt:0.05

# Excitation parameters
F0 = 1.
tstart = 0.01
k = 9.7
θ = 6e-4

# Initialize Hammer type
hammer = Hammer(F0, tstart, k, θ)

# Compute the excitation
F_hammer = excitation(hammer, t)
```

```julia
#| echo: false
fig_hammer = Figure()
ax_hammer = Axis(fig_hammer[1, 1], xlabel = "Time (s)", ylabel = "Excitation signal", title = "Hammer")
lines!(ax_hammer, t, F_hammer)
xlims!(ax_hammer, t[1], t[end])

display(fig_hammer);
```

== Smooth rectangular signal

The smooth rectangular signal (custom Tukey window) is defined by the following equation:
$
F(t) = cases(delim: "{", F_0 / 2 [1 - cos (frac(2 pi(t - t_(upright("start"))), alpha T))] & upright("if ") t in\[t_(upright("start"))\,t_(upright("start")) + t_(upright("rise"))\], F_0 & upright("if ") t in\[t_(upright("start")) + t_(upright("rise"))\,t_(upright("start")) + t_(upright("rise")) + T_(upright("rect"))\], F_0 / 2 [1 - cos (frac(2 pi(t - t_(upright("start")) - t_(upright("rise")) - T_(upright("rect"))), alpha T))] & upright("if ") t in\[t_(upright("start")) + t_(upright("rise")) + T_(upright("rect"))\,t_(upright("start")) + T\]),
$
where $F_0$ is the amplitude of the signal, $t_(upright("start"))$ is the start time of the signal, $T$ is the duration of the signal, $t_(upright("rise"))$ is the duration to reach $F_0$ and $alpha = frac(2 t_(upright("rise")), T)$ and $T_(upright("rect")) = T - 2 t_(upright("rise"))$ is the duration of the rectangular part of the signal.

#api("SmoothRect")[
```julia
#| echo: false
#| results: typst
apidoc(@doc SmoothRect)
```
]

```julia
#| results: hide
# Time parameters
Δt = 1e-3
t = 0.:Δt:10.

# Excitation parameters
F0 = 1.
tstart = 2.5
duration = 5.
trise = 1.

# Initialize SmoothRect type
srect = SmoothRect(F0, tstart, duration, trise)

# Compute the excitation
F_srect = excitation(srect, t)
```

```julia
#| echo: false
fig_srect = Figure()
ax_sret = Axis(fig_srect[1, 1], xlabel = "Time (s)", ylabel = "Excitation signal", title = "SmoothRect")
lines!(ax_sret, t, F_srect)
xlims!(ax_sret, t[1], t[end])

display(fig_srect);
```

== Sine signal

The sine signal is defined by the following equation:
$
F(t) = cases(delim: "{", F_0 sin (omega ( t - t_(upright("start")) ) + theta)\, & upright("if ") t in\[t_(upright("start"))\,t_(upright("start")) + T\], 0\, & upright("otherwise")),
$
where $F_0$ is the amplitude of the signal, $omega$ is the angular frequency of the signal, and $theta$ is the phase of the signal.

#details[Zero-end signal][
Sometimes it is necessary to have a signal that ends at zero. In this case, the duration of the signal must be adjusted to ensure that the signal ends at zero. To do so, one have to find the smallest integer $n$ such that at $t = t_(upright("start")) + T$:
$
sin(omega T + theta) = 0 arrow.r.double omega T + theta = 2 pi n arrow.r.double n = frac(omega T + theta, 2 pi) .
$

Once $n$ is found, the duration of the signal must be adjusted to:
$
T_(upright("new")) = frac(2 pi n - theta, omega) .
$
]

#api("SineWave")[
```julia
#| echo: false
#| results: typst
apidoc(@doc SineWave)
```
]

```julia
#| results: hide
# Time parameters
Δt = 1e-3
t = 0.:Δt:10.

# Excitation parameters
F0 = 1.
tstart = 2.5
duration = 5.
f = 2.

# Initialize HaverSine type
sine = SineWave(F0, tstart, duration, f, zero_end = true)

# Compute the excitation
F_sine = excitation(sine, t)
```

```julia
#| echo: false
fig_sine = Figure()
ax_sine = Axis(fig_sine[1, 1], xlabel = "Time (s)", ylabel = "Excitation signal", title = "SineWave")
lines!(ax_sine, t, F_sine)
xlims!(ax_sine, t[1], t[end])

display(fig_sine);
```

== Half-sine signal

The half-sine signal is defined by the following equation:
$
F(t) = cases(delim: "{", F_0 sin(frac(pi (t - t_(upright("start"))), T)) & upright("if ") t in\[t_(upright("start"))\,t_(upright("start")) + T\], 0 & upright("otherwise")),
$
where $F_0$ is the amplitude of the signal, $t_(upright("start"))$ is the start time of the signal, and $T$ is the duration of the signal.

#api("HalfSine")[
```julia
#| echo: false
#| results: typst
apidoc(@doc HalfSine)
```
]

```julia
#| results: hide
# Time parameters
Δt = 1e-3
t = 0.:Δt:10.

# Excitation parameters
F0 = 1.
tstart = 2.5
duration = 5.

# Initialize HalfSine type
hsine = HalfSine(F0, tstart, duration)

# Compute the excitation
F_hsine = excitation(hsine, t)
```

```julia
#| echo: false
fig_hsine = Figure()
ax_hsine = Axis(fig_hsine[1, 1], xlabel = "Time (s)", ylabel = "Excitation signal", title = "HalfSine")
lines!(ax_hsine, t, F_hsine)
xlims!(ax_hsine, t[1], t[end])

display(fig_hsine);
```

== Haversine signal

The haversine (or versed sine) signal is defined by the following equation:
$
F(t) = cases(delim: "{", F_0 / 2 (1 - cos(frac(2 pi (t - t_(upright("start"))), T))) & upright("if ") t in\[t_(upright("start"))\,t_(upright("start")) + T\], 0 & upright("otherwise")),
$
where $F_0$ is the amplitude of the signal, $t_(upright("start"))$ is the start time of the signal, and $T$ is the duration of the signal.

#api("HaverSine")[
```julia
#| echo: false
#| results: typst
apidoc(@doc HaverSine)
```
]

```julia
#| results: hide
# Time parameters
Δt = 1e-3
t = 0.:Δt:10.

# Excitation parameters
F0 = 1.
tstart = 2.5
duration = 5.

# Initialize HaverSine type
haversine = HaverSine(F0, tstart, duration)

# Compute the excitation
F_haversine = excitation(haversine, t)
```

```julia
#| echo: false
fig_haversine = Figure()
ax_haversine = Axis(fig_haversine[1, 1], xlabel = "Time (s)", ylabel = "Excitation signal", title = "HaverSine")
lines!(ax_haversine, t, F_haversine)
xlims!(ax_haversine, t[1], t[end])

display(fig_haversine);
```

== Swept sine

The swept sine signal is defined by the following equation:
$
F(t) = cases(delim: "{", F_0 sin(theta(t)) & upright("if ") t in\[t_(upright("start"))\,t_(upright("start")) + T\], 0 & upright("otherwise")),
$
where $F_0$ is the amplitude of the signal, $t_(upright("start"))$ is the start time of the signal, $T$ is the duration of the signal and $theta(t)$ is the instantaneous phase.

The instantaneous phase is given by:
$
theta(t) = theta_0 + 2 pi integral_0^top f(tau)d tau,
$
where $f(tau)$ is the instantaneous frequency of the signal at time $tau$ and $theta_0$ is the initial phase (set to 0 here).

In this package, three possible types of swept sine signals are available:

- Linear swept sine:
  $
  f(t) = f_(upright("start")) + beta(t - t_(upright("start")))arrow.r.double theta(t) = 2 pi (f_(upright("start")) ( t - t_(upright("start")) ) + frac(beta (t - t_(upright("start")))^2, 2)),
  $
  where:

  - $beta = frac(f_(upright("end")) - f_(upright("start")), T)$
  - $f_(upright("start"))$: Initial frequency of the signal at $t_(upright("start"))$
  - $f_(upright("end"))$: Final frequency of the signal at $t_(upright("start")) + T$

- Quadratic swept sine:
  $
  f(t) = f_(upright("start")) + beta (t - t_(upright("start")))^2 arrow.r.double theta(t) = 2 pi (f_(upright("start")) ( t - t_(upright("start")) ) + frac(beta (t - t_(upright("start")))^3, 3)),
  $
  where $beta = frac(f_(upright("end")) - f_(upright("start")), T^2)$.

- Logarithmic swept sine:
  $
  f(t) = f_(upright("start")) beta^(t - t_(upright("start"))) arrow.r.double theta(t) = frac(2 pi f_(upright("start")), log(beta)) (beta^(t - t_(upright("start"))) - 1),
  $
  where $beta = (f_(upright("end")) / f_(upright("start")))^(1\/T)$.

#details[Zero-end signal][
Similarly to the sine signal, the duration of the signal must be adjusted to ensure that the signal ends at zero. To do so, one have to find the smallest integer $n$ such that at $t = t_(upright("start")) + T$:
$
theta(t) = 2 pi n .
$

In doing so, we have for:

- Linear swept sine:
  $
  n =(f_(upright("start")) + f_(upright("end")))T / 2 arrow.r.double T_(upright("new")) = frac(2 n, f_(upright("start")) + f_(upright("end"))) .
  $

- Quadratic swept sine:
  $
  n =(2 f_(upright("start")) + f_(upright("end")))T / 3 arrow.r.double T_(upright("new")) = frac(3 n, 2 f_(upright("start")) + f_(upright("end"))) .
  $

- Logarithmic swept sine:
  $
  n = frac(f_(upright("end")) - f_(upright("start")), log(f_(upright("end"))\/f_(upright("start")))) T arrow.r.double T_(upright("new")) = frac(n log(f_(upright("end"))\/f_(upright("start"))), f_(upright("end")) - f_(upright("start"))) .
  $
]

#api("SweptSine")[
```julia
#| echo: false
#| results: typst
apidoc(@doc SweptSine)
```
]

```julia
#| results: hide
# Time parameters
Δt = 1e-3
t = 0.:Δt:10.

# Excitation parameters
F0 = 1.
tstart = 2.5
duration = 5.
fstart = 1.
fend = 6.
type_swept = :lin

# Initialize SweptSine type
chirp = SweptSine(F0, tstart, duration, fstart, fend, type_swept, zero_end = true)

# Compute the excitation
F_chirp = excitation(chirp, t)
```

```julia
#| echo: false
fig_chirp = Figure()
ax_chirp = Axis(fig_chirp[1, 1], xlabel = "Time (s)", ylabel = "Excitation signal", title = "SweptSine")
lines!(ax_chirp, t, F_chirp)
xlims!(ax_chirp, t[1], t[end])

display(fig_chirp);
```

== Gaussian pulse

The Gaussian pulse signal is defined by the following equation:
$
F(t) = cases(delim: "{", F_0 exp (- frac(t_p^2, 2 sigma^2)) cos(2 pi f_c t_p)\, & upright("if ") t gt.eq t_(upright("start")), 0\, & upright("otherwise")),
$
where $F_0$ is the amplitude of the signal, $t_(upright("start"))$ is the start time of the signal, $sigma$ is the standard deviation of the signal, and $f_c$ is the carrier frequency. Here $t_p = t - t_(upright("start")) - T\/2$ so that the Gaussian pulse reaches its maximum value at $t = t_(upright("start")) + T\/2$.

#details[Variance calibration][
The design of the Gaussian pulse assumes that it tends to zero when $t = t_(upright("start")) + T$. This requirement implies that the standard deviation $sigma$ must be chosen such that the Gaussian pulse is zero at $t = t_(upright("start")) + T$. This condition can only be satisfied within some precision. More precisely, the idea is to find the quantile $n$ such that $T = n sigma$. Consequently, if we assume that $F(t_(upright("start")) + T) = 10^(- p)$ (with $p$ a given precision), we have:
$
n = 2 sqrt(2(p log 10 + log F_0)) arrow.r.double sigma = T / n .
$
]

#api("GaussianPulse")[
```julia
#| echo: false
#| results: typst
apidoc(@doc GaussianPulse)
```
]

```julia
#| results: hide
# Time parameters
Δt = 1e-3
t = 0.:Δt:10.

# Excitation parameters
F0 = 1.
tstart = 2.5
duration = 5.
fc = 2.

# Initialize GaussianPulse type
gpulse = GaussianPulse(F0, tstart, duration, fc)

# Compute the excitation
F_gpulse = excitation(gpulse, t)
```

```julia
#| echo: false
fig_gpulse = Figure()
ax_gpulse = Axis(fig_gpulse[1, 1], xlabel = "Time (s)", ylabel = "Excitation signal", title = "Gaussian Pulse")
lines!(ax_gpulse, t, F_gpulse)
xlims!(ax_gpulse, t[1], t[end])

display(fig_gpulse);
```

== Colored noise <sec-colored-noise>

Colored noise is a random signal that has a power spectral density that is not (necessarily) flat over a given frequency range. In practice, colored noise is also refered to as "power-law noise" since its power spectral density is proportional to $f^(- alpha)$ ($f$: frequency) and its spectrum is proportional to $f^(- alpha\/2)$.

In this package, five types of colored noise are available:

- White noise: $alpha = 0$
- Pink noise: $alpha = 1$
- Blue noise: $alpha = - 1$
- Brown noise: $alpha = 2$
- Purple noise: $alpha = - 2$

The general procedure to generate a colored noise signal is as follows:

+ Generate a white noise signal and compute its FFT
+ Multiply the FFT by $f^(- alpha\/2)$ to obtain the colored noise
+ Compute the inverse FFT to obtain the colored noise signal

Additional steps can be added such as:

- Normalization: Ensure that the colored noise has the desired variance and preserves the energy of the white noise

- Filtering: Obtain a band-limited colored noise

#api("ColoredNoise")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ColoredNoise)
```
]

```julia
#| results: hide
using FFTW

# Time parameters
Δt = 1e-4
t = 0.:Δt:10.
nt = length(t)
fs = 1/Δt

# Excitation parameters
F0 = 1.
tstart = 0.
duration = 10.
σ = 1.

# Initialize ColoredNoise type
exc_white = ColoredNoise(F0, tstart, duration, σ, color = :white)
exc_pink = ColoredNoise(F0, tstart, duration, σ, color = :pink)
exc_blue = ColoredNoise(F0, tstart, duration, σ, color = :blue)
exc_brown = ColoredNoise(F0, tstart, duration, σ, color = :brown)
exc_purple = ColoredNoise(F0, tstart, duration, σ, color = :purple)

# Compute the spectrum of the colored noise
freq = rfftfreq(nt, fs)
S_white = rfft(excitation(exc_white, t))
S_pink = rfft(excitation(exc_pink, t))
S_blue = rfft(excitation(exc_blue, t))
S_brown = rfft(excitation(exc_brown, t))
S_purple = rfft(excitation(exc_purple, t))
```

```julia
#| echo: false
fig_noise = Figure(size = (700, 450))
ax_noise = Axis(fig_noise[1, 1], xscale = log10, yscale = log10, xlabel = "Frequency (Hz)", ylabel = "Amplitude (dB)", title = "Colored noise")
lines!(ax_noise, freq, abs.(S_white), label = "White noise")
lines!(ax_noise, freq, abs.(S_pink), label = "Pink noise")
lines!(ax_noise, freq, abs.(S_blue), label = "Blue noise")
lines!(ax_noise, freq, abs.(S_brown), label = "Brown noise")
lines!(ax_noise, freq, abs.(S_purple), label = "Purple noise")
axislegend(ax_noise, position = :ct,
           backgroundcolor = (:white, 0.5),
           orientation = :horizontal)

display(fig_noise);
```

= `excitation` function <sec-exc-api>

#api("excitation")[
```julia
#| echo: false
#| results: typst
apidoc(@doc excitation(type::Rectangle, t))
```
]

