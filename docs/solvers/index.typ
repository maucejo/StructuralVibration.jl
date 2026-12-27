#import "/_lib/ui.typ": *
#show: page.with(
  title: [Sdof solvers],
  summary: "Free, harmonic and arbitrary responses of single-degree-of-freedom systems.",
)
#metadata((title: "Sdof solvers", summary: "Free, harmonic and arbitrary responses of single-degree-of-freedom systems.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

= Time domain solvers

The package provides a set of solvers to compute the time response of a single-degree-of-freedom (sdof) system.

== Free response

The free response of a sdof system is the response of the system when it is subjected to initial conditions only. This means that the displacement of the mass is solution of the following ordinary differential equation:
$
cases(
  dot.double(x)(t) + 2 xi omega_0 dot(x)(t) + omega_0^2 x(t) = 0,
  x(0) = x_0,
  dot(x)(0) = v_0
).
$

Depending on the value of the damping ratio $xi$ and $omega_0 > 0$, the system can have 4 different types of free response:

- an undamped motion when $xi = 0$. In this case, the free response is:
  $
  x(t) = x_0 cos omega_0 t + v_0 / omega_0 sin omega_0 t
  $

- an underdamped motion when $0 < xi < 1$. In this case, the free response is:
  $
  x(t) = [x_0 cos Omega_0 t + frac(v_0 + xi Omega_0 x_0, Omega_0) sin Omega_0 t] e^(- xi omega_0 t)
  $
  where $Omega_0 = omega_0 sqrt(1 - xi^2)$.

- a critically damped motion when $xi = 1$. In this case, the free response is:
  $
  x(t) = [x_0 + ( v_0 + omega_0 x_0 ) t] e^(- omega_0 t)
  $

- an overdamped motion when $xi > 1$. In this case, the free response is:
  $
  x(t) = [x_0 upright("cosh") ( beta t ) + frac(v_0 + xi omega_0 x_0, beta) upright("sinh") beta t] e^(- xi omega_0 t),
  $
  where $beta = omega_0 sqrt(xi^2 - 1)$.

Finally, if $omega = 0$, the mass is free from constraints and the free response is:
$
x(t) = x_0 + v_0 t .
$

=== API

#strong[Data type]

#api("SdofFreeTimeProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc SdofFreeTimeProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::SdofFreeTimeProblem))
```
]

=== Example

```julia
#| results: hide
# Structural parameters
m = 1.
f0 = 1.

# Time vector
t = 0.:0.01:10.

# Initial conditions
u0 = [1., -2.]

# Undamped system
sdof_nd = Sdof(m, f0, 0.)
prob_nd = SdofFreeTimeProblem(sdof_nd, u0, t)
x_nd = solve(prob_nd).u

# Underdamped system
sdof_ud = Sdof(m, f0, 0.1)
prob_ud = SdofFreeTimeProblem(sdof_ud, u0, t)
x_ud = solve(prob_ud).u

# Critically damped system
sdof_cd = Sdof(m, f0, 1.)
prob_cd = SdofFreeTimeProblem(sdof_cd, u0, t)
x_cd = solve(prob_cd).u

# Overdamped system
sdof_od = Sdof(m, f0, 1.2)
prob_od = SdofFreeTimeProblem(sdof_od, u0, t)
x_od = solve(prob_od).u;
```

```julia
#| echo: false
xmin, xmax = extrema([x_nd; x_ud; x_cd; x_od])

fig = Figure()
ax = Axis(fig[1, 1], ylabel="Displacement (m)", title = "Undamped system")
lines!(ax, t, x_nd)
xlims!(ax, minimum(t), maximum(t))
ylims!(ax, xmin, xmax)

ax1 = Axis(fig[1, 2], title = "Underdamped system")
lines!(ax1, t, x_ud)
xlims!(ax1, minimum(t), maximum(t))
ylims!(ax1, xmin, xmax)

ax2 = Axis(fig[2, 1], xlabel="Time (s)", ylabel="Displacement (m)", title = "Critically damped system")
lines!(ax2, t, x_cd)
xlims!(ax2, minimum(t), maximum(t))
ylims!(ax2, xmin, xmax)

ax3 = Axis(fig[2, 2], xlabel="Time (s)", title = "Overdamped system")
lines!(ax3, t, x_od)
xlims!(ax3, minimum(t), maximum(t))
ylims!(ax3, xmin, xmax)

display(fig);
```

== Forced response

The forced response of a sdof system is the response of the system is the solution of the following ordinary differential equation:
$
cases(
dot.double(x)(t) + 2 xi omega_0 dot(x)(t) + omega_0^2 x(t) = ("rhs"(t))/m,
x(0) = x_0,
dot(x)(0) = v_0,
),
$
where $"rhs"(t)$ is the right-hand side of the equation and its expression depends on the type of excitation:
$
"rhs"(t) = cases(f(t) & " for an external force excitation", m omega_0^2 x_b (t) + 2 xi omega_0 m dot(x)_b (t) & " for a base excitation").
$

Finally, the solution of the forced response is expressed as the sum of two terms, since:
$
x(t) = x_h (t) + x_p (t),
$
where $x_h (t)$ is the homogeneous solution of the equation and $x_p (t)$ is the particular solution of the equation.

=== Harmonic excitation

When the excitation is harmonic, the resolution process is the following:

+ Compute the particular solution of the equation. The particular solution is a harmonic function of the same frequency as the excitation.

+ Express the general solution of the homogeneous equation.

+ Compute the remaining constants using the initial conditions. These constants depends on $x_p (0)$ and $dot(x)_p (0)$.

==== API

#strong[Data type]

#api("SdofHarmonicTimeProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc SdofHarmonicTimeProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::SdofHarmonicTimeProblem))
```
]

==== Example

```julia
#| results: hide
# Structural parameters
m = 1.
f0 = 1.
ξ = 0.1

# Instantiation of the Sdof object
sdof = Sdof(m, f0, ξ)

# Harmonic excitation - Force amplitude + excitation frequency
F0 = 10.
f = 2.

# Instantiation of the problem
t = 0.:0.01:10.
u0 = [1., -2.]
prob = SdofHarmonicTimeProblem(sdof, u0, t, F0, f, ExternalForce())

# Solve the problem
x_harmo = solve(prob).u
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Time (s)", ylabel = "Displacement (m)", title = "Harmonic excitation")
lines!(ax, t, x_harmo)
xlims!(ax, minimum(t), maximum(t))

display(fig);
```

=== Arbitrary excitation

For an arbitrary excitation, the solution is given by:
$
x(t) = x_(upright("free"))(t) + integral_0^top "rhs"(t - tau)h(tau)d tau,
$
where $x_(upright("free"))(t)$ is the free response of the system and $h(t)$ is the impulse response of the system.

==== API

#strong[Data type]

#api("SdofForcedTimeProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc SdofForcedTimeProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::SdofForcedTimeProblem))
```
]

==== Example

```julia
# Structural parameters
m = 1.
f0 = 1.
ξ = 0.1

# Instantiation of the Sdof object
sdof = Sdof(m, f0, ξ)

# Haversine excitation signal
F0 = 10.
tstart = 0.5
duration = 2.
haversine = HaverSine(F0, tstart, duration)

t = 0.:0.01:10.
F = excitation(haversine, t)

# Instantiation of the problem
u0 = [1, -2]
prob = SdofForcedTimeProblem(sdof, u0, t, F, ExternalForce())

# Solve the problem
x_arb_filt = solve(prob, FiltDuhamel()).u
x_arb_interp = solve(prob, InterpDuhamel()).u
x_arb_conv = solve(prob, ConvDuhamel()).u;
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Time (s)", ylabel = "Displacement (m)", title = "Arbitrary excitation - Haversine")
lines!(ax, t, x_arb_filt, label = "Filtering")
lines!(ax, t, x_arb_interp, linestyle = :dash, label = "Interp. + Quad.")
lines!(ax, t, x_arb_conv, linestyle = :dashdot , label = "Convolution")
axislegend(ax, position = :rt,
           backgroundcolor = (:white, 0.5))
xlims!(ax, minimum(t), maximum(t))

display(fig);
```

== Additional functions

=== Impulse response

The impulse response of a sdof system is the response of the system when it is subjected to an impulse excitation. The impulse response is the solution of the following ordinary differential equation:
$
dot.double(h)(t) + 2 xi omega_0 dot(h)(t) + omega_0^2 h(t) = (delta(t))/ m.
$

It can be shown that the impulse response can be computed by solving the following problem:
$
cases(
  dot.double(h)(t) + 2 xi omega_0 dot(h)(t) + omega_0^2 h(t) = 0 & forall t > 0,
  h(t) = 0 & "at" t = 0,
  dot(h)(t) = 1 / m & "at" t = 0) .
$

#api("impulse_response")[
```julia
#| echo: false
#| results: typst
apidoc(@doc impulse_response(sdof, t))
```
]

```julia
#| results: hide
# Structural parameters
m = 1.
f0 = 1.
ξ = 0.1

t = 0.:0.01:10.

# Instantiation of the Sdof object
sdof = Sdof(m, f0, ξ)

h = impulse_response(sdof, t)
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1], xlabel ="Time (s)", ylabel = "Impulse response", title = "Impulse response")
lines!(ax, t, h)
xlims!(ax, minimum(t), maximum(t))

display(fig);
```

=== Shock response spectrum

The shock response spectrum (SRS) is a graph of the peak acceleration response of a sdof system subjected to a base acceleration with respect to the frequency. The SRS is computed by solving the following problem:
$
dot.double(z)(t) + 2 xi omega_0 dot(z)(t) + omega_0^2 z(t) = -dot.double(x)_b (t),
$
where $z(t) = x(t) - x_b (t)$ is the relative displacement of the system with respect to the base.

To compute the SRS, the following steps are performed at a given frequency $f$:

+ Instantiate a Sdof type

  ```julia
  #| eval: false
  sdof = Sdof(1., f, ξ)
  ```

+ Compute the time response of the relative displacement $z(t)$ due to a base acceleration for $z(0) = 0$ and $dot(z)(0) = 0$.

+ Compute the acceleration $dot.double(x)(t)$ of the system:
  $
  x(t) = -2 xi omega_0 dot(z)(t) - omega_0^2 z(t)
  $

+ Extract the primary or secondary part of the acceleration (i.e.~until or after the end of the excitation signal).

+ Compute either:

  - The peak acceleration of the system such that:
    $
    "SRS"(f) = max (abs(dot.double(x)(t)))
    $

  - The maximum positive acceleration of the system such that:
    $
    "SRS"(f) = max(max(dot.double(x)(t), 0))
    $

  - The maximum negative acceleration of the system such that:
    $
    "SRS"(f) = max(max(-dot.double(x)(t), 0))
    $

Several algorithms are available to compute the SRS:

- `BasicSRS()`: the SRS is computed by following the steps mentioned above. It is not the most efficient algorithm but it is the most versatile.
- `RecursiveIntSRS()`: the SRS is computed using a recursive integration algorithm.
- `RecursiveFiltSRS()`: the SRS is computed using a recursive filtering algorithm.
- `SmallwoodSRS()` (default): the SRS is computed using the Smallwood algorithm.

For the last three algorithms, more details and references can be found #link("https://fr.mathworks.com/help/signal/ug/practical-introduction-to-shock-waveform-and-shock-response-spectrum.html")[Mathworks - Introduction to SRS]

#api("srs")[
```julia
#| echo: false
#| results: typst
apidoc(@doc srs)
```
]

```julia
#| results: hide
# Definition of the base acceleration
t = 0.:1e-5:0.5
base_acc = HalfSine(10., 0., 1e-3)

# Compute the SRS
f = 50.:25:1e3
srs_basic = srs(base_acc, f, t, BasicSRS())
srs_rec_int = srs(base_acc, f, t, RecursiveIntSRS())
srs_rec_filt = srs(base_acc, f, t, RecursiveFiltSRS())
srs_smallwood = srs(base_acc, f, t, SmallwoodSRS())
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1], xlabel="Frequency (Hz)", ylabel="SRS", title = "Shock response spectrum")
lines!(ax, f, srs_basic, label = "Basic")
lines!(ax, f, srs_rec_filt, label = "Recursive filtering")
lines!(ax, f, srs_rec_int, label = "Recursive integration")
lines!(ax, f, srs_smallwood, label = "Smallwood")
axislegend(ax, position = :rb, backgroundcolor = (:white, 0.5),)
xlims!(ax, minimum(f), maximum(f))

display(fig);
```

= Frequency domain solvers

The package provides solvers for computing the Frequency Response Function (FRF) and the response spectrum of a sdof system.

== Frequency Response Function

The Frequency Response Function (FRF) of a sdof system is the ratio of the steady-state response $X(omega)$ of the system to an external excitation $F(omega)$ or an external base motion $X_b (omega)$. The FRF is computed from the following equation:
$
H(omega) = cases(
  display(1/(m(omega_0^2 - omega^2 + 2 j xi omega omega_0))) & "for a force excitation",
  display((omega_0^2 + 2 j xi omega omega_0)/(omega_0^2 - omega^2 + 2 j xi omega omega_0)) & "for a base excitation"),
$
where $j$ is the imaginary unit.

=== API

#strong[Data type]

#api("SdofFRFProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc SdofFRFProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::SdofFRFProblem))
```
]

=== Example

```julia
#| results: hide
# Structural parameters
m = 1.
f0 = 10.
ξ = 0.01

# Instantiation of the Sdof object
sdof = Sdof(m, f0, ξ)

# Definition of the frequency range
f = 1.:0.1:30.

# Instantiation of the problem - Force excitation
prob = SdofFRFProblem(sdof, f)

# Solve the problem
H = solve(prob).u
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1], xlabel="Frequency (Hz)", ylabel = "FRF (m/N)", title = "Frequency Response Function")
lines!(ax, f, abs.(H))
xlims!(ax, minimum(f), maximum(f))

display(fig);
```

== Response spectrum

The response spectrum of a sdof system is the frequency response of the system to an external force $F(omega)$ or a base motion $X_b (omega)$ with respect to the frequency. The response spectrum $Y(omega)$ is computed from the following equation:
$
Y(omega) = cases(
  display((F(omega))/(m(omega_0^2 - omega^2 + 2 j xi omega omega_0))) & "for a force excitation",
  display(((omega_0^2 + 2 j xi omega omega_0)X_b (omega))/(omega_0^2 - omega^2 + 2 j xi omega omega_0)) & "for a base excitation") .
$

=== API

#strong[Data type]

#api("SdofFRFProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc SdofFrequencyProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::SdofFRFProblem))
```
]

=== Example

```julia
#| results: hide
# Structural parameters
m = 1.
f0 = 10.
ξ = 0.01

# Instantiation of the Sdof object
sdof = Sdof(m, f0, ξ)

# Definition of the frequency range
f = 1.:0.1:30.

# Instantiation of the problem - Force excitation
F = fill(10., length(f))
prob = SdofFrequencyProblem(sdof, f, F)

# Solve the problem
y = solve(prob).u
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1], xlabel="Frequency (Hz)", ylabel = "Displacement (m)", title = "Response spectrum")
lines!(ax, f, abs.(y))
xlims!(ax, minimum(f), maximum(f))

display(fig);
```
