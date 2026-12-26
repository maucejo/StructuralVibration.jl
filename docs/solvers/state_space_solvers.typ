#import "/_lib/ui.typ": *
#show: page.with(
  title: [State-space solvers],
  summary: "Time and frequency responses of state-space models.",
)
#metadata((title: "State-space solvers", summary: "Time and frequency responses of state-space models.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

= Time-domain solvers

For solving time-domain problems, the `StructuralVibration.jl` package provides two different approach. The first one consist in solving the problem using the discrete-time state equation (see #link("../models/index.html#state-space-representation")[Mechanical solvers - Section 3.2] for details). In this case, three discretization methods are available, selected by passing the corresponding struct to `solve`: Zero-Order Hold (`ZOH()`, default), First-Order Hold (`FOH()`) and Band-Limited Hold (`BLH()`). The discrete-time model itself can be obtained with `c2d`, which also accepts a fourth order Runge-Kutta discretization (`RK4()`). When the problem is built from the system matrices (`StateSpaceTimeProblem(K, M, C, F, (x0, v0), t)`) or from modal information (`StateSpaceTimeProblem(ωn, ξn, ϕn, F, (q0, q̇0), t)`), the schemes of the Newmark family (`GeneralizedAlpha()`, `HHT()`, `WBZ()`, `Newmark()`, `MidPoint()`, `FoxGoodwin()`, `LinearAcceleration()`) are also available. The discrete-time model is then directly obtained from the second-order model (see `ss_model` and `ss_modal_model`).

The second approach is to solve the problem using the continuous-time state equation. In this case, the user can build a continuous state-space model and solve it using #link("https://diffeq.sciml.ai/stable/")[DifferentialEquations.jl] to take advantage of one of its numerous solvers or use the Fourth order Runge-Kutta scheme implemented in the package.

== API

#strong[Data type]

#api("StateSpaceTimeProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc StateSpaceTimeProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::StateSpaceTimeProblem))
```

```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::StateSpaceTimeProblem, alg::StructuralVibration.NewmarkFamily))
```
]

== Example

=== Free response

```julia
#| results: hide
using LinearAlgebra

# Structural parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

ω, Φ = eigenmode(K, M)
C = modal_damping_matrix(M, ω, ξ, Φ)

# Time vector
t = 0.:1e-2:30.

# State-space model
css = ss_model(K, M, C)

# Force
F_free = zeros(2, length(t))

# Initial conditions
x0 = [0.2, 0.1]
v0 = zeros(2)
u0 = [x0; v0]

# Problem definition
prob_free = StateSpaceTimeProblem(css, F_free, u0, t)
x_free_zoh = solve(prob_free).u
x_free_foh = solve(prob_free, FOH()).u
x_free_blh = solve(prob_free, BLH()).u
x_free_rk = solve(prob_free, RK4()).u

prob_free_modal =  FreeModalTimeProblem(K, M, ξ, (x0, v0), t)
x_free_modal = solve(prob_free_modal).u
```

```julia
#| echo: false
fig = Figure(size = (600, 600))
ax_1 = Axis(fig[1, 1], ylabel = "Displacement (m)", title = "Free response")
ax_2 = Axis(fig[2, 1], xlabel = "Time (s)", ylabel = "Displacement (m)")
lines!(ax_1, t, x_free_zoh[1, :], label = "x₁ - ZOH")
lines!(ax_1, t, x_free_foh[1, :], label = "x₁ - FOH", linestyle = :dash)
lines!(ax_1, t, x_free_blh[1, :], label = "x₁ - BLH", linestyle = :dashdot)
lines!(ax_1, t, x_free_rk[1, :], label = "x₁ - RK4", linestyle = :dashdotdot)
lines!(ax_1, t, x_free_modal[1, :], label = "x₁ - Modal", linestyle = :dot)
xlims!(ax_1, minimum(t), maximum(t))

lines!(ax_2, t, x_free_zoh[2, :], label = "x₂ - ZOH")
lines!(ax_2, t, x_free_foh[2, :], label = "x₂ - FOH", linestyle = :dash)
lines!(ax_2, t, x_free_blh[2, :], label = "x₁ - BLH", linestyle = :dashdot)
lines!(ax_2, t, x_free_rk[2, :], label = "x₂ - RK4", linestyle = :dashdotdot)
lines!(ax_2, t, x_free_modal[2, :], label = "x₂ - Modal", linestyle = :dot)

xlims!(ax_2, minimum(t), maximum(t))

Legend(fig[:, 2], ax_1)

display(fig);
```

=== Forced response

```julia
#| results: hide
using LinearAlgebra

# Structural parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

ω, Φ = eigenmode(K, M)
C = modal_damping_matrix(M, ω, ξ, Φ)

# Time vector
t = 0.:1e-2:30.

# State-space model
css = ss_model(K, M, C)

F0 = 10.
tstart = 2.
duration = 5.
haversine = HaverSine(F0, tstart, duration)
F0 = excitation(haversine, t)
F = zeros(2, length(t))
F[1, :] .= F0

# Initial conditions
x0 = zeros(2)
v0 = zeros(2)
u0 = [x0; v0]

# Problem definition
prob_forced = StateSpaceTimeProblem(css, F, u0, t)
x_forced_zoh = solve(prob_forced).u
x_forced_foh = solve(prob_forced, FOH()).u
x_forced_blh = solve(prob_forced, BLH()).u
x_forced_rk = solve(prob_forced, RK4()).u

# Problem definition from the system matrices - Newmark-family schemes
prob_forced_nm = StateSpaceTimeProblem(K, M, C, F, (x0, v0), t)
x_forced_ga = solve(prob_forced_nm, GeneralizedAlpha()).u

prob_forced_modal = ForcedModalTimeProblem(K, M, ξ, F, (x0, v0), t)
x_forced_modal = solve(prob_forced_modal).u
```

```julia
#| echo: false
fig_forced = Figure(size = (600, 600))
ax_forced_1 = Axis(fig_forced[1, 1], ylabel = "Displacement (m)", title = "Forced response")
ax_forced_2 = Axis(fig_forced[2, 1], xlabel = "Time (s)", ylabel = "Displacement (m)")
lines!(ax_forced_1, t, x_forced_zoh[1, :], label = "x₁ - ZOH")
lines!(ax_forced_1, t, x_forced_foh[1, :], label = "x₁ - FOH", linestyle = :dash)
lines!(ax_forced_1, t, x_forced_blh[1, :], label = "x₁ - BLH", linestyle = :dashdot)
lines!(ax_forced_1, t, x_forced_rk[1, :], label = "x₁ - RK4", linestyle = :dashdotdot)
lines!(ax_forced_1, t, x_forced_ga[1, :], label = "x₁ - Gen. α", linestyle = :dot)
lines!(ax_forced_1, t, x_forced_modal[1, :], label = "x₁ - Modal", linestyle = :dot)
xlims!(ax_forced_1, minimum(t), maximum(t))

lines!(ax_forced_2, t, x_forced_zoh[2, :], label = "x₂ - ZOH")
lines!(ax_forced_2, t, x_forced_foh[2, :], label = "x₂ - FOH", linestyle = :dash)
lines!(ax_forced_2, t, x_forced_blh[2, :], label = "x₁ - BLH", linestyle = :dashdot)
lines!(ax_forced_2, t, x_forced_rk[2, :], label = "x₂ - RK4", linestyle = :dashdotdot)
lines!(ax_forced_2, t, x_forced_ga[2, :], label = "x₂ - Gen. α", linestyle = :dot)
lines!(ax_forced_2, t, x_forced_modal[2, :], label = "x₂ - Modal", linestyle = :dot)
xlims!(ax_forced_2, minimum(t), maximum(t))

Legend(fig_forced[:, 2], ax_forced_1)

display(fig_forced);
```

= Frequency-domain solvers

The frequency-domain solvers are based on the state-space representation of the system, which includes both the state equation and the output equation. It is given that:
$
cases(
  dot(bm(z))(t) & = bm(A)_c bm(z)(t) + bm(B)_c bm(u)(t),
  bm(y)(t) & = bm(C)_c bm(z)(t) + bm(D)_c bm(u)(t)),
$
where:

- $bm(z)(t)$: State vector
- $bm(u)(t)$: Input vector
- $bm(y)(t)$: Output vector
- $bm(A)_c$: System matrix
- $bm(B)_c$: Input matrix
- $bm(C)_c$: Observation matrix
- $bm(D)_c$: Direct feedthrough matrix

It is also possible to express the state-space system. To this end, the state-space representation is transformed into modal coordinates, i.e., $bm(z) = bm(Psi) bm(q)$, where $bm(Psi)$ is the matrix of eigenvectors of the system matrix $bm(A)_c$. The modal state-space representation is given by:
$
cases(
  dot(bm(q))(t) & = bm(Lambda) bm(q)(t) + bm(B)_m bm(u)(t),
  bm(y)(t) & = bm(C)_m bm(q)(t) + bm(D)_m bm(u)(t)),
$
where:

- $bm(q)(t)$: Modal state vector
- $Lambda = upright("diag")(lambda_1,lambda_1^(*),dots.h,lambda_N,lambda_N^(*))$: Eigenvalues matrix
- $bm(B)_m = bm(Psi)^(- 1) bm(B)_c$: Modal input matrix
- $bm(C)_m = bm(C)_c bm(Psi)$: Modal observation matrix
- $bm(D)_m = bm(D)_c$: Modal direct feedthrough matrix

Finally

== Frequency Response Function

The Frequency Response Function (FRF) is a complex function that describes the steady-state response of a system to a sinusoidal input. The FRF is defined as the ratio of the output to the input in the frequency domain. From the state-space representation, the transfer function of the system at a given angular frequency $omega$ can be obtained in a straightforward manner and is given by:
$
bm(H)(omega) = bm(C)_c (j omega bm(I) - bm(A)_c)^(- 1) bm(B)_c + bm(D)_c,
$
or equivalently from the modes of the system:
$
bm(H)(omega) = bm(C)_m (j omega bm(I) - bm(Lambda))^(- 1) bm(B)_m + bm(D)_m .
$

Finally, it should be noted that the FRF can be computed for a given set of response dofs and a given set of excitation dofs by introducing the appropriate selection matrices $bm(S)_o$ and $bm(S)_e$. In this case, the FRF is given by:
$
bm(H)_(o e)(omega) = bm(S)_o bm(H)(omega)bm(S)_e .
$

#note[
- For the admittance : $bm(C)_c = [bm(I), space bm(0)]$ and $bm(D)_c = bm(0)$.
- For the mobility : $bm(C)_c =[bm(0), space bm(I)]$ and $bm(D)_c = bm(0)$.
- For the accelerance, $bm(C)_c = bm(A)_c[m : "end",:]$ and $bm(D)_c = bm(B)_c\[m : "end",:]$ with $m = N\/2$ (this corresponds to a rewrite of the equation of motion).
]

=== API

#strong[Data types]

#api("StateSpaceFRFProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc StateSpaceFRFProblem)
```
]

#api("StateSpaceModalFRFProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc StateSpaceModalFRFProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::StateSpaceFRFProblem))
```
]

=== Example

```julia
#| results: hide
using LinearAlgebra

# Structural parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

ω, Φ = eigenmode(K, M)
C = modal_damping_matrix(M, ω, ξ, Φ)

# State-space model
css = ss_model(K, M, C)

# Frequency vector
freq = 0.01:0.001:1.

# Problem definition - Case 1 - Direct
prob_frf = StateSpaceFRFProblem(css, freq)
H_direct = solve(prob_frf).u

# Problem definition - Case 2 - Modal
prob_frf_modal = StateSpaceModalFRFProblem(css, freq)
H_modal = solve(prob_frf_modal).u
```

```julia
#| echo: false
fig_frf = Figure()
ax_frf11 = Axis(fig_frf[1, 1], ylabel = "FRF (dB)", title = "H₁₁")
ax_frf12 = Axis(fig_frf[1, 2], title = "H₁₂")
ax_frf21 = Axis(fig_frf[2, 1], xlabel = "Frequency (Hz)", ylabel = "FRF (dB)", title = "H₂₁")
ax_frf22 = Axis(fig_frf[2, 2], xlabel = "Frequency (Hz)", title = "H₂₂")

lines!(ax_frf11, freq, 20log10.(abs.(H_direct[1, 1, :])), label = "Direct")
lines!(ax_frf11, freq, 20log10.(abs.(H_modal[1, 1, :])), label = "Modal", linestyle = :dash)
xlims!(ax_frf11, minimum(freq), maximum(freq))
axislegend(ax_frf11, position = :rt, backgroundcolor = (:white, 0.5))

lines!(ax_frf12, freq, 20log10.(abs.(H_direct[1, 2, :])), label = "Direct")
lines!(ax_frf12, freq, 20log10.(abs.(H_modal[1, 2, :])), label = "Modal", linestyle = :dash)
xlims!(ax_frf12, minimum(freq), maximum(freq))

lines!(ax_frf21, freq, 20log10.(abs.(H_direct[2, 1, :])), label = "Direct")
lines!(ax_frf21, freq, 20log10.(abs.(H_modal[2, 1, :])), label = "Modal", linestyle = :dash)
xlims!(ax_frf21, minimum(freq), maximum(freq))

lines!(ax_frf22, freq, 20log10.(abs.(H_direct[2, 2, :])), label = "Direct")
lines!(ax_frf22, freq, 20log10.(abs.(H_modal[2, 2, :])), label = "Modal", linestyle = :dash)
xlims!(ax_frf22, minimum(freq), maximum(freq))

display(fig_frf);
```

== Response spectrum

Similarly to the FRF, the response spectrum is a complex function that describes the steady-state response of a system to a sinusoidal input. From the state-space representation, the response spectrum of the system at a given angular frequency $omega$ is given by:
$
bm(y)(omega) = [bm(C)_c (j omega bm(I) - bm(A)_c)^(- 1) bm(B)_c + bm(D)_c] bm(u)(omega),
$
or equivalently from the modes of the system:
$
bm(y)(omega) = [bm(C)_m (j omega bm(I) - bm(Lambda) )^(- 1) bm(B)_m + bm(D)_m] bm(u)(omega).
$

=== API

#api("StateSpaceFreqProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc StateSpaceFreqProblem)
```
]

#api("StateSpaceModalFreqProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc StateSpaceModalFreqProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::StateSpaceFreqProblem))
```
]

=== Example

```julia
#| results: hide
using LinearAlgebra

# Structural parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

ω, Φ = eigenmode(K, M)
C = modal_damping_matrix(M, ω, ξ, Φ)

# State-space model
css = ss_model(K, M, C)

# Frequency vector
freq = 0.01:0.001:1.

# Force matrix
F = zeros(2, length(freq))
F[1, :] .= 10.

# Problem definition - Case 1 - Direct
prob_freq = StateSpaceFreqProblem(css, F, freq)
y_freq = solve(prob_freq).u

# Problem definition - Case 2 - Modal
prob_freq_modal = StateSpaceModalFreqProblem(css, F, freq)
y_freq_modal = solve(prob_freq_modal).u
```

```julia
#| echo: false
fig_y = Figure()
ax_y1 = Axis(fig_y[1, 1], ylabel = "Displacement (dB)")
ax_y2 = Axis(fig_y[2, 1], xlabel = "Frequency (Hz)", ylabel = "Displacement (dB)")

lines!(ax_y1, freq, 20log10.(abs.(y_freq[1, :])), label = "y₁ - Direct")
lines!(ax_y1, freq, 20log10.(abs.(y_freq_modal[1, :])), label = "y₁ - Modal", linestyle = :dash)
xlims!(ax_y1, minimum(freq), maximum(freq))
axislegend(ax_y1, position = :rt, backgroundcolor = (:white, 0.5))

lines!(ax_y2, freq, 20log10.(abs.(y_freq[2, :])), label = "y₂ - Direct")
lines!(ax_y2, freq, 20log10.(abs.(y_freq_modal[2, :])), label = "y₂ - Modal", linestyle = :dash)
xlims!(ax_y2, minimum(freq), maximum(freq))
axislegend(ax_y2, position = :rt, backgroundcolor = (:white, 0.5))

display(fig_y);
```
