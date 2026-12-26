#import "/_lib/ui.typ": *
#show: page.with(
  title: [Modal time solvers],
  summary: "Time responses computed by modal superposition.",
)
#metadata((title: "Modal time solvers", summary: "Time responses computed by modal superposition.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

The aim of this section is to describe the modal time solvers available for solving Multi-degrees of freedom (Mdof) systems. To explain, the theoretical foundations of the proposed solvers, let's consider a Mdof system with $N$ degrees of freedom. The equation of motion of the system is given by:
$
bm(M) dot.double(bm(x))(t) + bm(C) dot(bm(x))(t) + bm(K) bm(x)(t) = bm(F)(t),
$
where $bm(M)$ is the mass matrix, $bm(C)$ is the damping matrix, $bm(K)$ is the stiffness matrix, $bm(x)(t)$ is the displacement vector, and $bm(F)(t)$ is the vector of external forces.

To solve the previous in the modal space, the solution $bm(x)(t)$ is expressed as:
$
bm(x)(t) = bm(Phi) bm(q)(t),
$
where $bm(Phi)$ is the matrix of the mode shapes and $bm(q)(t)$ is the vector of modal coordinates.

Substituting the previous expression in the equation of motion, premultiplying by $bm(Phi)^(sans(T))$, and using the orthogonality property of the mode shapes, one obtains a set of $N$ independent modal equations of motion given by:
$
dot.double(q)_n (t) + 2 xi_n omega_n dot(q)_n (t) + omega_n^2 q_n (t) = (f_n (t))/m_n,
$
where for the n-th mode, $q_n (t)$ is the generalized coordinate, $xi_n$ is the damping ratio, $omega_n$ is the natural angular frequency, $f_n (t)$ is the modal force, and $m_n$ is the modal mass.

It should be noticed that a modal equation of motion corresponds to the equation of motion of a Sdof system with mass $m_n$, damping ratio $xi_n$, natural angular frequency $omega_n$.

It results that computing the response of an Mdof system in the modal space is equivalent to solving $N$ independent Sdof systems.

#note[
In the following, only modal damping is considered. This means that:
$
bm(C)_n = bm(Phi)^(sans(T)) bm(C) bm(Phi) = "diag"(2 xi_1 omega_1,2 xi_2 omega_2,dots.h,2 xi_N omega_N).
$
]

= Free response

The free response of an MDOF system is the response of the system when there are no external forces acting on it. In this case, the modal equations of motion of the system is given by:
$
dot.double(q)_n (t) + 2 xi_n omega_n dot(q)_n (t) + omega_n^2 q_n (t)= 0
$

The solution of the previous equation can be found in #link("../solvers/index.html#free-response")[Sdof solvers - Section 1.1].

== API

#strong[Data type]

#api("FreeModalTimeProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc FreeModalTimeProblem)
```

#note[
Two possibilities are offered to the user to enter the structural properties of the system.

+ Provide the stiffness and mass matrices.
+ Provide the squared natural frequencies and (mass-normalized) mode shapes. This allows to use the modal information computed analytically for continuous systems or numerically for discrete systems.

In the latter case, the initial conditions must be expressed in the modal space.
]

]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::FreeModalTimeProblem))
```
]

== Example

```julia
#| results: hide
using LinearAlgebra

# System parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

# Time vector
t = 0.:1e-2:30.

# Initial conditions
x0 = [0.2, 0.1]
v0 = zeros(2)

# Problem definition - case 1 - Provide the stiffness and mass matrices
u0 = (x0, v0)
prob = FreeModalTimeProblem(K, M, ξ, u0, t)

# Problem definition - case 2 - Provide the squared natural frequencies and mode shapes
ωm, Φm = eigenmode(K, M)
x0m = Φm'*M*x0
v0m = Φm'*M*v0
u0m = (x0m, v0m)
prob_modal = FreeModalTimeProblem(ωm, Φm, ξ, u0m, t)

# Solution
x_free = solve(prob).u
x_free_modal = solve(prob_modal).u
```

```julia
#| echo: false
fig = Figure()
ax_1 = Axis(fig[1, 1], ylabel = "Displacement (m)", title = "Free response")
ax_2 = Axis(fig[2, 1], xlabel = "Time (s)", ylabel = "Displacement (m)")
lines!(ax_1, t, x_free[1, :], label = "x₁ - prob")
lines!(ax_1, t, x_free_modal[1, :], label = "x₁ - prob_modal", linestyle = :dash)
axislegend(ax_1, position = :rt,
           backgroundcolor = (:white, 0.5))
xlims!(ax_1, minimum(t), maximum(t))

lines!(ax_2, t, x_free[2, :], label = "x₂ - prob")
lines!(ax_2, t, x_free_modal[2, :], label = "x₂ - prob_modal", linestyle = :dash)
xlims!(ax_2, minimum(t), maximum(t))

display(fig);
```

= Forced response

The forced response of an Mdof system is the response of the system when external forces are acting on it. In this case, the modal equations of motion of the system is given by:
$
dot.double(q)_n (t) + 2 xi_n omega_n dot(q)_n (t) + omega_n^2 q_n (t) = (f_n (t))/m_n.
$

The solution of the previous equation can be found in #link("../solvers/index.html#forced-response")[Sdof solvers - Section 1.2].

== Harmonic excitation

=== API

#strong[Data type]

#api("HarmonicModalTimeProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc HarmonicModalTimeProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::HarmonicModalTimeProblem))
```
]

=== Example

```julia
#| results: hide
using LinearAlgebra

# System parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

# Time vector
t = 0.:1e-2:30.

# Initial conditions
x0 = [0., 1e-4]
v0 = zeros(2)
u0 = (x0, v0)

# Excitation parameters
F = [1., 2.]
freq = 0.5

# Problem definition - case 1 - Provide the stiffness and mass matrices
prob_harmo = HarmonicModalTimeProblem(K, M, ξ, F, 2π*freq, u0, t)

# Problem definition - case 2 - Provide the squared natural frequencies and mode shapes
ωm, Φm = eigenmode(K, M)
x0m = Φm'*M*x0
v0m = Φm'*M*v0
u0m = (x0m, v0m)
Lm = Φm'*F
prob_harmo_modal = HarmonicModalTimeProblem(ωm, Φm, ξ, Lm, 2π*freq, u0m, t)

# Solution
x_harmo = solve(prob_harmo).u
x_harmo_modal = solve(prob_harmo_modal).u
```

```julia
#| echo: false
fig_harmo = Figure()
ax_harmo_1 = Axis(fig_harmo[1, 1], ylabel = "Displacement (m)", title = "Harmonic excitation")
ax_harmo_2 = Axis(fig_harmo[2, 1], xlabel = "Time (s)", ylabel = "Displacement (m)")
lines!(ax_harmo_1, t, x_harmo[1, :], label = "x₁ - prob")
lines!(ax_harmo_1, t, x_harmo_modal[1, :], label = "x₁ - prob_modal", linestyle = :dash)
axislegend(ax_harmo_1, position = :rt,
           backgroundcolor = (:white, 0.5))
xlims!(ax_harmo_1, minimum(t), maximum(t))

lines!(ax_harmo_2, t, x_harmo[2, :], label = "x₂ - prob")
lines!(ax_harmo_2, t, x_harmo_modal[2, :], label = "x₂ - prob_modal", linestyle = :dash)
xlims!(ax_harmo_2, minimum(t), maximum(t))

display(fig_harmo);
```

== Arbitrary excitation

=== API

#strong[Data type]

#api("ForcedModalTimeProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ForcedModalTimeProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::ForcedModalTimeProblem))
```
]

=== Example

```julia
#| results: hide
using LinearAlgebra

# System parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

# Time vector
t = 0.:1e-2:30.

# Initial conditions
u0 = (zeros(2), zeros(2))

# Excitation parameters
F0 = 10.
tstart = 2.
duration = 5.
haversine = HaverSine(F0, tstart, duration)
F0 = excitation(haversine, t)
F = zeros(2, length(t))
F[1, :] .= F0

# Problem definition - case 1 - Provide the stiffness and mass matrices
prob_forced = ForcedModalTimeProblem(K, M, ξ, F, u0, t)

# Problem definition - case 2 - Provide the squared natural frequencies and mode shapes
ωm, Φm = eigenmode(K, M)
u0m = (zeros(2), zeros(2))
Lm = Φm'*F
prob_forced_modal = ForcedModalTimeProblem(ωm, Φm, ξ, Lm, u0m, t)

# Solution
x_forced = solve(prob_forced).u
x_forced_modal = solve(prob_forced_modal).u
```

```julia
#| echo: false
fig_forced = Figure()
ax_forced_1 = Axis(fig_forced[1, 1], ylabel = "Displacement (m)", title = "Harversine excitation")
ax_forced_2 = Axis(fig_forced[2, 1], xlabel = "Time (s)", ylabel = "Displacement (m)")
lines!(ax_forced_1, t, x_forced[1, :], label = "x₁ - prob")
lines!(ax_forced_1, t, x_forced_modal[1, :], label = "x₁ - prob_modal", linestyle = :dash)
axislegend(ax_forced_1, position = :rt,
           backgroundcolor = (:white, 0.5))
xlims!(ax_forced_1, minimum(t), maximum(t))

lines!(ax_forced_2, t, x_forced[2, :], label = "x₂ - prob")
lines!(ax_forced_2, t, x_forced_modal[2, :], label = "x₂ - prob_modal", linestyle = :dash)
xlims!(ax_forced_2, minimum(t), maximum(t))

display(fig_forced);
```

= Additional function - Impulse response matrix

The impulse response matrix of an Mdof system is obtained from the modal impulse response matrix. The modal impulse response matrix is given by:
$
bm(h)(t) = bold(Phi) mat(h_1(t), , , , ; #none, dots.down, , , ; #none, , h_n (t), , ; #none, , , dots.down, ; #none, , , , h_N (t)) space.thin bold(Phi)^top,
$
where $h_n (t)$ is the modal impulse response of the mode $n$ computed as in #link("../solvers/index.html#impulse-response")[Sdof solvers - Section 1.3].

#api("impulse_response")[
```julia
#| echo: false
#| results: typst
apidoc(@doc impulse_response(K, M, ξn, t, n = size(K, 1); ismodal = false))
```
]

```julia
using LinearAlgebra

# System parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

# Time vector
t = 0.:1e-2:30.

# Impulse response matrix
h = impulse_response(K, M, ξ, t).u;
```

```julia
#| echo: false
fig_h = Figure()
ax_h11 = Axis(fig_h[1, 1], ylabel = "Impulse response")
ax_h12 = Axis(fig_h[1, 2])
ax_h21 = Axis(fig_h[2, 1], xlabel = "Time (s)", ylabel = "Impulse response")
ax_h22 = Axis(fig_h[2, 2], xlabel = "Time (s)")
lines!(ax_h11, t, h[1, 1, :], label = "h₁₁")
xlims!(ax_h11, minimum(t), maximum(t))
axislegend(ax_h11, position = :rt,
           backgroundcolor = (:white, 0.5))

lines!(ax_h12, t, h[1, 2, :], label = "h₁₂")
xlims!(ax_h12, minimum(t), maximum(t))
axislegend(ax_h12, position = :rt,
           backgroundcolor = (:white, 0.5))

lines!(ax_h21, t, h[2, 1, :], label = "h₂₁")
xlims!(ax_h21, minimum(t), maximum(t))
axislegend(ax_h21, position = :rt,
           backgroundcolor = (:white, 0.5))

lines!(ax_h22, t, h[2, 2, :], label = "h₂₂")
xlims!(ax_h22, minimum(t), maximum(t))
axislegend(ax_h22, position = :rt,
           backgroundcolor = (:white, 0.5))

display(fig_h);
```
