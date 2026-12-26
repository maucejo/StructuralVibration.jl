#import "/_lib/ui.typ": *
#show: page.with(
  title: [Direct-time integration solvers],
  summary: "Time responses computed by direct integration of the equations of motion.",
)
#metadata((title: "Direct-time integration solvers", summary: "Time responses computed by direct integration of the equations of motion.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

Similarly to the previous section, the aim is to describe the direct time solvers available for solving Mdof systems. As a remainder, the equation of motion of the system is given by:
$
bm(M) dot.double(bm(x))(t) + bm(C) dot(bm(x))(t) + bm(K) bm(x)(t) = bm(F)(t)
$
where $bm(M)$ is the mass matrix, $bm(C)$ is the damping matrix, $bm(K)$ is the stiffness matrix, $bm(x)(t)$ is the displacement vector, and $bm(F)(t)$ is the vector of external forces.

Direct-time integration solvers are used to solve the previous equation in the time domain. In Julia #link("https://julialang.org")[#box(image("/images/julia.svg", height: 1em, alt: "logo"))], we have the option of using #link("https://docs.sciml.ai/DiffEqDocs/stable/")[DifferentialEquations.jl] which provides a wide range of solvers for solving differential equations.

The `StructuralVibration` package provides its own set of fixed-step linear second-order ODE solvers for pedagogical purposes and for the sake of completeness of the package. It should also be noted that some of the solvers implemented in the package are not available in #link("https://docs.sciml.ai/DiffEqDocs/stable/")[DiffentialEquations.jl]. This is the case of the solvers of the Newmark family, which are widely used in structural dynamics.

The solvers available in the `StructuralVibration` package are:

- Central difference method (CentralDiff)
- Fourth-order Runge-Kutta method (RK4)
- Newmark family solvers
  - Newmark-beta method (Newmark) @newmark1959
  - HHT method (HHT) @hilber1977
  - WBZ method (WBZ) @wood1980
  - Fox-Goodwin method (FoxGoodwin) @fox1949
  - Mid-Point rule (MidPoint) @geradin2015
  - Generalized-alpha method (GeneralizedAlpha) @chung1993

= API

#strong[Data types]

#api("DirectTimeProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc DirectTimeProblem)
```
]

#api("CentralDiff")[
```julia
#| echo: false
#| results: typst
apidoc(@doc CentralDiff)
```
]

#api("RK4")[
```julia
#| echo: false
#| results: typst
apidoc(@doc RK4)
```
]

#api("Newmark")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Newmark)
```
]

#api("HHT")[
```julia
#| echo: false
#| results: typst
apidoc(@doc HHT)
```
]

#api("WBZ")[
```julia
#| echo: false
#| results: typst
apidoc(@doc WBZ)
```
]

#api("FoxGoodwin")[
```julia
#| echo: false
#| results: typst
apidoc(@doc FoxGoodwin)
```
]

#api("MidPoint")[
```julia
#| echo: false
#| results: typst
apidoc(@doc MidPoint)
```
]

#api("GeneralizedAlpha")[
```julia
#| echo: false
#| results: typst
apidoc(@doc GeneralizedAlpha)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(prob::DirectTimeProblem, alg::CentralDiff))
```
]

= Free response

The free response of a 2-dofs system is obtained by setting the external forces to zero. In this condition, the motion of the system is initiated by non-zero initial conditions. In the following example, the response provided by the direct time solvers is compared with the solution obtained by the modal solver described in #link("../solvers/modal_time_solvers.html")[Modal time solvers - Section 1] for the purpose of cross-validation.

```julia
#| results: hide
using LinearAlgebra

# System parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

ω, Φ = eigenmode(K, M)
C = modal_damping_matrix(M, ω, ξ, Φ)

# Time vector
t = 0.:1e-2:30.

# Initial conditions
x0 = [0.2, 0.1]
v0 = zeros(2)
u0 = (x0, v0)

# External forces
F_free = zeros(2, length(t))

# Direct time problem
prob_free = DirectTimeProblem(K, M, C, F_free, u0, t)
x_free_gα = solve(prob_free).u
x_free_cd = solve(prob_free, CentralDiff()).u
x_free_rk = solve(prob_free, RK4()).u

# Modal time problem
prob_free_modal =  FreeModalTimeProblem(K, M, ξ, u0, t)
x_free_modal = solve(prob_free_modal).u
```

```julia
#| echo: false
fig = Figure(size = (600, 600))
ax_1 = Axis(fig[1, 1], ylabel = "Displacement (m)", title = "Free response")
ax_2 = Axis(fig[2, 1], xlabel = "Time (s)", ylabel = "Displacement (m)")
lines!(ax_1, t, x_free_gα[1, :], label = "x₁ - Generalized-α")
lines!(ax_1, t, x_free_cd[1, :], label = "x₁ - CentralDiff", linestyle = :dash)
lines!(ax_1, t, x_free_rk[1, :], label = "x₁ - RK4", linestyle = :dashdot)
lines!(ax_1, t, x_free_modal[1, :], label = "x₁ - Modal", linestyle = :dot)
xlims!(ax_1, minimum(t), maximum(t))

lines!(ax_2, t, x_free_gα[2, :], label = "x₂ - Generalized-α")
lines!(ax_2, t, x_free_cd[2, :], label = "x₂ - CentralDiff", linestyle = :dash)
lines!(ax_2, t, x_free_rk[2, :], label = "x₂ - RK4", linestyle = :dashdot)
lines!(ax_2, t, x_free_modal[2, :], label = "x₂ - Modal", linestyle = :dot)
xlims!(ax_2, minimum(t), maximum(t))

Legend(fig[:, 2], ax_1)

display(fig);
```

= Forced response

The forced response of a 2-dofs system is obtained by applying a haversine excitation to the first dof of the system. As in the previous section, the response provided by the direct time solvers is compared with the solution obtained by the modal solver described in #link("../solvers/modal_time_solvers.html")[Modal time solvers - Section 2] for the purpose of cross-validation.

```julia
#| results: hide
using LinearAlgebra

# System parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

ω, Φ = eigenmode(K, M)
C = modal_damping_matrix(M, ω, ξ, Φ)

# Time vector
t = 0.:1e-2:30.

# Initial conditions
x0 = zeros(2)
v0 = zeros(2)
u0 = (x0, v0)

# External forces
F0 = 10.
tstart = 2.
duration = 5.
haversine = HaverSine(F0, tstart, duration)
F0 = excitation(haversine, t)
F = zeros(2, length(t))
F[1, :] .= F0

# Direct time problem
prob_forced = DirectTimeProblem(K, M, C, F, u0, t)
x_forced_gα = solve(prob_forced).u
x_forced_cd = solve(prob_forced, CentralDiff()).u
x_forced_rk = solve(prob_forced, RK4()).u

# Modal time problem
prob_forced_modal = ForcedModalTimeProblem(K, M, ξ, F, u0, t)
x_forced_modal = solve(prob_forced_modal).u
```

```julia
#| echo: false
fig_forced = Figure(size = (600, 600))
ax_forced_1 = Axis(fig_forced[1, 1], ylabel = "Displacement (m)", title = "Forced response")
ax_forced_2 = Axis(fig_forced[2, 1], xlabel = "Time (s)", ylabel = "Displacement (m)")
lines!(ax_forced_1, t, x_forced_gα[1, :], label = "x₁ - Generalized-α")
lines!(ax_forced_1, t, x_forced_cd[1, :], label = "x₁ - CentralDiff", linestyle = :dash)
lines!(ax_forced_1, t, x_forced_rk[1, :], label = "x₁ - RK4", linestyle = :dashdot)
lines!(ax_forced_1, t, x_forced_modal[1, :], label = "x₁ - Modal", linestyle = :dot)
xlims!(ax_forced_1, minimum(t), maximum(t))

lines!(ax_forced_2, t, x_forced_gα[2, :], label = "x₂ - Generalized-α")
lines!(ax_forced_2, t, x_forced_cd[2, :], label = "x₂ - CentralDiff", linestyle = :dash)
lines!(ax_forced_2, t, x_forced_rk[2, :], label = "x₂ - RK4", linestyle = :dashdot)
lines!(ax_forced_2, t, x_forced_modal[2, :], label = "x₂ - Modal", linestyle = :dot)
xlims!(ax_forced_2, minimum(t), maximum(t))

Legend(fig_forced[:, 2], ax_forced_1)

display(fig_forced);
```

= DifferentialEquations.jl solvers

This section illustrates how to use the #link("https://docs.sciml.ai/DiffEqDocs/stable/")[DifferentialEquations.jl] solvers to solve problems discretized with the finite element method. The implementation is done using the `ODEProblem` from the `DifferentialEquations.jl` package.

== Data preparation

```julia
#| results: hide
L = 1.
b = 0.03
h = 0.01
S = b*h
I = b*h^3/12
E = 2.1e11
ρ = 7850.

# Initialization of the data types
beam = Beam(L, S, I, E, ρ)

# Mesh definition
oned_mesh = OneDMesh(beam, 0., 20, :SS)

# Construction of K and M
Kfe, Mfe = assembly(beam, oned_mesh)

# Application of the BCs
Kbc = apply_bc(Kfe, oned_mesh)
Mbc = apply_bc(Mfe, oned_mesh)
nddl = size(Kbc, 1)

# Calculation of the damping matrix
Cbc = rayleigh_damping_matrix(Kbc, Mbc, 1e-4, 5e-4)
```

== Problem solution

```julia
#| results: hide
# Time vector
t = 0.:1e-5:1.
nt = length(t)

# Initial conditions
x0 = 1e-3ones(nddl)
v0 = zeros(nddl)
u0 = (x0, v0)

# Direct time problem - Generalized-alpha method
prob = DirectTimeProblem(Kbc, Mbc, Cbc, u0, t)
u_gα = solve(prob).u
```

```julia
#| results: hide
#| echo: false

```

```julia
#| results: hide
# To avoid name conflicts
import OrdinaryDiffEqTsit5 as DET
import OrdinaryDiffEqRosenbrock as DER

# First-order ODE function
function ode_solve!(du, u, p, t)
    A = p[1].Ac

    du .= A*u
end

u0 = [x0; v0]
css = ss_model(Kbc, Mbc, Cbc)
prob_ode = DET.ODEProblem(ode_solve!, u0, (t[1], t[end]), (css,))
sol_ode = DET.solve(prob_ode, DET.AutoTsit5(DER.Rosenbrock23()))
u_ode = sol_ode(t)[1:nddl, :]

# Second-order ODE function
function sde_solve!(ddu, du, u, p, t)
    M = p[1]
    K = p[2]
    C = p[3]

    ddu .= M\(-C*du .- K*u)
end

prob_sde = DET.SecondOrderODEProblem(sde_solve!, v0, x0, (t[1], t[end]), (Mbc, Kbc, Cbc))
sol_sde = DET.solve(prob_sde, DET.AutoTsit5(DER.Rosenbrock23()))
u_sde = sol_sde(t)[nddl+1:2*nddl, :]
```

```julia
#| echo: false
fig_fe = Figure()
ax = Axis(fig_fe[1, 1], xlabel = "Time (s)", ylabel = "Displacement (m)", title = "FE model response comparison at mid-span")
lines!(ax, t, u_gα[20, :], label = "Generalized-α")
lines!(ax, t, u_ode[20, :], linestyle = :dash, label = "DiffEq - First order ODE")
lines!(ax, t, u_sde[20, :], linestyle = :dashdot, label = "DiffEq - Second order ODE")
xlims!(ax, minimum(t), maximum(t))
axislegend(ax, position = :rt, backgroundcolor = (:white, 0.5))

display(fig_fe);
```
