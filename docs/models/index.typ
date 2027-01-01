#import "/_lib/ui.typ": *
#import "/_lib/figures.typ": mdof-system, sdof-system
#show: page.with(
  title: [Mechanical models],
  summary: "Continuous, discrete, finite element and state-space models of vibrating structures.",
)
#metadata((title: "Mechanical models", summary: "Continuous, discrete, finite element and state-space models of vibrating structures.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration
```

= Continuous models

== 1D models <sec-1d-models>

=== Bars, Rods and Strings

Longitudinal bars, torsional rods and strings are governed by the wave equation, which can be written under the following form:
$
m dot.double(y)(x,t)- D (partial^2 y(x,t))/(partial x^2) = p(x,t),
$
where:

- $y(x,t)$: Kinematic data at location $x$ and time $t$

- $p(x,t)$: External excitation term

- $m$: Linear inertia of the type

- $D$: Stiffness of the type

#emph[For a longitudinal bar:]

- $y(x,t) = u(x,t)$

  - $u(x,t)$: Longitudinal displacement \[m\]

- $p(x,t)$: Distributed longitudinal force \[N/m\]

- $m = rho S$: Linear mass density \[kg/m\]

  - $rho$: Mass density \[kg/m#super[3]\]
  - $S$: Cross-section area \[m#super[2]\]

- $D = E S$: Longitudinal stiffness \[N\]

  - $E$: Young's modulus \[Pa\]

#emph[For a torsional rod:]

- $y(x,t) = theta(x,t)$

  - $theta$: Torsion angle \[rad\]

- $p(x,t)$: Distributed moment \[N.m/m\]

- $m = rho I_G$: Linear rotational inertia \[kg.m#super[4]\]

  - $I_G$: Polar moment of area \[m#super[4]\]

- $D = G J_T$: Rotational stiffness \[N.m#super[2]\]

  - $G$: Shear modulus \[Pa\]
  - $J_T$: Torsion constant \[m#super[4]\]

#emph[For a string:]

- $y(x,y)$: Transverse displacement \[m\]

- $m$: Linear mass density \[kg/m\]

- $D$: Tension force \[N\]

=== Euler-Bernoulli beams

Euler-Bernoulli beams are governed by the following equation of motion:
$
m dot.double(v)(x,t) + D (partial^4 v(x,t))/(partial x^4) = p(x,t),
$
where:

- $v(x,t)$: Transverse displacement \[m\]

- $p(x,t)$: External excitation term \[N/m\]

- $m = rho S$: Linear mass density \[kg/m\]

- $D = E I_z$: Bending stiffness \[N.m#super[2]\]

  - $I_z$: Second moment of area \[m#super[4]\]

=== API

#strong[Data types]

All the following data types are a subtype of the super type `OneDtype`.

#api("Bar")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Bar)
```
]

#api("Rod")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Rod)
```
]

#api("Strings")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Strings)
```
]

#api("Beam")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Beam)
```
]

#strong[Related functions]

#api("modefreq")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modefreq(b::Bar, fmax, bc = :CC))
```
]

#api("modeshape")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modeshape(b::Bar, kn::Vector{Float64}, x, bc = :CC))
```
]

#api("wave_parameters")[
```julia
#| echo: false
#| results: typst
apidoc(@doc wave_parameters(b::Bar, freq))
```
]

#api("modal_density")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modal_density(b::Bar))
```
]

=== Example

```julia
#| eval: false
# Dimensions
L = 1.
d = 3e-2

# Section features
S = π*d^2/4
Iz = π*d^4/64
IG = 2Iz
J = IG

# Tension for string
T = 5000.

# Material
E = 2.1e11
ν = 0.33
G = E/(1 - 2*ν)
ρ = 7800.

# Computation parameters
x = [0.1, 0.9]

# Initialization of the data types
bar = Bar(L, S, E, ρ)
rod = Rod(L, IG, J, G, ρ)
strings = Strings(L, S, T, ρ)
beam = Beam(L, S, Iz, E, ρ)

# Computation of the natural frequencies
ω_bar, k_bar = modefreq(bar, 10_000.)
ω_rod, k_rod = modefreq(rod, 10_000.)
ω_strings, k_strings = modefreq(strings, 100.)
ω_beam, k_beam = modefreq(beam, 2000.)

# Computation of the corresponding mode shapes
ϕ_bar = modeshape(bar, k_bar, x, :CC)
ϕ_rod = modeshape(rod, k_rod, x, :FF)
ϕ_strings = modeshape(strings, k_strings, x, :CC)
ϕ_beam = modeshape(beam, k_beam, x, :SS)

# Computation of the wave parameters
ω_bar, c_bar, k_bar, λ_bar = wave_parameters(bar, 100.)
ω_rod, c_rod, k_rod, λ_rod = wave_parameters(rod, 100.)
ω_strings, c_strings, k_strings, λ_strings = wave_parameters(strings, 100.)
ω_beam, c_beam, k_beam, λ_beam = wave_parameters(beam, 100.)

# Computation of the modal density
md_bar = modal_density(bar)
md_rod = modal_density(rod)
md_strings = modal_density(strings)
md_beam = modal_density(beam, 100.)
```

== 2D models

=== Rectangular membranes

Rectangular membranes are governed by the following equation of motion:
$
m dot.double(w)(x,y,t) + D Delta w(x,y,t) = p(x,y,t),
$
where:

- $w(x,y,t)$: Transverse displacement \[m\] at point $(x,y)$ and time $t$

- $m$: Surface mass \[kg/m\]

- $D = tau$: Linear tension \[N/m\]

- $Delta = partial^2/(partial x^2) + partial^2/(partial y^2)$: Laplacian operator

=== Rectangular Kirchhoff-Love plates

Rectangular Kirchhoff-Love plates are governed by the following equation of motion:
$
m dot.double(w)(x,y,t) + D Delta^2 w(x,y,t) = p(x,y,t),
$
where:

- $w(x,y,t)$: Transverse displacement \[m\] at point $(x,y)$ and time $t$

- $m = rho h$: Surface mass \[kg/m#super[2]\]

  - $h$: Thickness \[m\]

- $D = (E h^3)/(12(1 - nu^2))$: Bending stiffness \[N.m\]

  - $nu$: Poisson's coefficient

- $Delta^2 = partial^4/(partial x^4) + 2 partial^4/(partial x^2 partial y^2) + partial^4/(partial y^4)$: Bilaplacian operator

=== API

#strong[Data type]

All the following data types are a subtype of the super type `TwoDStructure`.

#api("Membrane")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Membrane)
```
]

#api("Plate")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Plate)
```
]

#strong[Related functions]

#api("modefreq")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modefreq(p::Plate, fmax))
```
]

#api("modeshape")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modeshape(p::Plate, kn, x, y))
```
]

#api("wave_parameters")[
```julia
#| echo: false
#| results: typst
apidoc(@doc wave_parameters(p::Plate, freq))
```
]

#api("modal_density")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modal_density(p::Plate))
```
]

=== Example

```julia
#| eval: false
# Dimensions
Lp = 0.6
bp = 0.4
hp = 1e-3

# Material parameters
E = 2.1e11
ρ = 7800.
ν = 0.33

# Computation parameters
fmax = 500.
xp = [0.1, 0.5]
yp = [0.1, 0.3]

# Initialization of the data types
plate = Plate(Lp, bp, hp, E, ρ, ν)
membrane = Membrane(Lp, bp, ρ*hp, 100.)

# Computation of the natural frequencies
ω_plate, k_plate = modefreq(plate, fmax)[1:2]
ω_membrane, k_membrane = modefreq(membrane, fmax)[1:2]

# Computation of the corresponding mode shapes
ϕ_plate = modeshape(plate, k_plate, xp, yp)
ϕ_membrane = modeshape(membrane, k_membrane, xp, yp)

# Computation of the wave parameters
om_plate, c_plate, k_plate, λ_plate = wave_parameters(plate, fmax)
om_membrane, c_membrane, k_membrane, λ_membrane = wave_parameters(membrane, fmax)

# Computation of the modal density
md_plate = modal_density(plate)
md_membrane = modal_density(membrane, fmax)
```

= Discrete models

== Sdof systems

Single degree of freedom (Sdof) systems are classically composed of a mass $m$, a stiffness $k$ and a viscous damper $c$ (see @fig-1dof).

#figure(
  drawing(sdof-system, alt: "Mass m connected to a rigid wall by a spring k and a viscous damper c in parallel, with displacement x(t)", width: 75%),
  caption: [Classical representation of an Sdof system],
) <fig-1dof>
Mathematically, their dynamic behavior is governed by the following normalized equation of motion :
$
dot.double(x)(t) + 2 xi thin omega_0 thin dot(x)(t) + omega_0^2 x(t) = F(t)/m .
$
where $F(t)$ can be either a base or an external excitation applied to the system.

The Sdof system can thus be defined by:

- its mass $m$
- its natural angular frequency $omega_0$ (or its natural frequency $f_0$)
- its damping ratio $xi$

=== API

#api("Sdof")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Sdof)
```
]

=== Example

```julia
#| eval: false
# Definition of the structural parameters
m = 1.
f₀ = 10.
ξ = 0.01

# Initialization of Sdof
sdof = Sdof(m, f₀, ξ)
```

== Mdof systems

`StructuralVibration.jl` considers Multi-degrees of freedom (Mdof) systems, which topology is presented in @fig-mdof. This choice has been made, because it allows modeling a large variety of possible configurations.

#figure(
  drawing(mdof-system, alt: "Chain of N masses connected by springs, with the displacement of each mass"),
  caption: [General topology of an Mdof system],
) <fig-mdof>
The dynamic behavior of such a system is governed by the following matrix system:
$
bm(M) dot.double(bm(x))(t) + bm(K) bm(x)(t) = bm(f)(t),
$
where:

- $bm(M) = upright("diag")(m_1,dots.h,m_j,dots.h,m_N)$ is the mass matrix.

- $bm(K)$ is the stiffness matrix such that:
  $
  bm(K) = mat(k_1, - k_1, 0, dots.h, 0, 0; - k_1, k_1 + k_2, - k_2, dots.down, dots.v, dots.v; 0, - k_2, dots.down, dots.down, 0, dots.v; dots.v, 0, dots.down, dots.down, - k_(N - 2), 0; dots.v, dots.v, dots.down, - k_(N - 2), k_(N - 2) + k_(N - 1), - k_(N - 1); 0, 0, dots.h, 0, - k_(N - 1), k_(N - 1)) .
  $

- $bm(x)(t) = [x_1 ( t ) , dots.h , x_j ( t ) , dots.h , x_N ( t )]^top$ is the displacement vector.

- $bm(f)(t) = [F_1 ( t ) , dots.h , F_j ( t ) , dots.h , F_N ( t )]^top$ is the external force vector.

=== API <sec-api-mdof>

#strong[Data types]

#api("Mdof")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Mdof)
```

#details[About the damping matrix C][
If viscous dampers are defined, the damping matrix $bm(C)$ is consistent with the stiffness matrix $bm(K)$, meaning that:
$
bm(C) = mat(c_1, - c_1, 0, dots.h, 0, 0; - c_1, c_1 + c_2, - c_2, dots.down, dots.v, dots.v; 0, - c_2, dots.down, dots.down, 0, dots.v; dots.v, 0, dots.down, dots.down, - c_(N - 2), 0; dots.v, dots.v, dots.down, - c_(N - 2), c_(N - 2) + c_(N - 1), - c_(N - 1); 0, 0, dots.h, 0, - c_(N - 1), c_(N - 1)) .
$
]]

#api("MdofMesh")[
```julia
#| echo: false
#| results: typst
apidoc(@doc MdofMesh)
```
]

#strong[Related functions]

#api("assembly")[
```julia
#| echo: false
#| results: typst
apidoc(@doc assembly(model::Mdof))
```
]

#api("apply_bc")[
```julia
#| echo: false
#| results: typst
apidoc(@doc apply_bc)
```
]

#api("eigenmode")[
```julia
#| echo: false
#| results: typst
apidoc(@doc eigenmode(K::Matrix{Float64}, M::Matrix{Float64}))
```
]

#api("modal_matrices")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modal_matrices)
```
]

#api("modal_effective_mass")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modal_effective_mass)
```
]

=== Example

```julia
#| eval: false
# Definition of the structural parameters
k_mdof = [1., 1.]
m_mdof = ones(3)
c_mdof = [0.1, 0.1]

# Initialization of Mdof
mdof = Mdof(k_mdof, m_mdof, c_mdof)

# Definition of a MdofMesh
mdof_mesh = MdofMesh(mdof, :CF)

# System assembly
K_mdof, M_mdof, C_mdof = assembly(mdof)

# Apply boundary conditions (if any)
K_bc = apply_bc(K_mdof, mdof_mesh)
M_bc = apply_bc(M_mdof, mdof_mesh)
C_bc = apply_bc(C_mdof, mdof_mesh)

# Compute the eigenmodes of the systems
ωn, Φn = eigenmode(K_bc, M_bc)

# Computation of the modal matrices
Kmodal, Mmodal, Cmodal = modal_matrices(ωn, 0.01)

# Computation of modal effective mass
meff = modal_effective_mass(M_bc, Φn, ones(2))
```

== FE model

Finite element models are available for the 1D continuous systems defined in #link(<sec-1d-models>)[1D models].

=== API

#strong[Data type]

#api("OneDMesh")[
```julia
#| echo: false
#| results: typst
apidoc(@doc OneDMesh)
```
]

#strong[Related functions]

#api("assemby")[
```julia
#| echo: false
#| results: typst
apidoc(@doc assembly(model::Beam, mesh::OneDMesh))
```
]

#api("rayleigh_damping_matrix")[
```julia
#| echo: false
#| results: typst
apidoc(@doc rayleigh_damping_matrix(M, K, α::Float64, β::Float64))
```
]

#api("modal_damping_matrix")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modal_damping_matrix)
```
]

#api("Selection matrix")[
```julia
#| echo: false
#| results: typst
apidoc(@doc selection_matrix)
```
]

#api("apply_bc")[
See #link(<sec-api-mdof>)[API].
]

#api("eigenmode")[
See #link(<sec-api-mdof>)[API].
]

#api("modal_matrices")[
See #link(<sec-api-mdof>)[API].
]

#api("modal_effective_mass")[
See #link(<sec-api-mdof>)[API].
]

=== Example

```julia
#| eval: false
# Dimensions
L = 1.
d = 3e-2

# Section features
S = π*d^2/4
Iz = π*d^4/64

# Material
E = 2.1e11
ρ = 7800.

# Computation parameters
fmax = 2000.

# Initialization of the data types
beam = Beam(L, S, Iz, E, ρ)

# Mesh definition
oned_mesh = OneDMesh(beam, 0., 20, :SS)

# Construction of K and M
Kfe, Mfe = assembly(beam, oned_mesh)

# Application of the BCs
Kbc = apply_bc(Kfe, oned_mesh)
Mbc = apply_bc(Mfe, oned_mesh)

# Computation ofthe eigenmodes of the structure
ωfe, Φfe = eigenmode(Kbc, Mbc)

# Calculation of the damping matrix
Cray = rayleigh_damping_matrix(Mbc, Kbc, 1., 1.)
Cmodal = modal_damping_matrix(Mbc, ωfe, 0.01, Φfe)
```

= State space representation

The state space representation of a mechanical system is expressed as:
$
dot(bm(z))(t) = bm(A)_c bm(z)(t) + bm(B)_c bm(u)(t),
$
where:

- $bm(z)(t)$: State vector

- $bm(u)(t)$: Input vector

- $bm(A)_c$: System matrix

- $bm(B)_c$: Input matrix

== Continuous-time models <sec-ct-ss-models>

For a mechanical system, whose equation of motion is:
$
bm(M) dot.double(bm(x))(t) + bm(C) dot(bm(x))(t) + bm(K x)(t) = bm(u)(t),
$
the corresponding continuous-time state equation is given by:
$
mat(dot(bm(x))(t); dot.double(bm(x))(t)) = mat(bm(0), bm(I); - bm(M)^(- 1) bm(K), - bm(M)^(- 1) bm(C)) mat(bm(x)(t); dot(bm(x))(t)) + mat(bm(0); bm(M)^(- 1)) bm(u)(t).
$

When using a modal expansion such that
$
bm(x)(t) = bm(Phi) bm(q)(t),
$
where $bm(Phi)$ is the mode shapes matrix and $bm(q)(t)$ is the modal coordinate vector, a modal state space equation can be obtained. The latter is written:
$
mat(dot(bm(q))(t); dot.double(bm(q))(t)) = mat(bm(0), bm(I); - bm(Omega)^2, - bm(Xi)) mat(bm(q)(t); dot(bm(q))(t)) + mat(bm(0); bm(Phi)^top) bm(u)(t),
$
where $bm(Omega)^2 = upright("diag")(omega_1^2,dots.h,omega_N^2)$ and $bm(Xi) = upright("diag")(2 xi_1 omega_1,dots.h,2 xi_N omega_N)$.

=== API

#strong[Data type]

#api("ContinuousStateSpace")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ContinuousStateSpace)
```
]

#strong[Related functions]

#api("ss_model")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ss_model)
```
]

#api("ss_modal_model")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ss_modal_model)
```
]

#api("eigenmode")[
```julia
#| echo: false
#| results: typst
apidoc(@doc eigenmode(Ac::Matrix{Float64}, Nₘ::Int = 0))
```
]

#api("modal_parameters")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modal_parameters)
```
]

=== Example

```julia
#| eval: false
# System matrices
m_ss = Diagonal([2., 1.])
k_ss = [6. -2.; -2. 4.]
c_ss = [0.67 -0.11; -0.11 0.39]

# Continuous-time state space from system matrices
css = ss_model(k_ss, m_ss, c_ss)
λ, Ψ = eigenmode(css.Ac)
ω, ξ = modal_parameters(λ)

# Continuous-time state space from modal information
ωn, ϕn = eigenmode(k_ss, m_ss)
css_modal = ss_modal_model(ωn, 0.01, ϕn)
```

== Discrete-time models

Discrete-time models can be either be obtained using sampled strategies from direct-time integration methods (e.g.~Newmark's scheme). However, both approaches lead to a discrete-time state equation of the form:
$
bm(z)_(k + 1) = bm(A) thin bm(z)_k + bm(B)_f thin bm(u)_k + bm(B)_g thin bm(u)_(k + 1),
$

The previous formulation is rather non-standard, since the state vector at frequency step $k + 1$ requires the knowledge of the input vector at time steps $k$ and $k + 1$. To reduce the state-space representation to its standard form, a reduced state $bm(macron(z))_(k + 1)$ is introduced:
$
bm(z)_(k + 1) = bm(A) thin bm(z)_k + bm(B)_f thin bm(u)_k,
$

In doing so, the discretized state equation becomes:
$
bm(macron(z))_(k + 1) = bm(A) thin bm(macron(z))_k + bm(B) thin bm(u)_k
$
where $bm(B) = bm(B)_f + bm(A thin B)_g$.

=== Sampling methods

Sampling methods are based on the discretization of the solution of the continuous-time state equation. Once discretized, the state equation can be written as:
$
bm(z)_(k + 1) = bm(A) thin bm(z)_k + bm(A) thin integral_0^h e^(- bm(A_c) tau) thin bm(B_c) thin bm(u)(tau + k h)thin d tau,
$
where $bm(A) = e^(bm(A_c) h)$ is the the discretized system matrix and $h$ is the discretization timestep.

To cover a wide range of situations, the input vector is assumed to be parameterized as follows:
$
bm(u)(tau + k h) = f(tau)thin bm(u)_k + g(tau)thin bm(u)_(k + 1),
$
where the basis function $f(tau)$ and $g(tau)$ control the evolution of the input vector between two time steps.

Introducing the parameterization of the input vector into the convolution integral, one obtains the following state equation:
$
bm(z)_(k + 1) = bm(A) thin bm(z)_k + bm(B)_f thin bm(u)_k + bm(B)_g thin bm(u)_(k + 1),
$
where $bm(B)_f$ and $bm(B)_g$ are the discretized input matrices defined such that:
$
bm(B)_f = bm(A) thin integral_0^h e^(- bm(A_c) tau) thin bm(B_c) thin f(tau)thin d tau thick upright(" and ") thick bm(B)_g = bm(A) thin integral_0^h e^(- bm(A_c) tau) thin bm(B_c) thin g(tau)thin d tau .
$

In the literature, the most commonly used sampling methods are the following @bernal2007:

- The Zero-Order Hold (ZOH) strategy, which assumes that the input vector is constant between two samples. This assumption is satisfied for $f(tau) = 1$ and $g(tau) = 0$ and leads to:
  $
  bm(B) = bm(B)_f =(bm(A) - bm(I))thin bm(A)_(bm(C))^(- 1) thin bm(B_c) .
  $

- The First-Order Hold (FOH) sampling method, which assumes that the input vector varies linearly between two samples. This assumption is satisfied for $f(tau) = 1 - tau\/h$ and $g(tau) = tau\/h$ and leads to:
  $
  & bm(B)_f + bm(B)_g =(bm(A) - bm(I))thin bm(A)_(bm(C))^(- 1) thin bm(B_c),\
   & bm(B)_g =(bm(A) - bm(A_c) h - bm(I))bm(A)_(bm(C))^(- 2) thin bm(B_c)\/h .
  $

- The Band-Limited Hold (BLH) sampling method, which assumes that the input signal can be approximated as a band-limited signal (i.e.~the energy of the signal is concentrated in a defined frequency range). This assumption is satisfied for $f(tau) = h thin delta(tau)$ and $g(tau) = 0$, where $delta(tau)$ is the Dirac delta function and leads to:
  $
  bm(B) = bm(B)_f = bm(A) thin bm(B_c) thin h .
  $

==== Computation of the ZOH and FOH matrices <sec-c2d-augmented>

The previous expressions of the ZOH and FOH matrices require $bm(A_c)$ to be invertible. This is not the case when the structure has rigid-body modes (e.g.~a free-free beam), since the stiffness matrix is then singular. In practice, because of round-off errors, $bm(A_c)$ may be nearly singular instead of exactly singular, so that the inversion does not fail, but leads to wrong input matrices. However, the integrals defining $bm(B)_f$ and $bm(B)_g$ always exist, whether $bm(A_c)$ is invertible or not.

For this reason, `c2d` does not use the previous expressions, but computes the matrices from the exponential of an augmented matrix @vanloan1978:

- For the ZOH method:
  $
  exp(mat(delim: "[", bm(A_c) h, bm(B_c) h; bm(0), bm(0))) = mat(delim: "[", bm(A), bm(B)_f; bm(0), bm(I)) .
  $

- For the FOH method:
  $
  exp(mat(delim: "[", bm(A_c) h, bm(B_c) h, bm(0); bm(0), bm(0), bm(I); bm(0), bm(0), bm(0))) = mat(delim: "[", bm(A), bm(B)_f + bm(B)_g, bm(B)_g; bm(0), bm(I), bm(I); bm(0), bm(0), bm(I)) .
  $

When $bm(A_c)$ is invertible, both approaches are mathematically equivalent. For a free mass $m$, whose only mode is a rigid-body mode, the ZOH method gives the exact matrices of the double integrator:
$
bm(A) = mat(delim: "[", 1, h; 0, 1) quad upright(" and ") quad bm(B)_f = 1 / m mat(delim: "[", h^2\/2; h) .
$

#note[
The BLH method and the Runge-Kutta scheme do not require the inversion of $bm(A_c)$, and can also be used for structures with rigid-body modes.
]

=== Direct-time integration based methods

This package provides two families of direct-time integration based methods: the 4th order Runge-Kutta scheme, which discretizes a continuous-time state-space model, and the schemes of the Newmark family, which directly discretize the second-order model.

==== Runge-Kutta scheme

The Runge-Kutta approach is an explicit method (i.e.~does not require any matrix inversion). After some calculation not detailed here @ghibaudo2024, the discrete system and input matrices are expressed as:
$
& bm(A) = 1 / 24 [24 thin ( bm(I) + bm(A_c) thin h ) + 12 thin bm(A)_(bm(C))^2 thin h^2 + 4 thin bm(A)_(bm(C))^3 thin h^3 + bm(A)_(bm(C))^4 thin h^4],\
& bm(B)_f = h / 24 [12 thin bm(I) + 8 thin bm(A_c) thin h + 3 bm(A)_(bm(C))^2 thin h^2 + bm(A)_(bm(C))^3 thin h^3] bm(B_c),\
& bm(B)_g = h / 24 [12 thin bm(I) + 4 thin bm(A_c) thin h + bm(A)_(bm(C))^2 thin h^2] bm(B_c) .
$

==== Newmark-family schemes

The schemes of the Newmark family (Newmark, HHT, WBZ, generalized-$alpha$, mid-point rule, …) can also be written in state-space form @aucejo2019. Contrary to the previous methods, the discrete-time model is directly obtained from the second-order model:
$
bm(M) thin dot.double(bm(x))(t) + bm(C) thin dot(bm(x))(t) + bm(K) thin bm(x)(t) = bm(S) thin bm(u)(t),
$
where $bm(S) = bm(I)$ for a model expressed on the physical degrees of freedom. For a model expressed in modal coordinates, $bm(x)$ is replaced by the modal coordinate vector $bm(q)$, $bm(M) = bm(I)$, $bm(C) = bm(Xi)$, $bm(K) = bm(Omega)^2$ and $bm(S) = bm(Phi)^top$ (see #link(<sec-ct-ss-models>)[Continuous-time models]).

The generalized-$alpha$ scheme, which includes all the schemes of the Newmark family as particular cases, is defined by the equilibrium equation:
$
& (1 - alpha_m)thin bm(M) thin dot.double(bm(x))_(k + 1) + alpha_m thin bm(M) thin dot.double(bm(x))_k +(1 - alpha_f)(bm(C) thin dot(bm(x))_(k + 1) + bm(K) thin bm(x)_(k + 1))\
 & + alpha_f (bm(C) thin dot(bm(x))_k + bm(K) thin bm(x)_k) = bm(S) [( 1 - alpha_f ) thin bm(u)_(k + 1) + alpha_f thin bm(u)_k],
$
and by the Newmark's approximations:
 $
 & dot(bm(x))_(k + 1) = dot(bm(x))_k +(1 - gamma)thin h thin dot.double(bm(x))_k + gamma thin h thin dot.double(bm(x))_(k + 1),\
 & bm(x)_(k + 1) = bm(x)_k + h thin dot(bm(x))_k + (1 / 2 - beta) h^2 thin dot.double(bm(x))_k + beta thin h^2 thin dot.double(bm(x))_(k + 1).
 $

Introducing the state vector $bm(z)_k = [bm(x)_k^top thick dot(bm(x))_k^top thick dot.double(bm(x))_k^top]^top$, the previous equations lead to:
$
bm(z)_(k + 1) = bm(A) thin bm(z)_k + bm(B)_f thin bm(u)_k + bm(B)_g thin bm(u)_(k + 1),
$
where:
$
bm(A) = mat(bm(I) + a_4 thin bm(K)_a, h thin bm(I) + a_4 thin bm(C)_a, a_2 thin bm(I) + a_4 thin bm(M)_a; a_3 thin bm(K)_a, bm(I) + a_3 thin bm(C)_a, a_1 thin bm(I) + a_3 thin bm(M)_a; bm(K)_a, bm(C)_a, bm(M)_a),
$

$
bm(B)_f = alpha_f mat(a_4 thin bm(L); a_3 thin bm(L); bm(L)) bm(S),quad bm(B)_g =(1 - alpha_f)mat(a_4 thin bm(L); a_3 thin bm(L); bm(L)) bm(S),
$
with $a_1 =(1 - gamma)thin h$, $a_2 =(1\/2 - beta)thin h^2$, $a_3 = gamma thin h$, $a_4 = beta thin h^2$ and:
$
& bm(L) = [( 1 - alpha_m ) thin bm(M) + ( 1 - alpha_f ) (a_3 thin bm(C) + a_4 thin bm(K))]^(- 1),\
 & bm(K)_a = - bm(L) thin bm(K),\
 & bm(C)_a = - bm(L) [bm(C) + ( 1 - alpha_f ) thin h thin bm(K)],\
 & bm(M)_a = - bm(L) [alpha_m thin bm(M) + ( 1 - alpha_f ) (a_1 thin bm(C) + a_2 thin bm(K))].
$

This formulation does not require any division by $beta$, so that it remains valid for explicit schemes ($beta = 0$). The parameters $alpha_f$, $alpha_m$, $gamma$ and $beta$ are those of the time integration scheme passed to `ss_model` or `ss_modal_model` (see #link("../solvers/direct_time_solvers.html")[Direct-time solvers]).

=== API

#strong[Data type]

#api("DiscreteStateSpace")[
```julia
#| echo: false
#| results: typst
apidoc(@doc DiscreteStateSpace)
```
]

#strong[Related functions]

#api("c2d")[
```julia
#| echo: false
#| results: typst
apidoc(@doc c2d)
```
]

#api("ss_model")[
See #link(<sec-ct-ss-models>)[Continuous-time models].
]

#api("ss_modal_model")[
See #link(<sec-ct-ss-models>)[Continuous-time models].
]

=== Example

```julia
#| eval: false
# Discrete-time state space from a continuous-time model
dss = c2d(css, 0.01, ZOH())

# Discrete-time state space from system matrices - Newmark-family schemes
dss_newmark = ss_model(k_ss, m_ss, c_ss, 0.01, GeneralizedAlpha())

# Discrete-time state space from modal information - Newmark-family schemes
dss_newmark_modal = ss_modal_model(ωn, 0.01, ϕn, 0.01, HHT())
```
