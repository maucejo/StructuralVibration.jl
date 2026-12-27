#import "/_lib/ui.typ": *
#show: page.with(
  title: [Frequency-domain solvers],
  summary: "Frequency responses and FRFs, by modal superposition or by a direct method.",
)
#metadata((title: "Frequency-domain solvers", summary: "Frequency responses and FRFs, by modal superposition or by a direct method.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

From a general perspective, the frequency-domain solvers are used to analyze the dynamic response of structures subjected to harmonic loads. In the frequency domain, Mdof systems are described at a given angular frequency $omega$ by the following equation:
$
(bm(K) + j omega bm(C) - omega^2 bm(M)) bm(x)(omega) = bm(F)(omega).
$

= Frequency response function

The Frequency response function (FRF) is computed by assuming a unit harmonic load at the $i$-th degree of freedom (DOF) and zero loads at all other DOFs, meaning that $bm(F)(omega) = bm(I)$.

Consequently, broadly speaking, the FRF is defined by:
$
bm(H)(omega) = (bm(K) + j omega bm(C) - omega^2 bm(M))^(- 1) .
$
This method is known as the direct method.

Alternatively, the FRF can be computed using the modal method, which is based on the eigenvalue decomposition of the system matrices. The modal method is more efficient for large systems, as it reduces the problem to a smaller number of modes. In this case and assuming a modal damping ratio, the FRF is computed as:
$
bm(H)(omega) = bm(Phi) (bm(Omega)^2 - omega^2 bm(I) + 2 j omega bm(Xi))^(- 1) bm(Phi)^top,
$
where $bm(Phi)$ is the mass-normalized mode shapes matrix and $bm(Omega)^2 = upright("diag")(omega_1^2,dots.h,omega_n^2)$ and $bm(Xi) = upright("diag")(xi_1 omega_1,dots.h,xi_n omega_n)$.

#note[
As explained in #link("../solvers/state_space_solvers.html")[State-Space solvers - Section 2.1], the FRF can be computed for a given set of response dofs and a given set of excitation dofs by introducing the appropriate selection matrices $bm(S)_o$ and $bm(S)_e$. In this case, the FRF is given by:
$
bm(H)_(o e)(omega) = bm(S)_o bm(H)(omega)bm(S)_e .
$
]

== API

#strong[Data types]

#api("DirectFRFProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc DirectFRFProblem)
```
]

#api("ModalFRFProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ModalFRFProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(problem::ModalFRFProblem))
```
]

== Example

```julia
#| results: hide
using LinearAlgebra

# Structural parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

ω, Φ = eigenmode(K, M)
C = modal_damping_matrix(M, ω, ξ, Φ)

# Frequency vector
freq = 0.01:0.001:1.

prob_frf = DirectFRFProblem(K, M, C, freq)
H_direct = solve(prob_frf).u

# Problem definition - Case 2 - Modal
prob_frf_modal = ModalFRFProblem(ω, ξ, freq, Φ, Φ)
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

= Response spectrum

Similarly to the FRF, the response spectrum is a complex function that describes the steady-state response of a system to a sinusoidal input. At a given angular frequency $omega$, it is expressed as :
$
bm(x)(omega) = (bm(K) + j omega bm(C) - omega^2 bm(M))^(- 1) bm(F)(omega).
$
or equivalently from the modes of the system:
$
bm(x)(omega) = bm(Phi) (bm(Omega)^2 - omega^2 bm(I) + 2 j omega bm(Omega))^(- 1) bm(L),
$
where $bm(L) = bm(Phi)^top bm(F)(omega)$ is the modal participation factor matrix#footnote[The expression of the modal participation factor matrix is the same as the modal force matrix, because the mode shapes are assumed to be mass-normalized.].

== API

#strong[Data types]

#api("DirectFreqProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc DirectFreqProblem)
```
]

#api("ModalFreqProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ModalFreqProblem)
```
]

#strong[Related function]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(problem::DirectFreqProblem))
```
]

== Example

```julia
#| results: hide
using LinearAlgebra

# Structural parameters
M = Diagonal([2., 1.])
K = [6. -2.; -2. 4.]
ξ = 0.05

ω, Φ = eigenmode(K, M)
C = modal_damping_matrix(M, ω, ξ, Φ)

# Frequency vector
freq = 0.01:0.001:1.

# Force matrix
F = zeros(2, length(freq))
F[1, :] .= 10.

# Problem definition - Case 1 - Direct
prob_freq = DirectFreqProblem(K, M, C, F, freq)
y_freq = solve(prob_freq).u

# Problem definition - Case 2 - Modal
prob_freq_modal = ModalFreqProblem(ω, ξ, Φ'F, freq, Φ)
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
