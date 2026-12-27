#import "/_lib/ui.typ": *
#show: page.with(
  title: [Operational Modal Analysis],
  summary: "Extract modal parameters from output-only measurements.",
)
#metadata((title: "Operational Modal Analysis", summary: "Extract modal parameters from output-only measurements.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

Operational Modal Analysis (OMA) is a technique used to extract modal parameters of a structure based solely on its response measurements, without requiring knowledge of the input excitation forces. This is particularly useful in scenarios where it is difficult or impossible to measure the input forces, such as in ambient vibration testing of large structures.

From an algorithmic perspective, OMA can be performed using various methods, including EMA-based algorithms or specific OMA techniques such as Stochastic Subspace Identification techniques. In `StructuralVibration.jl`, the following methods are implemented for OMA:

- Sdof method - Frequency-spatial domain decomposition (FSDD)

- Mdof methods:

  - EMA-based methods
  - Stochastic Subspace Identification methods

= Sdof method

The Frequency-Spatial Domain Decomposition (FSDD) method is a single-degree-of-freedom (Sdof) technique used in Operational Modal Analysis (OMA) to extract modal parameters from output-only data @wang2005. The FSDD method relies on the fact that in the vicinity of a resonance frequency $omega_k$, the cross-spectral density (CSD) matrix of the output responses can be approximated by a rank-1 matrix, which corresponds to the dominant mode shape of the structure at that frequency. In particular, this means that the CSD matrix $bm(G)_(y y)(omega_k)$ can be expressed as:
$
bm(G)_(y y)(omega_k)approx bm(u)_1(omega_k)thin s_1(omega_k)bm(u)_1(omega_k)^sf(H),
$
where $bm(u)_1(omega_k)$ is the first singular vector of the CSD matrix, and $s_1(omega_k)$ is the corresponding singular value.

By noting that the CSD matrix near the resonance frequency can also be expressed in terms of the mode shape $bold(Phi)$ and the power spectral density of the modal coordinate $G_(q q)(omega)$ as:
$
bm(G)_(y y)(omega_k)approx bold(Phi) bold(G)_(q q)(omega_k)bold(Phi)^sf(H),
$
where $bold(G)_(q q)(omega)$ is dominated by the contribution of the $k$-th mode, we can establish a relationship between the singular vectors and the mode shapes. More specifically, the mode shape $bold(Phi)_k$ at frequency $omega_k$ is given by the first singular vector:
$
bold(Phi)_k approx bm(u)_1(omega_k).
$

Once the mode shapes are extracted, the FSDD utilizes the unitary property of the singular vectors to derive an enhanced output PSD $hat(G)_(y y)(omega)$, which is a real quantity, in the vicinity of the resonance frequency, such that:
$
hat(G)_(y y)(omega) = bm(u)_1(omega_k)^sf(H) thin bm(G)_(y y)(omega)thin bm(u)_1(omega_k)approx d_k/(sigma_k^2 +(omega - Omega_k)^2),
$
where $d_k$ is a constant related to the mode shape normalization, $sigma_k = - xi_k omega_k$ , and $Omega_k$ is the damped natural angular frequency of the $k$-th mode. By fitting a Sdof model to the enhanced PSD $hat(G)_(y y)(omega)$ around the resonance frequency $omega_k$ using a least-squares approach, the modal parameters (natural frequency and damping ratio) can be estimated.

#note[
The FSDD method is particularly effective for structures with well-separated modes and low damping, as it relies on the dominance of a single mode in the CSD matrix near resonance frequencies. However, it may face challenges when dealing with closely spaced modes or high damping scenarios, where the rank-1 approximation may not hold true.
]

To perform a robust FSDD, `StructuralVibration.jl` implements two additional steps during the estimation process:

+ Because the signals are often contaminated with noise, the singular vector $bm(u)_1(omega_k)$ is estimated by averaging the first left-singlular vectors within a frequency band around each resonance frequency. This aims to reduce the effects of noise on the mode shape estimates. During this process, a MAC threshold is used to select only the singular vectors that are sufficiently similar to the reference singular vector at the peak frequency. Said differently, only the singular vectors, for which the first singular value is approximately constant within the frequency band, are considered for the averaging.

  In doing so, we define the so-called Sdof-bell corresponding to the frequencies around each peak where the singular vectors are considered for averaging. It results that the left-singular vector $bm(u)_1(omega_k)$ is estimated as:
  $
  hat(bm(u))_1(omega_k) = (sum_(i = 1)^(N_k) w_i thin bm(u)_1(omega_i))/(sum_(i = 1)^(N_k) w_i),
  $

  where $N_k$ is the number of selected candidates within the bell and $w_i$ are the weights assigned to each candidate. `StructuralVibration.jl` proposes two types of weights:

  - Uniform weights: $w_i = 1$ corresponding to a linear average of the selected candidates.

  - Singular value-based weights: $w_i = s_1(omega_i)$. This weighting scheme gives more importance to candidates that are more likely to represent the true mode shape and less importance to those that may be influenced by noise or other factors.

  Knowing the Sdof-bell also allows to define the frequency range around each resonance frequency where the Sdof model is fitted to the enhanced PSD. To do so, the fitting equation is expressed as:
  $
  mat(hat(G)_(y y)(omega), - 2 omega hat(G)_(y y)(omega), - 1) mat(omega_k^2; Omega_k; d_k) = - omega^2 hat(G)_(y y)(omega)
  $

  By applying this equation over all frequencies $omega$ within the Sdof-bell, a least-squares solution can be obtained for the unknowns $omega_k$, $Omega_k$, and $d_k$. From these estimates, the poles $p_k$ can be computed as:
  $
  p_k = - sqrt(omega_k^2 - Omega_k^2) + j Omega_k,
  $

+ For lightly damped structures, the least-squares fitting may failed to provide a physical solution due to numerical inaccuracies. In this case, one typically observes that $Omega_k > omega_k$, leading to imaginary values for the damping ratio. To overcome this issue, `StructuralVibration.jl` uses the estimation inspired by the Enhanced Frequency Domain Decomposition (EFDD) method @brincker2001.

  The estimation consists in taking the inverse Fourier transform of the enhanced PSD $hat(G)_(y y)(omega)$ to obtain the corresponding Autocorrelation function $R(tau)$ of the Sdof system:
  $
  R(tau)approx C thin e^(- sigma_k tau) cos(Omega_k tau).
  $

  Then, we compute the envelope $E(tau)$ of the signal using the Hilbert transform, which gives:
  $
  E(tau) = C thin e^(- sigma_k tau) .
  $
  By fitting a linear model to the logarithm of the envelope, we can estimate $sigma_k$ from a least-squares regression.

  Assuming that the damped natural frequency $Omega_k$ was properly estimated in the initial estimation, the pole $p_k$ can then be estimated as:
  $
  p_k = - sigma_k + j Omega_k .
  $

= Mdof methods

== EMA-based methods for OMA

=== General principle

The EMA-based methods for OMA in `StructuralVibration.jl` leverage the existing Mdof EMA algorithms to extract modal parameters from response-only data. For applying these methods, one has to replace the Frequency Response Function by the so-called positive half-spectrum of the response signals.

To obtain the half-spectrum, we start from the full cross-spectral density (CSD) matrix between the output responses $bm(y)$, which is given by:
$
bm(G)_(y y)(omega) = bm(H)(omega)bm(G)_(f f)(omega)bm(H)^sf(H) (omega),
$
where $bm(H)(omega)$ is the Frequency Response Function matrix of the system, $bm(G)_(f f)(omega)$ is the cross-spectral density matrix of the input forces, and $""^sf(H)$ denotes the Hermitian transpose.

Generally, OMA relies on the assumption that the input excitation are random white noise processes, implying that $bm(G)_(f f)(omega) = bm(I)$. Under this assumption, a component of the cross-spectral density matrix $G_(p q)(omega)$ can be expressed under the poles-residues form as @brincker2009 @peeters2005:
$
G_(p q)(omega) = sum_(i = 1)^n ((zws_i R_(p q))/(j omega - lambda_i) + (zws_i R_(p q)^(*))/(j omega - lambda_i^(*)) + (zws_i S_(p q))/(- j omega - lambda_i) + (zws_i S_(p q)^(*))/(- j omega - lambda_i^(*))),
$
where $lambda_i$ and ($zws_i R_(p q)$, $zws_i S_(p q)$) are the system poles and residues, respectively.

From this definition, the half-spectrum $G_(p q)^(+)(omega)$ is defined as the sum of the first two terms in the above expression @brincker2015:
$
G_(p q)^(+)(omega) = sum_(i = 1)^n ((zws_i R_(p q))/(j omega - lambda_i) + (zws_i R_(p q)^(*))/(j omega - lambda_i^(*))) .
$

In `StructuralVibration.jl`, the half-spectrum can be computed using the `half_csd` function, which can proceed in two different ways. These approaches can be summarized as follows:

- First approach - Post-processing of the full CSD matrix:

  + Compute the correlation matrix $bm(R)_(y y)(tau)$ of the response signals by applying an inverse Fourier transform to the CSD matrix $bm(G)_(y y)(omega)$.

  + Keep only the positive time lags of the correlation matrix $bm(R)_(y y)^(+)(tau)$.

  + Multiply $bm(R)_(y y)^(+)(tau)$ by a flat triangular window and zero-pad the negative time lags of the correlation matrix to obtain a full matrix of the same size as the original correlation matrix (See Ref. \[3\]). The resulting signal is noted $tilde(bm(R))_(y y)^(+)(tau)$.

  + Compute the half-spectrum $bm(G)_(y y)^(+)(omega)$ by applying a Fourier transform to $tilde(bm(R))_(y y)^(+)(tau)$.

- Second approach - Direct computation from time-domain signals:

  + Compute the discrete directe correlation matrix $bm(R)_k^(+)$ of the response signals directly from the time-domain data, considering only the positive time lags, using the following formula:
    $
    bm(R)_k^(+) = 1/(N - k) sum_(n = 1)^(N - k) bm(y)_n bm(y)_(n + k)^top
    $
    where $N$ is the total number of samples.

  + Multiply $bm(R)_k^(+)$ by a flat triangular window and zero-pad the signal to obtain $tilde(bm(R))_k^(+)$.

  + Compute the half-spectrum $bm(G)_(y y)^(+)(omega)$ by applying a Fourier transform to $tilde(bm(R))_k^(+)$.

#note[
If the length of the time signals are longer than the block size used for the FFT computation, the half-spectrum is computed for each block and then averaged over all blocks.
]

=== Modal parameters extraction

Once the half-spectrum is computed, the existing Mdof EMA methods in `StructuralVibration.jl` can be directly applied to extract the poles from the half-spectrum data. More details on the usage of these methods can be found in the #link("index.html")[Mdof EMA documentation]. Regarding the extraction of mode shapes in OMA using EMA-based methods, a procedure similar to the one used in EMA can't be followed since the input forces are unknown. In this case, it is generally assumed that the rank of the residues is equal to 1, allowing to extract the mode shapes from the residues using a Singular Value Decomposition (SVD). Specifically, for a given mode $i$, the residue matrix $zws_i bm(R)$ can be decomposed as:
$
zws_i bm(R) = bm(U)_i thin bm(S)_i thin bm(V)_i^sf(H),
$

where $bm(U)_i$ and $bm(V)_i$ are the matrices containing the left and right singular vectors, respectively, and $bm(S)_i$ is the diagonal matrix of singular values. The mode shape $bold(phi.alt)_i$ is then approximated by the first left singular vector corresponding to the highest singular value:
$
bold(phi.alt)_i approx bm(U)_(i,1)
$

where $bm(U)_(i,1)$ is the first column of $bm(U)_i$. In theory, the residue matrix of a mode is of rank 1, so that only the first singular value is non-zero. In practice, this requires the residues of each mode to be free from the contribution of the other modes.

==== Estimation of the residues

As in EMA, the residues are the least-squares solution of a linear system built from the identified poles. However, the response spectra are proportional to the square of the FRFs, so that the levels of the modes may differ by several orders of magnitude. In an ordinary least-squares problem, a small error on the pole of a dominant mode then has more weight than the whole contribution of the weak modes, whose residues are contaminated by the dominant mode. To avoid this, `mode_residues` solves the following weighted problem for an `OMAProblem`:
$
min_(zws_i bm(R), zws_i bm(S), bm(L), bm(U)) sum_k 1 / norm(bm(G)^+(omega_k))^2 norm(bm(G)^+(omega_k) - sum_(i = 1)^M [(zws_i bm(R))/(j omega_k - lambda_i) + (zws_i bm(S))/(j omega_k - lambda_i^(*))] - bm(L) / (j omega_k) - j omega_k thin bm(U))^2,
$
where:

- the weighting by the norm of the half-spectrum matrix $bm(G)^+(omega_k)$ gives the same importance to all the frequencies, and hence to all the modes;

- the lower and upper residuals $bm(L)$ and $bm(U)$ prevent the contribution of the modes outside the frequency range, amplified by the weighting between the resonances, from being assigned to the identified modes.

#note(title: [Residuals and reconstruction])[
The residuals $bm(L)$ and $bm(U)$ estimated here are not returned by `mode_residues`, and must not be confused with those used to reconstruct the half-spectrum. In the previous problem, the residues $zws_i bm(S)$ of the conjugate poles are independent unknowns. Since their contributions vary slowly over the frequency range, as those of $bm(L)$ and $bm(U)$, these terms compensate for each other. They absorb what does not belong to the identified modes, but have no physical meaning when taken separately.

The reconstruction assumes that $zws_i bm(S) = zws_i bm(R)^(*)$. The residuals consistent with this assumption must therefore be computed afterwards with `compute_residuals`.
]

#note[
The ratio between the second and the first singular values of a residue matrix is a good indicator of its quality. A ratio close to 1 indicates that the residue matrix is not dominated by a single mode, e.g.~when several modes are very closely spaced or when a pole is not physical. The mode shape must then be interpreted with caution.
]

=== Half-spectrum reconstruction

From the identified modal parameters (poles and residues), it is possible to reconstruct the half\_spectrum of the system under study using the `half_csd_reconstruction` function. This function implements the following relation for a number $M$ of identified modes:

$
G_(p q)^(+)(omega) = sum_(i = 1)^M [(zws_i R_(p q))/(j omega - lambda_i) + (zws_i R_(p q)^(*))/(j omega - lambda_i^(*))],
$

However, as for the FRF reconstruction in EMA, the reconstructed half-spectrum may not perfectly match the original half-spectrum due to modeling errors and noise in the data. To To account for this, it is common to include lower and upper residuals in the FRF reconstruction. This means that the admittance matrix can be expressed as:
$
G_(p q)^(+)(omega) = sum_(i = 1)^M [(zws_i R_(p q))/(j omega - lambda_i) + (zws_i R_(p q)^(*))/(j omega - lambda_i^(*))] + L_(p q)/(j omega) + j omega thin U_(p q),
$

where $L_(p q)$ and $U_(p q)$ are the lower and upper residuals, respectively. These residuals can be computed using the `compute_residuals` function.

#note[
As indicated by Peeters and Van der Auweraer in Ref. \[2\], the lower and upper residuals are independent of the output quantity. More precisely, this means that the residuals terms are always of the form:
$
upright("Res")_(p q) = L_(p q)/(j omega) + j omega thin U_(p q) .
$
]

== Stochastic Subspace Identification methods

Stochastic Subspace Identification (SSI) methods are a class of techniques used in Operational Modal Analysis (OMA) to extract modal parameters from output-only data. These methods are based on the concept of subspace identification, which involves constructing a state-space model of the system from the measured response data. From a mathematical standpoint, the goal is to identify the system matrices $(bm(A),bm(C))$ of the state-space representation:
$
dot(bm(x))_(k + 1) & = bm(A) thin bm(x)_k + bm(w)_k\
bm(y)_k & = bm(C) thin bm(x)_k + bm(v)_k
$
where $bm(x)_k$ is the state vector, $bm(y)_k$ is the output vector, and $bm(w)_k$ and $bm(v)_k$ are process and measurement noise, respectively. Here, the system matrix $bm(A)$ is the discrete-time state transition matrix that contains information about the system dynamics. If a ZOH discretization is considered, the relationship between the continuous-time system matrix $bm(A)_c$ and the discrete-time system matrix $bm(A)$ is given by:
$
bm(A) = e^(bm(A)_c T_s)
$
where $T_s$ is the sampling period. The eigenvalues of $bm(A)$ can be used to extract the continuous-time poles $lambda_i$ of the system using the following relation:
$
lambda_i = ln(mu_i)/T_s
$
where $mu_i$ are the eigenvalues of $bm(A)$.

The mode shapes $bold(phi.alt)_i$ can be obtained from the output matrix $bm(C)$ and the eigenvectors of $bm(A)$ using the following relation:
$
bold(phi.alt)_i = bm(C) thin bold(psi)_i
$
where $bold(psi)_i$ are the eigenvectors of $bm(A)$.

=== Covariance-driven Stochastic Subspace Identification

Covariance-driven Stochastic Subspace Identification (Cov-SSI) is a method that utilizes the covariance of the output data to identify the system matrices. The key steps involved in Cov-SSI are as follows:

+ Compute the covariance matrices $bm(R)_i$ of the output data at different time lags $i$:
  $
  bm(R)_i = 1/(N - i) sum_(n = 0)^(N - i) bm(y)_n thin bm(y)_(n + i)^top
  $

#note[
If a set of reference signals $bm(y)_(r e f)$ is provided, the cross-covariance matrices between the output signals and the reference signals are computed instead:
$
bm(R)_i = 1/(N - i) sum_(n = 0)^(N - i) bm(y)_n thin attach(bm(y)_(n + i)^(upright("ref")), t: T)
$
]

#block[
#set enum(numbering: "1.", start: 2)
+ Construct a block Toeplitz matrix from the covariance matrices:
]

$
bm(T) = mat(bm(R)_i, bm(R)_(i - 1), dots.h.c, bm(R)_1; bm(R)_(i + 1), bm(R)_i, dots.down, bm(R)_2; dots.v, dots.v, dots.down, dots.v; bm(R)_(2 i - 1), bm(R)_(2 i - 2), dots.h.c, bm(R)_i)
$

#block[
#set enum(numbering: "1.", start: 3)
+ Compute the observability matrix $bm(O)$ from the SVD of $bm(T)$:
  $
  bm(O) = mat(bm(C); bm(C) bm(A); bm(C) bm(A)^2; dots.v; bm(C) bm(A)^(i - 1)) = bm(U)_n thin bm(S)_n^(1\/2),
  $
  where $bm(U)_n$ and $bm(S)_n$ are the matrices containing the first $n$ left singular vectors and singular values, respectively.

+ Extract the system matrices $bm(A)$ and $bm(C)$ from the Observability matrix

  - The output matrix $bm(C)$ is obtained from the first block row of $bm(O)$.
  - The system matrix $bm(A)$ is obtained by solving the following equation:
    $
    bm(O)_(upright("up")) thin bm(A) = bm(O)_(upright("down"))
    $
    where $bm(O)_(upright("up"))$ and $bm(O)_(upright("down"))$ are derived from the observability matrix removing the last and first block rows, respectively.
]

=== Data-driven Stochastic Subspace Identification

Data-driven Stochastic Subspace Identification (Data-SSI) is a method that directly utilizes the output data to identify the system matrices without explicitly computing the covariance matrices. The key steps involved in Data-SSI are as follows:

+ Construct a block Hankel matrix from the output data:
  $
  bm(H) = 1 / sqrt(j) mat(bm(y)_0, bm(y)_1, dots.h.c, bm(y)_(j - 1); bm(y)_1, bm(y)_2, dots.h.c, bm(y)_j; dots.h.c, dots.h.c, dots.h.c, dots.h.c; bm(y)_(i - 1), bm(y)_i, dots.h.c, bm(y)_(i + j - 2); bm(y)_i, bm(y)_(i + 1), dots.h.c, bm(y)_(i + j - 1); bm(y)_(i + 1), bm(y)_(i + 2), dots.h.c, bm(y)_(i + j); dots.h.c, dots.h.c, dots.h.c, dots.h.c; bm(y)_(2 i - 1), bm(y)_(2 i), dots.h.c, bm(y)_(2 i + j - 2)) = mat(bm(Y)_p; bm(Y)_f)
  $

  where $i$ is the number of block rows and $j$ is the number of columns of the Hankel matrix and $bm(Y)_p$ and $bm(Y)_f$ are the past and future output data matrices. respectively.

#note[
If a set of reference signals $bm(y)_(r e f)$ is provided, the past data matrix $bm(Y)_p$ is constructed using the reference signals instead of the output signals.
]

#block[
#set enum(numbering: "1.", start: 2)
+ Construct the projection of the future output data onto the past output data:
  $
  bm(P) = bm(Y)_f thin bm(Y)_p^top thin (bm(Y)_p thin bm(Y)_p^top)^(+) thin bm(Y)_p
  $

+ Compute the observability matrix $bm(O)$ from the SVD of $bm(P)$.

+ Extract the system matrices $bm(A)$ and $bm(C)$ from the observability matrix as described in the Cov-SSI method.
]

= API

#strong[Data types]

#api("OMAProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc OMAProblem)
```
]

#api("FSDD")[
```julia
#| echo: false
#| results: typst
apidoc(@doc FSDD)
```
]

#api("CovSSI")[
```julia
#| echo: false
#| results: typst
apidoc(@doc CovSSI)
```
]

#api("DataSSI")[
```julia
#| echo: false
#| results: typst
apidoc(@doc DataSSI)
```
]

#strong[Related functions]

#api("xcorr")[
```julia
#| echo: false
#| results: typst
apidoc(@doc xcorr)
```
]

#api("half_csd")[
```julia
#| echo: false
#| results: typst
apidoc(@doc half_csd)
```
]

#api("csd_from_tf")[
```julia
#| echo: false
#| results: typst
apidoc(@doc csd_from_tf)
```
]

#api("convert_csd")[
```julia
#| echo: false
#| results: typst
apidoc(@doc convert_csd)
```
]

#api("poles_extraction")[
```julia
#| echo: false
#| results: typst
apidoc(@doc poles_extraction(::OMAProblem, order::Int, alg::StructuralVibration.MdofOMA))
```
]

#api("mode_residues")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mode_residues)
```
]

#api("modes_extraction")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modes_extraction)
```
]

#api("half_csd_reconstruction")[
```julia
#| echo: false
#| results: typst
apidoc(@doc half_csd_reconstruction)
```
]

#api("compute_residuals")[
```julia
#| echo: false
#| results: typst
apidoc(@doc compute_residuals(::OMAProblem))
```
]

= Example

== Data preparation

```julia
#| results: hide
# Structure parameters of the beam
L = 1.        # Length
b = 0.03      # Width
h = 0.01      # Thickness
S = b*h       # Cross-section area
Iz = b*h^3/12 # Moment of inertia

# Material parameters
E = 2.1e11  # Young's modulus
ρ = 7850.   # Density
ξ = 0.01    # Damping ratio

# Mesh
x = 0:0.05:L

# Acquisition parameters
sample_rate = 4096
block_size = 4096
fft_params = FFTParameters(sample_rate, block_size)

freq = fft_params.freq
t = fft_params.t
dt = fft_params.dt

# Mode calculation - Simply supported boundary conditions
beam = Beam(L, S, Iz, E, ρ)
ωn, kn = modefreq(beam, 2freq[end])
ms_ref = modeshape(beam, kn, x)

# Chirp excitation
F0 = 10.
chirp = SweptSine(F0, t[1], 0.8t[end], freq[1], freq[end], zero_end = true)
force = zeros(length(x), length(t))
force[2, :] .= excitation(chirp, t)

# Response calculation
prob = ForcedModalTimeProblem(ωn, ms_ref, ξ*ones(length(kn)), ms_ref'force, (zeros(length(x)), zeros(length(x))), t)
y = solve(prob).u

# OMA problem definition
tukeywin(x) = tukey(x, 0.5)
prob_oma = OMAProblem(y, t, sample_rate, block_size, win = tukeywin, frange = [1., 1000.])
```

== Frequency-spatial Domain Decomposition

```julia
#| results: hide
pks_indices = [23, 94, 211, 375, 586, 845]
p_fsdd, ms_fsdd = modes_extraction(prob_oma, FSDD(), pks_indices = pks_indices)
ms_fsdd_real = real_normalization(ms_fsdd)

# Mode shape scaling for comparison using the modal scale factor
scaling = msf(ms_fsdd_real, ms_ref[:, 1:size(ms_fsdd_real, 2)])
ms_fsdd_scaled = ms_fsdd_real .* scaling'
```

```julia
#| echo: false
# Natural frequencies and damping ratios
fn_fsdd, dr_fsdd = poles2modal(p_fsdd)

fig_f = Figure()
ax_f1 = Axis(fig_f[1, 1], title = "Natural frequencies", xlabel = "Mode ID", ylabel = "Natural frequency (Hz)")
ax_f2 = Axis(fig_f[1, 2], title = "Damping ratios", xlabel = "Mode ID", ylabel = "Damping ratio  (%)")

scatter!(ax_f1, 1:6, ωn[1:6]/2π, marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f1, 1:6, fn_fsdd, markersize = 20, label = "FSDD")
axislegend(ax_f1, position = :lt)

scatter!(ax_f2, 1:6, 100ξ*ones(6), marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f2, 1:6, 100dr_fsdd, markersize = 20, label = "FSDD")

display(fig_f);
```

```julia
#| echo: false
# Mode shapes
fig_mode = Figure()
ax_mode1 = Axis(fig_mode[1, 1], title = "Mode shape 1", ylabel = "Value")
ax_mode2 = Axis(fig_mode[1, 2], title = "Mode shape 2")
ax_mode3 = Axis(fig_mode[2, 1], title = "Mode shape 3", xlabel = "Position (m)", ylabel = "Value")
ax_mode4 = Axis(fig_mode[2, 2], title = "Mode shape 4", xlabel = "Position (m)")

lines!(ax_mode1, x, ms_ref[:, 1], label = "Reference")
lines!(ax_mode1, x, ms_fsdd_scaled[:, 1], linestyle = :dash, label = "Estimated")
xlims!(ax_mode1, 0, L)
axislegend(ax_mode1, position = :cb)

lines!(ax_mode2, x, ms_ref[:, 2], label = "Reference")
lines!(ax_mode2, x, ms_fsdd_scaled[:, 2], linestyle = :dash, label = "Estimated")
xlims!(ax_mode2, 0, L)

lines!(ax_mode3, x, ms_ref[:, 3], label = "Reference")
lines!(ax_mode3, x, ms_fsdd_scaled[:, 3], linestyle = :dash, label = "Estimated")
xlims!(ax_mode3, 0, L)

lines!(ax_mode4, x, ms_ref[:, 4], label = "Reference")
lines!(ax_mode4, x, ms_fsdd_scaled[:, 4], linestyle = :dash, label = "Estimated")
xlims!(ax_mode4, 0, L)

display(fig_mode);
```

== EMA-based OMA

=== Poles extraction using LSCF

```julia
#| results: hide
# EMA-MDOF pole stability analysis
sol_stab = stabilization(prob_oma, 30, LSCF())

# Extraction of stable poles
stab_poles = sol_stab.poles[end][.!isnan.(sol_stab.poles[end])]

# Plot stabilization diagram
stabilization_plot(sol_stab)
```

```julia
#| echo: false
# Natural frequencies and damping ratios
fn_lscf, dr_lscf = poles2modal(stab_poles)

fig_f = Figure()
ax_f1 = Axis(fig_f[1, 1], title = "Natural frequencies", xlabel = "Mode ID", ylabel = "Natural frequency (Hz)")
ax_f2 = Axis(fig_f[1, 2], title = "Damping ratios", xlabel = "Mode ID", ylabel = "Damping ratio  (%)")

scatter!(ax_f1, 1:6, ωn[1:6]/2π, marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f1, 1:6, fn_lscf, markersize = 20, label = "LSCF")
axislegend(ax_f1, position = :lt)

scatter!(ax_f2, 1:6, 100ξ*ones(6), marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f2, 1:6, 100dr_lscf, markersize = 20, label = "LSCF")

display(fig_f);
```

=== Mode shapes extraction

```julia
#| results: hide
# Computation of the mode residues
res = mode_residues(prob_oma, stab_poles)

# Extraction of the mode shapes
ms_ema = modeshape_extraction(res, stab_poles, LSCF(), modetype = OMAModes())[1]

# Convert to real mode shapes
ms_ema_real = real_normalization(ms_ema)

# Mode shape scaling for comparison using the modal scale factor
scaling = msf(ms_ema_real, ms_ref[:, 1:size(ms_ema_real, 2)])
ms_ema_scaled = ms_ema_real .* scaling'
```

```julia
#| echo: false
# Mode shapes
fig_mode = Figure()
ax_mode1 = Axis(fig_mode[1, 1], title = "Mode shape 1", ylabel = "Value")
ax_mode2 = Axis(fig_mode[1, 2], title = "Mode shape 2")
ax_mode3 = Axis(fig_mode[2, 1], title = "Mode shape 3", xlabel = "Position (m)", ylabel = "Value")
ax_mode4 = Axis(fig_mode[2, 2], title = "Mode shape 4", xlabel = "Position (m)")

lines!(ax_mode1, x, ms_ref[:, 1], label = "Reference")
lines!(ax_mode1, x, ms_ema_scaled[:, 1], linestyle = :dash, label = "Estimated")
xlims!(ax_mode1, 0, L)
axislegend(ax_mode1, position = :cb)

lines!(ax_mode2, x, ms_ref[:, 2], label = "Reference")
lines!(ax_mode2, x, ms_ema_scaled[:, 2], linestyle = :dash, label = "Estimated")
xlims!(ax_mode2, 0, L)

lines!(ax_mode3, x, ms_ref[:, 3], label = "Reference")
lines!(ax_mode3, x, ms_ema_scaled[:, 3], linestyle = :dash, label = "Estimated")
xlims!(ax_mode3, 0, L)

lines!(ax_mode4, x, ms_ref[:, 4], label = "Reference")
lines!(ax_mode4, x, ms_ema_scaled[:, 4], linestyle = :dash, label = "Estimated")
xlims!(ax_mode4, 0, L)

display(fig_mode);
```

=== Half-spectrum reconstruction

```julia
#| results: hide
# Half-spectrum reconstruction - without residuals
Syy = half_csd_reconstruction(res, stab_poles, prob_oma.freq)

# Half-spectrum reconstruction - with residuals
lr, ur = compute_residuals(prob_oma, res, stab_poles)
Syy2 = half_csd_reconstruction(res, stab_poles, prob_oma.freq, lr = lr, ur = ur)
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Frequency (Hz)", ylabel = "Half-spectrum (dB, ref: 1 m²)", title = "FRF Reconstruction using Sdof method")
lines!(ax, prob_oma.freq, 10log10.(abs.(prob_oma.halfspec[2, 2, :])), label = "Original Half-spectrum")
lines!(ax, prob_oma.freq, 10log10.(abs.(Syy[2, 2, :])); linestyle = :dash, label = "Reconstructed Half-spectrum (no residuals)")
lines!(ax, prob_oma.freq, 10log10.(abs.(Syy2[2, 2, :])); linestyle = :dot, label = "Reconstructed Half-spectrum (with residuals)")
xlims!(ax, prob_oma.freq[1], prob_oma.freq[end])
axislegend(ax; position = :rt)

display(fig);
```

== Covariance-driven Stochastic Subspace Identification

```julia
# Stabilization analysis
sol_stab_cssi = stabilization(prob_oma, 30, CovSSI())

# Plot stabilization diagram
stabilization_plot(sol_stab_cssi)
```

```julia
#| results: hide
# Extraction of stable modes
p_cssi, ms_cssi = modes_extraction(prob_oma, 30, CovSSI())
ms_cssi_real = real_normalization(ms_cssi)

# Mode shape scaling for comparison using the modal scale factor
scaling = msf(ms_cssi_real, ms_ref[:, 1:size(ms_cssi_real, 2)])
ms_cssi_scaled = ms_cssi_real .* scaling'
```

```julia
#| echo: false
# Natural frequencies and damping ratios
fn_cssi, dr_cssi = poles2modal(p_cssi)

fig_f = Figure()
ax_f1 = Axis(fig_f[1, 1], title = "Natural frequencies", xlabel = "Mode ID", ylabel = "Natural frequency (Hz)")
ax_f2 = Axis(fig_f[1, 2], title = "Damping ratios", xlabel = "Mode ID", ylabel = "Damping ratio  (%)")

scatter!(ax_f1, 1:6, ωn[1:6]/2π, marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f1, 1:6, fn_cssi, markersize = 20, label = "Cov-SSI")
axislegend(ax_f1, position = :lt)

scatter!(ax_f2, 1:6, 100ξ*ones(6), marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f2, 1:6, 100dr_cssi, markersize = 20, label = "Cov-SSI")

display(fig_f);
```

```julia
#| echo: false
# Mode shapes
fig_mode = Figure()
ax_mode1 = Axis(fig_mode[1, 1], title = "Mode shape 1", ylabel = "Value")
ax_mode2 = Axis(fig_mode[1, 2], title = "Mode shape 2")
ax_mode3 = Axis(fig_mode[2, 1], title = "Mode shape 3", xlabel = "Position (m)", ylabel = "Value")
ax_mode4 = Axis(fig_mode[2, 2], title = "Mode shape 4", xlabel = "Position (m)")

lines!(ax_mode1, x, ms_ref[:, 1], label = "Reference")
lines!(ax_mode1, x, ms_cssi_scaled[:, 1], linestyle = :dash, label = "Estimated")
xlims!(ax_mode1, 0, L)
axislegend(ax_mode1, position = :cb)

lines!(ax_mode2, x, ms_ref[:, 2], label = "Reference")
lines!(ax_mode2, x, ms_cssi_scaled[:, 2], linestyle = :dash, label = "Estimated")
xlims!(ax_mode2, 0, L)

lines!(ax_mode3, x, ms_ref[:, 3], label = "Reference")
lines!(ax_mode3, x, ms_cssi_scaled[:, 3], linestyle = :dash, label = "Estimated")
xlims!(ax_mode3, 0, L)

lines!(ax_mode4, x, ms_ref[:, 4], label = "Reference")
lines!(ax_mode4, x, ms_cssi_scaled[:, 4], linestyle = :dash, label = "Estimated")
xlims!(ax_mode4, 0, L)

display(fig_mode);
```

== Data-driven Stochastic Subspace Identification

```julia
# Stabilization analysis
sol_stab_dssi = stabilization(prob_oma, 30, DataSSI())

# Plot stabilization diagram
stabilization_plot(sol_stab_dssi)
```

```julia
#| results: hide
# Extraction of stable modes
p_dssi, ms_dssi = modes_extraction(prob_oma, 30, DataSSI())
ms_dssi_real = real_normalization(ms_dssi)

# Mode shape scaling for comparison using the modal scale factor
scaling = msf(ms_dssi_real, ms_ref[:, 1:size(ms_dssi_real, 2)])
ms_dssi_scaled = ms_dssi_real .* scaling'
```

```julia
#| echo: false
# Natural frequencies and damping ratios
fn_dssi, dr_dssi = poles2modal(p_dssi)

fig_f = Figure()
ax_f1 = Axis(fig_f[1, 1], title = "Natural frequencies", xlabel = "Mode ID", ylabel = "Natural frequency (Hz)")
ax_f2 = Axis(fig_f[1, 2], title = "Damping ratios", xlabel = "Mode ID", ylabel = "Damping ratio  (%)")

scatter!(ax_f1, 1:6, ωn[1:6]/2π, marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f1, 1:6, fn_dssi, markersize = 20, label = "Data-SSI")
axislegend(ax_f1, position = :lt)

scatter!(ax_f2, 1:6, 100ξ*ones(6), marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f2, 1:6, 100dr_dssi, markersize = 20, label = "Cov-SSI")

display(fig_f);
```

```julia
#| echo: false
# Mode shapes
fig_mode = Figure()
ax_mode1 = Axis(fig_mode[1, 1], title = "Mode shape 1", ylabel = "Value")
ax_mode2 = Axis(fig_mode[1, 2], title = "Mode shape 2")
ax_mode3 = Axis(fig_mode[2, 1], title = "Mode shape 3", xlabel = "Position (m)", ylabel = "Value")
ax_mode4 = Axis(fig_mode[2, 2], title = "Mode shape 4", xlabel = "Position (m)")

lines!(ax_mode1, x, ms_ref[:, 1], label = "Reference")
lines!(ax_mode1, x, ms_dssi_scaled[:, 1], linestyle = :dash, label = "Estimated")
xlims!(ax_mode1, 0, L)
axislegend(ax_mode1, position = :cb)

lines!(ax_mode2, x, ms_ref[:, 2], label = "Reference")
lines!(ax_mode2, x, ms_dssi_scaled[:, 2], linestyle = :dash, label = "Estimated")
xlims!(ax_mode2, 0, L)

lines!(ax_mode3, x, ms_ref[:, 3], label = "Reference")
lines!(ax_mode3, x, ms_dssi_scaled[:, 3], linestyle = :dash, label = "Estimated")
xlims!(ax_mode3, 0, L)

lines!(ax_mode4, x, ms_ref[:, 4], label = "Reference")
lines!(ax_mode4, x, ms_dssi_scaled[:, 4], linestyle = :dash, label = "Estimated")
xlims!(ax_mode4, 0, L)

display(fig_mode);
```
