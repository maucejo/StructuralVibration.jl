#import "/_lib/ui.typ": *
#show: page.with(
  title: [Noise estimation & denoising],
  summary: "Estimate the noise level of a signal and recover the underlying clean signal.",
)
#metadata((title: "Noise estimation & denoising", summary: "Estimate the noise level of a signal and recover the underlying clean signal.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

Noise estimation and denoising are important steps in signal processing, especially in the context of structural vibration analysis. Noise can obscure the underlying signal, making it difficult to extract meaningful information. For instance, in inverse problems, noise can significantly affects the accuracy of the estimated solution when the system is ill-posed. Another example is Kalman filtering for which the noise covariance matrix is a key parameter.

`StructuralVibration.jl` provides a set of tools for estimating noise in signals and for denoising them. The implemented methods can be applied to real or complex signals.

Here, it is assumed that the noise is additive and Gaussian. This means that the noisy signal on a sensor $i$, $bm(y)_i$, can thus be modeled as the sum of a noise-free signal $bm(x)_i$ and a noise term $bm(n)_i$:
$
bm(y)_i = bm(x)_i + bm(n)_i,
$
where $bm(n)_i$ is a zero-mean Gaussian noise with covariance matrix $bm(R)_i$. A common assumption is that the noise covariance matrix is isotropic, implying that:
$
bm(R)_i = sigma_i^2 bm(I)_n,
$
where $sigma_i^2$ is the noise variance on the channel $i$ and $bm(I)$ is the identity matrix of size $n$ (the number of samples in the signal).

= Noise estimation

Noise estimation is the process of quantifying the level of noise present in a signal. This can be done using various methods, such as statistical analysis, spectral analysis, or model-based approaches. In `StructuralVibration.jl`, two main strategies are available for noise estimation:

- Regularization-based : These methods involve the resolution of an optimization problem.
- Filtering-based : These methods are based on a careful analysis of the statistics of a noisy signal and do not involve optimization.

== Estimation methods

=== Regularization-based noise estimation <sec-reg>

Regularization-based noise estimation methods involve solving an optimization problem to estimate the noise variance associated to each measurement channel. The optimization problem is typically formulated as a minimization of a cost function that balances the fidelity to the data and a regularization term.

From a general perspective, the denoising problem can be formulated as:
$
hat(bm(x))_i = limits(upright("argmin"))_(bm(x)_i) bar.v.double bm(y)_i - bm(x)_i bar.v.double_2^2 + lambda bar.v.double bm(D) bm(x)_i bar.v.double_2^2,
$
where $bm(D)$ is generally the second order finite difference operator, $lambda$ is a regularization parameter.

The solution of the previous optimization problem is given by:
$
hat(bm(x))_i = (bm(I) + lambda bm(D)^top bm(D))^(- 1) bm(y)_i,
$

A classical estimator of the noise variance is the biased sample variance given by:
$
hat(sigma)_i^2 = 1 / n bar.v.double bm(y)_i - hat(bm(x))_i bar.v.double_2^2 .
$

The main point here is to find an appropriate regularization parameter $lambda$. In the literature, several methods have been proposed to estimate the regularization parameter. In this package, the following methods are implemented:

- Bayesian regularization @aucejo2025 @aucejo2027 (default)
- Generalized Cross Validation (GCV) @garcia2010
- L-curve method @hansen2001

#note[
In practice, this estimator can be computed without computing the denoised signal $hat(bm(x))_i$ explicitly. To do so, the implementation makes use of the discrete cosine transform (DCT).
]

#note(title: [Scaling with respect to the signal amplitude])[
The level of a vibration signal strongly depends on the measured quantity and on its unit: the mean power of a displacement of a few micrometers expressed in meters is about $10^(- 12)$ m$""^2$, while that of an acceleration in m/s$""^2$ can exceed 1. The estimation must give equivalent results in both cases.

By default, `BayesianEst()` relies on weakly informative inverse-gamma priors, `InvGammaPrior()`, on the variances of the signal and of the noise. These priors have a scale parameter $beta$, which is homogeneous to a variance and must remain negligible compared to the variances to be estimated. A fixed value cannot satisfy this condition for all signals: $beta = 10^(- 10)$ is negligible for the acceleration above, but not for the displacement, whose noise variance would be largely overestimated. The scale is therefore defined, for each channel, relative to the mean power $P_i$ of the noisy signal:
$
beta_i = 10^(- 10) P_i,quad upright("with") quad P_i = 1 / n bar.v.double bm(y)_i bar.v.double_2^2 .
$

This is equivalent to normalizing the signal to unit mean power, $bm(y)_i\/sqrt(P_i)$, performing the estimation with $beta = 10^(- 10)$, and multiplying the resulting variance by $P_i$. The signal itself is not modified and the variance is returned in the squared unit of the signal, so that no prior normalization is required from the user. In particular, multiplying the signal by a factor $a$ multiplies the estimated variance by $a^2$.

The other methods do not involve any absolute scale and need no such scaling. The same priors are used for signal denoising by `BayesDenoising()` and, through the estimation of the measurement noise variance, by `KalmanDenoising()`.
]

#important(title: [Sampling of the signal])[
All these methods separate the noise from the signal by assuming that the noise-free signal varies smoothly from one sample to the next. If the time or frequency step is too coarse, e.g.~when sharp resonances are described by a few frequency lines, a part of the signal is mistaken for noise and the variance is overestimated. In that case, `DerricoEst()` is generally less sensitive to the sampling.
]

=== Filtering-based noise estimation

Heuristic-based noise estimation methods are based on a careful analysis of the statistics of a noisy signal and often rely on the assumption that the noise is Gaussian. These methods do not involve optimization and are typically faster than regularization-based methods. They can be used to estimate the noise variance directly from the noisy signal. `StructuralVibration.jl` implements the method proposed John D'Errico in the Matlab function `estimatenoise.m` @derrico2023

== API

#strong[Data types]

#api("BayesianEst")[
```julia
#| echo: false
#| results: typst
apidoc(@doc BayesianEst)
```
]

#api("GCVEst")[
```julia
#| echo: false
#| results: typst
apidoc(@doc GCVEst)
```
]

#api("LCurveEst")[
```julia
#| echo: false
#| results: typst
apidoc(@doc LCurveEst)
```
]

#api("DerricoEst")[
```julia
#| echo: false
#| results: typst
apidoc(@doc DerricoEst)
```
]

#strong[Related function]

#api("varest")[
```julia
#| echo: false
#| results: typst
apidoc(@doc varest)
```
]

== Example

```julia
#| results: hide
using Statistics

# Beam definition
L = 1.
b = 3e-2
h = 1e-2
E = 2.1e11
ρ = 7850.
ξn = 1e-2
S = b*h
Iz = b*h^3/12.

beam = Beam(L, S, Iz, E, ρ)

# Measurement mesh
Δx = 5e-2
Npoint = 20
Xm = LinRange(Δx, L - Δx, Npoint)

# Modes calculation
ωn, kn = modefreq(beam, 2000.)
ϕm = modeshape(beam, kn, Xm)
ϕe = modeshape(beam, kn, Xm[13])

# Modal model
Kn, Mn, Cn = modal_matrices(ωn, ξn)

# Excitation
tmax = 0.5
nt = 10_000
t = LinRange(0., tmax, nt)

harmo = SineWave(1e4, 0., tmax, 2π*10.)
F = excitation(harmo, t)
Fn = ϕe'*F'

# Solution calculation
u0 = (zeros(length(ωn)), zeros(length(ωn)))
prob = DirectTimeProblem(Kn, Mn, Cn, Fn, u0, t)
u = ϕm*solve(prob).u

# Signal corruption - Additive Gaussian White Noise
SNR_ref = 25.
y = agwn(u, SNR_ref)

# Variance estimation - Average over all channels
v0 = varest(y, BayesianEst())
SNR_est0 = mean(estimated_SNR(y, v0))

v1 = varest(y, GCVEst())
SNR_est1 = mean(estimated_SNR(y, v1))

v2 = varest(y, LCurveEst())
SNR_est2 = mean(estimated_SNR(y, v2))

v3 = varest(y, DerricoEst())
SNR_est3 = mean(estimated_SNR(y, v3))
```

```julia
#| echo: false
#| results: typst
#| label: tbl-8
#| tbl-caption: Noise variance estimation
s0 = round(SNR_est0, digits = 2)
s1 = round(SNR_est1, digits = 2)
s2 = round(SNR_est2, digits = 2)
s3 = round(SNR_est3, digits = 2)

table_noise = begin
    data = ["$SNR_ref dB" "$s0 dB" "$s1 dB" "$s2 dB" "$s3 dB"]
    header = ["Reference", "Bayesian", "GCV", "L-curve", "D'Errico"]
    pretty_table(
      data,
      column_labels = header,
      alignment = :c
    )
end
```

= Signal denoising

Signal denoising is the process of removing noise from a signal to recover the underlying clean signal. This can be done using various methods, such as filtering, wavelet transforms, or model-based approaches. In `StructuralVibration.jl`, the denoising process is typically performed using the same methods as those used for noise estimation. As for noise estimation, the proposed methods can be applied to real or complex signals.

== Denoising methods

`StructuralVibration.jl` proposes two main methods for denoising signals:

- Regularization-based denoising: This method involves solving an optimization problem to estimate the noise-free signal. The optimization problem is typically formulated as a minimization of a cost function that balances the fidelity to the data and a regularization term.

- Filtering-based denoising: This method is based on the implementation of a Kalman filter, which is a recursive algorithm that estimates the state of a dynamic system from a series of noisy measurements.

=== Regularization-based denoising

Regularization-based denoising consists in solving the minimization problem defined in #link(<sec-reg>)[Regularization-based noise estimation]. This implies a proper estimation of the regularization parameter $lambda$. Similar to the noise estimation process, three methods are available for estimating the regularization parameter, namely Bayesian regularization, GCV and L-curve methods. For the Bayesian approach, the denoised signal is the maximum a posteriori estimate obtained with the optimal regularization parameter $hat(lambda)$.

=== Filtering-based denoising

#note[
  The filtering-based denoising can be applied to real or complex signals. In the case of complex signals, the notation $bm(x)^sf(H)$ must be understood as the transpose for real-valued signals and as the Hermitian transpose for complex signals.
]

As stated above, filtering-based denoising is based on the implementation of a Kalman filter. For denoising problems, the Kalman filter is based on the following state-space model:
$
cases(
  bm(x)_(k + 1) = bm(x)_k + bm(w)_k,
  bm(y)_k = bm(x)_k + bm(n)_k,
)
$
where $bm(x)_k$ is the state vector (clean signal) at time $k$, $bm(y)_k$ is the measurement vector at time $k$, $bm(w)_k$ is the process noise, and $bm(n)_k$ is the measurement noise. The process noise is assumed to be zero-mean Gaussian with constant covariance matrix $bm(Q)$, and the measurement noise is assumed to be zero-mean Gaussian with constant covariance matrix $bm(R)$.

Practically, a Kalman filter is implemented in two steps:

+ #strong[Prediction step]: The state vector and its covariance matrix are predicted based on the knowledge of the solution at the previous step.
  $
  tilde(bm(x))_k & = hat(bm(x))_(k - 1)\
  tilde(bm(P))_k & = hat(bm(P))_(k - 1) + bm(Q),
  $
  where $tilde(bm(x))_k$ is the predicted state vector, $hat(bm(x))_(k - 1)$ is the estimated state vector at step $k - 1$, $tilde(bm(P))_k$ is the predicted covariance matrix, and $hat(bm(P))_(k - 1)$ is the estimated covariance matrix at step $k - 1$.

+ #strong[Update step]: The state vector and its covariance matrix are updated based on the measurement at the current step.
  $
  bm(i)_k & = bm(y)_k - tilde(bm(x))_k\
  bm(S)_k & = tilde(bm(P))_k + bm(R)\
  bm(K)_k & = tilde(bm(P))_k bm(S)_k^(- 1)\
  hat(bm(x))_k & = tilde(bm(x))_k + bm(K)_k bm(i)_k\
  hat(bm(P))_k & = (bm(I) - bm(K)_k) tilde(bm(P))_k,
  $
  where $hat(bm(x))_k$ is the updated state vector, $hat(bm(P))_k$ is the updated covariance matrix and $bm(K)_k$ is the Kalman gain, $bm(i)_k$ is the innovation vector and $bm(S)_k$ is the innovation covariance matrix.

For a successful denoising process, the Kalman filter requires a proper tuning of the noise covariance matrices $bm(Q)$ and $bm(R)$ as wel as a proper initialization of the state vector and its covariance matrix.

Here, the measurement noise covariance matrix $bm(R)$ is estimated using the methods described in the previous section. The process noise covariance matrix $bm(Q)$ is assumed to be isotropic and its variance $sigma_x^2$ results from the resolution of the following optimization problem:
$
hat(sigma)_x^2 = limits(upright("argmin"))_(sigma_x^2) sum_(i = 1)^N [log det bm(S)_k + bm(i)_k^sf(H) bm(S)_k^(- 1) bm(i)_k],
$
where $N$ is the length of the measurement sequence.

In addition to the filtering step, a smoothing step can be added. In the present case, a Rauch-Tung-Striebel (RTS) smoother is used. From a practical point of view, the RTS smoother is implemented as a post-processing step that uses the Kalman filter output to improve the estimate of the state vector. The RTS smoother is based on the following equations:
$
hat(bm(x))_k^s & = hat(bm(x))_k + bm(K)_k (hat(bm(x))_(k + 1)^s - hat(bm(x))_k)\
hat(bm(P))_k^s & = hat(bm(P))_k + bm(K)_k (hat(bm(P))_(k + 1)^s - hat(bm(P))_k) bm(K)_k^sf(H)\
bm(K)_k & = hat(bm(P))_k (hat(bm(P))_k + bm(Q))^(- 1),
$
where $hat(bm(x))_k^s$ is the smoothed state vector, $hat(bm(P))_k^s$ is the smoothed covariance matrix, and $bm(K)_k$ is the Kalman gain.

== API

#strong[Data types]

#api("BayesDenoising")[
```julia
#| echo: false
#| results: typst
apidoc(@doc BayesDenoising)
```
]

#api("GCVDenoising")[
```julia
#| echo: false
#| results: typst
apidoc(@doc GCVDenoising)
```
]

#api("LCurveDenoising")[
```julia
#| echo: false
#| results: typst
apidoc(@doc LCurveDenoising)
```
]

#api("KalmanDenoising")[
```julia
#| echo: false
#| results: typst
apidoc(@doc KalmanDenoising)
```
]

#strong[Related function]

#api("denoising")[
```julia
#| echo: false
#| results: typst
apidoc(@doc denoising)
```
]

== Example

```julia
#| results: hide
# Beam definition
L = 1.
b = 3e-2
h = 1e-2
E = 2.1e11
ρ = 7850.
ξn = 1e-2
S = b*h
Iz = b*h^3/12.

beam = Beam(L, S, Iz, E, ρ)

# Measurement mesh
Δx = 5e-2
Npoint = 20
Xm = LinRange(Δx, L - Δx, Npoint)

# Modes calculation
ωn, kn = modefreq(beam, 2000.)
ϕm = modeshape(beam, kn, Xm)
ϕe = modeshape(beam, kn, Xm[13])

# Modal model
Kn, Mn, Cn = modal_matrices(ωn, ξn)

# Problem definition & solution
tmax = 0.1
nt = 5_000
t = LinRange(0., tmax, nt)

harmo = SineWave(1e4, 0., tmax, 2π*10.)
F = excitation(harmo, t)
Fn = ϕe'*F'

u0 = (zeros(length(ωn)), zeros(length(ωn)))
prob = DirectTimeProblem(Kn, Mn, Cn, Fn, u0, t)
sol = solve(prob)

u = ϕm*sol.u

# Gaussian White Noise
snr_dB = 10.
y = agwn(u, snr_dB)

# Regularization denoising
yc_bayes = denoising(y, BayesDenoising())
yc_gcv = denoising(y, GCVDenoising())
yc_lcurve = denoising(y, LCurveDenoising())

# Kalman denoising
yc_kalman = denoising(y, KalmanDenoising())
yc_rts = denoising(y, KalmanDenoising(rts = true))
```

```julia
#| echo: false
fig = Figure()
Label(fig[0, 1:2], "Regularization Denoising", fontsize = 22)
ax1 = Axis(fig[1, 1], title = "Node 4", ylabel = "Displacement (m)")
ax2 = Axis(fig[2, 1], title = "Node 13", xlabel = "Time (s)", ylabel = "Displacement (m)")
lines!(ax1, t, y[4, :], color = (:blue, 0.1), label = "Noisy signal", transparency = true)
lines!(ax1, t, u[4, :], label = "Reference")
lines!(ax1, t, yc_bayes[4, :], color = :orange, linewidth = 2, linestyle = :dot, label = "Bayesian")
lines!(ax1, t, yc_gcv[4, :], color = :red, linewidth = 2, linestyle = :dash, label = "GCV")
lines!(ax1, t, yc_lcurve[4, :], color = :green, linewidth = 2, linestyle = :dashdot, label = "LCurve")
xlims!(ax1, 0., tmax)

lines!(ax2, t, y[13, :], color = (:blue, 0.1), label = "Noisy signal", transparency = true)
lines!(ax2, t, u[13, :], label = "Reference")
lines!(ax2, t, yc_bayes[13, :], color = :orange, linewidth = 2, linestyle = :dot, label = "Bayesian")
lines!(ax2, t, yc_gcv[13, :], color = :red, linewidth = 2, linestyle = :dash, label = "GCV")
lines!(ax2, t, yc_lcurve[13, :], color = :green, linewidth = 2, linestyle = :dashdot, label = "LCurve")
xlims!(ax2, 0., tmax)

Legend(fig[1:2, 2], ax1)

display(fig);

fig1 = Figure()
Label(fig1[0, 1:2], "Kalman Denoising", fontsize = 22)
ax3 = Axis(fig1[1, 1], title = "Node 4", ylabel = "Displacement (m)")
ax4 = Axis(fig1[2, 1], title = "Node 13", xlabel = "Time (s)", ylabel = "Displacement (m)")
lines!(ax3, t, y[4, :], color = (:blue, 0.1), label = "Noisy signal", transparency = true)
lines!(ax3, t, u[4, :], label = "Reference")
lines!(ax3, t, yc_kalman[4, :], color = :red, linewidth = 2, linestyle = :dash, label = "Kalman")
lines!(ax3, t, yc_rts[4, :], color = :green, linewidth = 2, linestyle = :dashdot, label = "RTS")
xlims!(ax3, 0., tmax)

lines!(ax4, t, y[13, :], color = (:blue, 0.1), label = "Noisy signal", transparency = true)
lines!(ax4, t, u[13, :], label = "Reference")
lines!(ax4, t, yc_kalman[13, :], color = :red, linewidth = 2, linestyle = :dash, label = "Kalman filter")
lines!(ax4, t, yc_rts[13, :], color = :green, linewidth = 2, linestyle = :dashdot, label = "Kalman smoother")
xlims!(ax4, 0., tmax)

Legend(fig1[1:2, 2], ax3)

display(fig1);
```
