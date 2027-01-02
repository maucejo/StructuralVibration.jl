#import "/_lib/ui.typ": *
#show: page.with(
  title: [Digital Signal Processing],
  summary: "Windows, spectra, cross-spectra and FRF estimation, for SISO and MIMO systems.",
)
#metadata((title: "Digital Signal Processing", summary: "Windows, spectra, cross-spectra and FRF estimation, for SISO and MIMO systems.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, FFTW, CairoMakie
```

`StructuralVibration.jl` provides a set of functions complementing the `DSP.jl` to simulate the signal processing pipelines used in structural dynamics applications, such as modal analysis, system identification, and vibration data processing. They can for instance be used to simulate or to process experimental data, which can then be used to validate new algorithms (direct or inverse methods) and to benchmark with existing ones.

= Window functions

The `DSP.jl` package provides a set of window functions that can be used to reduce spectral leakage in the frequency domain. The `StructuralVibration.jl` package exports the window functions defined in `DSP.jl` and provides additional ones for the sake of completeness.

== Windows from DSP.jl

=== Rectangular window

The rectangular window is the simplest window function, which does not modify the signal. It is defined as:
$
w\[n\]= 1,
$
for $n in\[0,N - 1\]$, where $N$ is the length of the window.

The rectangular window is generally not recommended for spectral analysis, as it introduces significant spectral leakage. It is mainly used for testing purposes or when no windowing is required (such as impact testing for sufficiently long acquisition duration).

==== API

#api("rect")[
```julia
#| echo: false
#| results: typst
apidoc(@doc rect)
```
]

==== Example

```julia
#| results: hide
rectwin = rect(1024)
```

```julia
#| echo: false
fig_rect = Figure()
ax_rect = Axis(fig_rect[1, 1], title = "Rectangular window")
lines!(ax_rect, 0:1023, rectwin)
xlims!(ax_rect, 0, 1023)

display(fig_rect);
```

=== Hann(ing) window

The Hann window is a raised cosine window that tapers the signal at both ends. It is defined as:
$
w\[n\]= 1 / 2 [1 - cos ((2 pi n)/(N - 1))],
$
where $N$ is the length of the window and $n in\[0,N - 1\]$.

==== API

#api("hann")[
```julia
#| echo: false
#| results: typst
apidoc(@doc hanning)
```
]

==== Example

```julia
#| results: hide
hannwin = hanning(1024)
```

```julia
#| echo: false
fig_hann = Figure()
ax_hann = Axis(fig_hann[1, 1], title = "Hann(ing) window")
lines!(ax_hann, 0:1023, hannwin)
xlims!(ax_hann, 0, 1023)

display(fig_hann);
```

=== Hamming window

The Hamming window is a raised cosine window that tapers the signal at both ends. It is defined as:
$
w\[n\]= 0.54 - 0.46 cos ((2 pi n)/(N - 1)),
$
where $N$ is the length of the window and $n in\[0,N - 1\]$.

==== API

#api("hamming")[
```julia
#| echo: false
#| results: typst
apidoc(@doc hamming)
```
]

==== Example

```julia
#| results: hide
hammwin = hamming(1024)
```

```julia
#| echo: false
fig_hamm = Figure()
ax_hamm = Axis(fig_hamm[1, 1], title = "Hamming window")
lines!(ax_hamm, 0:1023, hammwin)
xlims!(ax_hamm, 0, 1023)

display(fig_hamm);
```

=== Tukey window

The Tukey window (also known as the cosine-tapered window) is defined by a tapering parameter $alpha in\[0,1\]$, which controls the proportion of the window that is tapered. The window is defined as:

$
& w\[n\]= 1 / 2 [1 - cos ((2 pi n)/alpha(N - 1))], & 0 lt.eq n < alpha(N - 1)/2\
 & w\[n\]= 1, & alpha(N - 1)/2 lt.eq n lt.eq (N - 1)/2\
 & w\[N - 1 - n\]= w\[n\], & 0 lt.eq n lt.eq alpha(N - 1)/2
$

When $alpha = 0$, the Tukey window becomes a rectangular window, and when $alpha = 1$, it becomes equivalent to a Hann window.

==== API

#api("tukey")[
```julia
#| echo: false
#| results: typst
apidoc(@doc tukey)
```
]

==== Example

```julia
#| results: hide
tukeywin = tukey(1024, 0.5)
```

```julia
#| echo: false
fig_tukey = Figure()
ax_tukey = Axis(fig_tukey[1, 1], title = "Tukey window")
lines!(ax_tukey, 0:1023, tukeywin)
xlims!(ax_tukey, 0, 1023)

display(fig_tukey);
```

=== Cosine window

The cosine window is a raised cosine window that tapers the signal at both ends. It is defined as:
$
w\[n\]= cos ((pi n)/(N - 1) - pi / 2),
$
where $N$ is the length of the window and $n in\[0,N - 1\]$.

==== API

#api("cosine")[
```julia
#| echo: false
#| results: typst
apidoc(@doc cosine)
```
]

==== Example

```julia
#| results: hide
coswin = cosine(1024)
```

```julia
#| echo: false
fig_cos = Figure()
ax_cos = Axis(fig_cos[1, 1], title = "Cosine window")
lines!(ax_cos, 0:1023, coswin)
xlims!(ax_cos, 0, 1023)

display(fig_cos);
```

=== Lanczos window

The Lanczos window is a raised cosine window that tapers the signal at both ends. It is defined as:
$
w\[n\]= upright("sinc") ((2 n)/(N - 1) - 1),
$
where $N$ is the length of the window and $n in\[0,N - 1\]$.

==== API

#api("lanczos")[
```julia
#| echo: false
#| results: typst
apidoc(@doc lanczos)
```
]

==== Example

```julia
#| results: hide
lanczoswin = lanczos(1024)
```

```julia
#| echo: false
fig_lanczos = Figure()
ax_lanczos = Axis(fig_lanczos[1, 1], title = "Lanczos window")
lines!(ax_lanczos, 0:1023, lanczoswin)
xlims!(ax_lanczos, 0, 1023)

display(fig_lanczos);
```

=== Triangular window

The triangular window is a simple window function that tapers the signal at both ends. It is defined as:
$
w\[n\]= 1 - (abs(2 n -(N - 1)))/L,
$
where $L = N\/N + 1$ if $N$ is even/odd and $n in\[0,N - 1\]$.

==== API

#api("triang")[
```julia
#| echo: false
#| results: typst
apidoc(@doc triang)
```
]

```julia
#| results: hide
triangwin = triang(1024)
```

```julia
#| echo: false
fig_triang = Figure()
ax_triang = Axis(fig_triang[1, 1], title = "Triangular window")
lines!(ax_triang, 0:1023, triangwin)
xlims!(ax_triang, 0, 1023)

display(fig_triang);
```

=== Bartlett window

The Bartlett window is a triangular window that tapers the signal at both ends. It is defined as:
$
w\[n\]= (1 - (abs(n - L))/L),
$
where $L = (N - 1)/2$ and $n in\[0,N - 1\]$.

==== API

#api("bartlett")[
```julia
#| echo: false
#| results: typst
apidoc(@doc bartlett)
```
]

==== Example

```julia
#| results: hide
bartlettwin = bartlett(1024)
```

```julia
#| echo: false
fig_bartlett = Figure()
ax_bartlett = Axis(fig_bartlett[1, 1], title = "Bartlett window")
lines!(ax_bartlett, 0:1023, bartlettwin)
xlims!(ax_bartlett, 0, 1023)

display(fig_bartlett);
```

=== Bartlett-Hann window

The Bartlett-Hann window is a raised cosine window that tapers the signal at both ends. It is defined as:
$
w\[n\]= 0.62 - 0.48 abs(n/(N - 1) - 0.5) + 0.38 cos (2 pi [n/(N - 1) - 0.5]),
$
where $n in\[0,N - 1\]$.

==== API

#api("bartlett_hann")[
```julia
#| echo: false
#| results: typst
apidoc(@doc bartlett_hann)
```
]

==== Example

```julia
#| results: hide
barthannwin = bartlett_hann(1024)
```

```julia
#| echo: false
fig_bartlett_hann = Figure()
ax_bartlett_hann = Axis(fig_bartlett_hann[1, 1], title = "Bartlett-Hann window")
lines!(ax_bartlett_hann, 0:1023, barthannwin)
xlims!(ax_bartlett_hann, 0, 1023)

display(fig_bartlett_hann);
```

=== Gaussian window

The Gaussian window is a raised cosine window that tapers the signal at both ends. It is defined as:
$
w\[n\]= upright("exp") (- ((n - mu)^2)/(2 sigma^2)),
$
where $mu = (N - 1)/2$ is the center of the window, $sigma$ is the standard deviation, and $n in\[0,N - 1\]$.

==== API

#api("gaussian")[
```julia
#| echo: false
#| results: typst
apidoc(@doc gaussian)
```
]

==== Example

```julia
#| results: hide
gaussianwin = gaussian(1024, 0.2)
```

```julia
#| echo: false
fig_gaussian = Figure()
ax_gaussian = Axis(fig_gaussian[1, 1], title = "Gaussian window")
lines!(ax_gaussian, 0:1023, gaussianwin)
xlims!(ax_gaussian, 0, 1023)

display(fig_gaussian);
```

=== Blackman window

The Blackman window is a raised cosine window that tapers the signal at both ends. It is defined as:
$
w\[n\]= 0.42 - 0.5 cos ((2 pi n)/(N - 1)) + 0.08 cos ((4 pi n)/(N - 1)),
$
where $n in\[0,N - 1\]$.

==== API

#api("blackman")[
```julia
#| echo: false
#| results: typst
apidoc(@doc blackman)
```
]

==== Example

```julia
#| results: hide
blackmanwin = blackman(1024)
```

```julia
#| echo: false
fig_blackman = Figure()
ax_blackman = Axis(fig_blackman[1, 1], title = "Blackman window")
lines!(ax_blackman, 0:1023, blackmanwin)
xlims!(ax_blackman, 0, 1023)

display(fig_blackman);
```

=== Kaiser window

The Kaiser window is a raised cosine window that tapers the signal at both ends. It is defined as:
$
w\[n\]= I_0 (pi alpha sqrt(1 - ((2 n)/(N - 1) - 1)^2))\/I_0(pi alpha),
$
where $I_0$ is the modified Bessel function of the first kind, $beta$ is a parameter that controls the shape of the window, and $n in\[0,N - 1\]$.

==== API

#api("kaiser")[
```julia
#| echo: false
#| results: typst
apidoc(@doc kaiser)
```
]

==== Example

```julia
#| results: hide
kaiserwin = kaiser(1024, 0.5)
```

```julia
#| echo: false
fig_kaiser = Figure()
ax_kaiser = Axis(fig_kaiser[1, 1], title = "Kaiser window")
lines!(ax_kaiser, 0:1023, kaiserwin)
xlims!(ax_kaiser, 0, 1023)

display(fig_kaiser);
```

=== DPSS window

The DPSS (Discrete Prolate Spheroidal Sequences) window maximizes the energy concentration in the main lobe. It has no closed form expression and depends on two parameters: the length of the window $N$ and the time-half-bandwidth product $N w$ which controls the energy concentration in the main lobe.

==== API

#api("dpss")[
```julia
#| echo: false
#| results: typst
apidoc(@doc dpss)
```
]

==== Example

```julia
#| results: hide
dpsswin = dpss(1024, 4, 1)
```

```julia
#| echo: false
fig_dpss = Figure()
ax_dpss = Axis(fig_dpss[1, 1], title = "DPSS window")
lines!(ax_dpss, 0:1023, dpsswin[:])
xlims!(ax_dpss, 0, 1023)

display(fig_dpss);
```

== Additional window functions

=== Exponential window

An exponential window is a window function that tapers the signal exponentially. It is defined as:
$
w\[n\]= upright("exp") (- (tau n)/(N - 1)),
$
where $n in\[0,N - 1\]$, $tau = - log(p)$ is the time constant, and $p$ is the percentage of the original value by the end of the acquisition block.

==== API

#api("exponential")[
```julia
#| echo: false
#| results: typst
apidoc(@doc exponential)
```
]

==== Example

```julia
#| results: hide
exponentialwin = exponential(1024, 0.1)
```

```julia
#| echo: false
fig_exponential = Figure()
ax_exponential = Axis(fig_exponential[1, 1], title = "Exponential window")
lines!(ax_exponential, 0:1023, exponentialwin)
xlims!(ax_exponential, 0, 1023)

display(fig_exponential);
```

=== Force window

The force window is a window function particularly useful in impact testing, where the input signal is a short impulse. The force window is the product of two distinct windows. The first one, denoted $w_1\[n\]$, is a rectangular window whose end is tapered by a cosine function, namely:
$
w_1\[n\]= cases(delim: "{", 1\, & 0 lt.eq n < L, cos (pi / 2 ((n - L)/(M - L)))\, & L lt.eq n < M, 0\, & M lt.eq n < N),
$
where $n in\[0,N - 1\]$, $L = p N$ is the width of the window, $M = N upright("min")(1,L\/N + 0.04)$ is the index of the end of the cosine tapering part of the window, and $p$ is the percentage of the length of the data acquisition block.

The second one, denoted $w_2\[n\]$, is the exponentital window defined above. Hence, the force window is defined as:
$
w\[n\]= w_1\[n\]dot.op w_2\[n\],
$
where $w_2\[n\]= upright("exp") (- (tau n)/(N - 1))$, with $tau = - log(p)$.

==== API

#api("force")[
```julia
#| echo: false
#| results: typst
apidoc(@doc force)
```
]

==== Example

```julia
#| results: hide
forcewin = force(1024, 0.2, 1.)
force_expwin = force(1024, 0.2, 0.01)
```

```julia
#| echo: false
fig_force = Figure()
ax_force = Axis(fig_force[1, 1], title = "Force window")
lines!(ax_force, 0:1023, forcewin, label = "exponential_end = 1")
lines!(ax_force, 0:1023, force_expwin, label = "exponential_end = 0.01")
axislegend(ax_force, position = :rt, backgroundcolor = (:white, 0.5),)
xlims!(ax_force, 0, 1023)

display(fig_force);
```

=== Flat-top window

The flat-top window is a window function that window is a partially negative-valued window that has minimal scalloping loss in the frequency domain. It is defined as:
$
w\[n\]= a_0 - a_1 cos ((2 pi n)/(N - 1)) + a_2 cos ((4 pi n)/(N - 1)) - a_3 cos ((6 pi n)/(N - 1)) + a_4 cos ((8 pi n)/(N - 1)),
$
where $n in\[0,N - 1\]$ and $a_0 = 0.21557895$, $a_1 = 0.41663158$, $a_2 = 0.277263158$, $a_3 = 0.083578947$, and $a_4 = 0.006947368$.

==== API

#api("flattop")[
```julia
#| echo: false
#| results: typst
apidoc(@doc flattop)
```
]

==== Example

```julia
#| results: hide
flattopwin = flattop(1024)
```

```julia
#| echo: false
fig_flattop = Figure()
ax_flattop = Axis(fig_flattop[1, 1], title = "Flat-top window")
lines!(ax_flattop, 0:1023, flattopwin)
xlims!(ax_flattop, 0, 1023)

display(fig_flattop);
```

=== Nuttall window

The Nutall window is a window function that returns a Nuttall four-term symmetric Blackman-Harris window. It produces slightly lower sidelobes than Blackman-Harris window. It is defined as:
$
w\[n\]= a_0 - a_1 cos ((2 pi n)/(N - 1)) + a_2 cos ((4 pi n)/(N - 1)) - a_3 cos ((6 pi n)/(N - 1)),
$
where $n in\[0,N - 1\]$ and $a_0 = 0.355768$, $a_1 = 0.487396$, $a_2 = 0.144232$, and $a_3 = 0.012604$.

==== API

#api("nuttall")[
```julia
#| echo: false
#| results: typst
apidoc(@doc nuttall)
```
]

==== Example

```julia
#| results: hide
nuttallwin = nuttall(1024)
```

```julia
#| echo: false
fig_nuttall = Figure()
ax_nuttall = Axis(fig_nuttall[1, 1], title = "Nuttall window")
lines!(ax_nuttall, 0:1023, nuttallwin)
xlims!(ax_nuttall, 0, 1023)

display(fig_nuttall);
```

=== Blackman-Nuttall window

The Blackman-Nuttall window is a window function that is a modified version of the exact Blackman window. It is defined as:
$
w\[n\]= a_0 - a_1 cos ((2 pi n)/(N - 1)) + a_2 cos ((4 pi n)/(N - 1)) - a_3 cos ((6 pi n)/(N - 1)),
$
where $n in\[0,N - 1\]$ and $a_0 = 0.3635819$, $a_1 = 0.4891775$, $a_2 = 0.1365995$, and $a_3 = 0.0106411$.

==== API

#api("blackman_nuttall")[
```julia
#| echo: false
#| results: typst
apidoc(@doc blackman_nuttall)
```
]

==== Example

```julia
#| results: hide
blackman_nuttallwin = blackman_nuttall(1024)
```

```julia
#| echo: false
fig_blackman_nuttall = Figure()
ax_blackman_nuttall = Axis(fig_blackman_nuttall[1, 1], title = "Blackman-Nuttall window")
lines!(ax_blackman_nuttall, 0:1023, blackman_nuttallwin)
xlims!(ax_blackman_nuttall, 0, 1023)

display(fig_blackman_nuttall);
```

=== Blackman-Harris window

The Blackman-Harris window is a window function that is another modified version of the exact Blackman window. It is defined as:
$
w\[n\]= a_0 - a_1 cos ((2 pi n)/(N - 1)) + a_2 cos ((4 pi n)/(N - 1)) - a_3 cos ((6 pi n)/(N - 1)),
$
where $n in\[0,N - 1\]$ and $a_0 = 0.35875$, $a_1 = 0.48829$, $a_2 = 0.14128$, and $a_3 = 0.01168$.

==== API

#api("blackman_harris")[
```julia
#| echo: false
#| results: typst
apidoc(@doc blackman_harris)
```
]

==== Example

```julia
#| results: hide
blackman_harriswin = blackman_harris(1024)
```

```julia
#| echo: false
fig_blackman_harris = Figure()
ax_blackman_harris = Axis(fig_blackman_harris[1, 1], title = "Blackman-Harris window")
lines!(ax_blackman_harris, 0:1023, blackman_harriswin)
xlims!(ax_blackman_harris, 0, 1023)

display(fig_blackman_harris);
```

=== Parzen window

The parzen window is a window function is defined as:
$
w\[n\]= cases(delim: "{", 1 - 6 ((2 abs(n - M))/N)^2 (1 - (2 abs(n - M))/N) & 0 lt.eq abs(n - M) lt.eq M / 2, 2 (1 - (2 abs(n - M))/N)^3 & M / 2 < abs(n - M) lt.eq M)
$
where $M = (N - 1)/2$ and $n in\[0,N - 1\]$.

==== API

#api("parzen")[
```julia
#| echo: false
#| results: typst
apidoc(@doc parzen)
```
]

==== Example

```julia
#| results: hide
parzenwin = parzen(1024)
```

```julia
#| echo: false
fig_parzen = Figure()
ax_parzen = Axis(fig_parzen[1, 1], title = "Parzen window")
lines!(ax_parzen, 0:1023, parzenwin)
xlims!(ax_parzen, 0, 1023)

display(fig_parzen);
```

=== Planck-taper window

The Planck-taper window is a window function that is defined as:
$
w\[n\]= cases(delim: "{", 0\, & n = 0, (1 + upright("exp") ((epsilon.alt N)/n - (epsilon.alt N)/(epsilon.alt N - n)))\, & 1 lt.eq n < epsilon.alt N, 1\, & epsilon.alt N lt.eq n < N\/2, w\[N - n\]\, & 0 lt.eq n < N\/2),
$
where $n in\[0,N - 1\]$ and $epsilon.alt$ is a parameter, defined in \[0, 1\] that controls the amount of tapering

==== API

#api("planck")[
```julia
#| echo: false
#| results: typst
apidoc(@doc planck)
```
]

==== Example

```julia
#| results: hide
planckwin = planck(1024, 0.1)
```

```julia
#| echo: false
fig_planck = Figure()
ax_planck = Axis(fig_planck[1, 1], title = "Planck-taper window")
lines!(ax_planck, 0:1023, planckwin)
xlims!(ax_planck, 0, 1023)

display(fig_planck);
```

=== Flat triangular window

The flat triangular window is a window function that is defined as:
$
w\[n\]= cases(delim: "{", 1 & 0 lt.eq n < L, (N - n)/(N - L) & L lt.eq n lt.eq N),
$
where $n in\[0,N - 1\]$ and $L = p N$ is the width of the flat part of the window, with $p$ being the percentage of the length of the data acquisition block.

==== API

#api("planck")[
```julia
#| echo: false
#| results: typst
apidoc(@doc flattri)
```
]

==== Example

```julia
#| results: hide
flattriwin = flattri(1024, 0.25)
```

```julia
#| echo: false
fig_flattri = Figure()
ax_flattri = Axis(fig_flattri[1, 1], title = "Flat triangular window")
lines!(ax_flattri, 0:1023, flattriwin)
xlims!(ax_flattri, 0, 1023)

display(fig_flattri);
```

== Choice of a window function

The choice of a window function depends on the application and the desired properties of the window @mpi2017 @polytec2019 @avitabile2018. Here are some general guidelines for the main windows used in structural dynamics applications:

- #strong[Rectangular window]: This window is suitable for signals which are periodic in the acquisition window or for non-periodic signals which tend to 0 whithin the time window (such as impact testing).

- #strong[Hann window]: This window is suitable for noisy signals. It is generally used with random signal due to its moderate impact on the frequency resolution and amplitude accuracy of porcessed signals.

- #strong[Hamming window]: This window is used in case of noisy measured signals as the Hann windows. However, contrary to the Hann window, the Hamming window doesn't reach zero at its both ends.

- #strong[Tukey window]: This window is generally used to analyze transient data due to its shape, since it limits the alteration of the amplitude of transient signals.

- #strong[Blackman-Harris window]: This window is suitable for periodic measurement signals.

- #strong[Flat-top window]: This window is suitable for a calibration purposes (good reproduction of the amplitude height) and for measurements with sine excitation. However, it is not suitable for very noisy measurement signals.

- #strong[Force window]: This window is an effective mechanism for reducing noise on the input channel when the input signal is impulsive.

- #strong[Exponential window]: This window is suitable for transient signals that decay to zero, such as acceleration signal in impact testing.

= Anti-aliasing filter

Anti-aliasing filtering is a technique used to prevent aliasing, which occurs when high-frequency components of a signal are misrepresented as lower-frequency components due to insufficient sampling. The `anti_alias` function in `StructuralVibration.jl` applies a high-order low-pass filter to the signal whose cut-off frequency is the Nyquist frequency. The proposed filter is designed using the Remez exchange algorithm implemented in `DSP.jl`.

== API

#api("anti_alias")[
```julia
#| echo: false
#| results: typst
apidoc(@doc anti_alias)
```
]

== Example

```julia
#| results: hide
# Time parameters
Δt = 1e-4
t = 0.:Δt:10.
fs = 1/Δt

# Signal
nt = length(t)
y = randn(nt)

# filtered signal
yf = anti_alias(y, 2500., fs = fs)
```

```julia
#| echo: false
freq = rfftfreq(nt, fs)
fig_a = Figure()
ax_a1 = Axis(fig_a[1, 1], xlabel = "Time (s)", ylabel = "Signal", title = "Original data")
ax_a2 = Axis(fig_a[2, 1], xlabel = "Frequency (Hz)", ylabel = "Amplitude (dB)")
lines!(ax_a1, t, y, label = "Original signal")
xlims!(ax_a1, 0., t[end])

lines!(ax_a2, freq, 10log10.(abs.(rfft(y))), label = "FFT")
xlims!(ax_a2, 0., freq[end])

display(fig_a);

fig_b = Figure()
ax_b1 = Axis(fig_b[1, 1], xlabel = "Time (s)", ylabel = "Signal", title = "Filtered data")
ax_b2 = Axis(fig_b[2, 1], xlabel = "Frequency (Hz)", ylabel = "Amplitude (dB)")
lines!(ax_b1, t, yf, label = "Filtered signal")
xlims!(ax_b1, 0., t[end])

lines!(ax_b2, freq, 10log10.(abs.(rfft(yf))), label = "FFT")
xlims!(ax_b2, 0., freq[end])

display(fig_b);
```

= Function estimation

Several functions can be estimated from the time domain data when operating in the frequency domain.

The `StructuralVibration.jl` package provides functions to estimate some of the most common functions used in structural dynamics applications. All the functions listed below are based on the Welch's method and include the option to use a window function (+ its correction factor) to reduce spectral leakage and signal overlapping to reduce the variance of the estimated function or to compensate for the windowing effect.

== Acquisition parameters

When acquiring data, the user has to define the sample rate $f_s$ and the block size $b_s$. The sample rate is the number of samples per second (in Hz), and the block size is the number of samples in each block. The block size is usually a power of 2, which allows for efficient computation of the FFT. From these two parameters, it is posiible to define the following parameters:

- #strong[Sampling period]: The sampling period (in s) is the time between two consecutive samples. It is defined as:
  $
  Delta t = 1 / f_s .
  $

- #strong[Acquisition duration]: The acquisition duration (in s) is the time taken to acquire a block of data. It is defined as:
  $
  T = b_s Delta t = b_s / f_s .
  $

- #strong[Frequency resolution]: The frequency resolution (in Hz) is the smallest frequency difference that can be resolved in the frequency domain. It is defined as:
  $
  Delta f = f_s / b_s .
  $

- #strong[Maximum frequency]: The maximum frequency (in Hz) is the highest frequency that can be resolved in the frequency domain and satisfying the Nyquist theorem. It is defined as:
  $
  f_(m a x) = f_s / 2.56 .
  $

All these parameters are implemented in the `FFTParameters` struct, which is used in the functions to estimate the functions listed below.

#api("FFTParameters")[
```julia
#| echo: false
#| results: typst
apidoc(@doc FFTParameters)
```
]

== Response spectrum

The response spectrum is basically the Fourier transform of the response of a system to a given input.

=== API

#api("spectrum")[
```julia
#| echo: false
#| results: typst
apidoc(@doc spectrum)
```
]

=== Example

```julia
#| results: hide
using FFTW

# Structural parameters
m = 1.
f0 = 25.
ξ = 0.1

sdof = Sdof(m, f0, ξ)

# Acquisition parameters
sample_rate = 256
block_size = 1024
fft_params = FFTParameters(sample_rate, block_size)
freq = fft_params.freq
t = fft_params.t

# Excitation signal generation
F0 = 10.
chirp = SweptSine(F0, t[1], 0.8t[end], freq[1], freq[end], zero_end = true)
x = excitation(chirp, t)

# Reference signal
prob = SdofForcedTimeProblem(sdof, [0., 0.], t, x)
y = solve(prob).u

# Frequency domain
Fx = Fx = rfft(x)[1:length(freq)]/block_size
Fx[2:end] .*= 2.

# Response spectrum
prob_y = SdofFrequencyProblem(sdof, freq, Fx)
u = solve(prob_y).u

# Spectrum stimation
uest = spectrum(y, block_size, rect, fs = sample_rate)[1]
```

```julia
#| echo: false
fig_u = Figure()
ax_u = Axis(fig_u[1, 1], xlabel = "Frequency (Hz)", ylabel = "Amplitude (dB)")
lines!(ax_u, freq, 20log10.(abs.(u)), label = "Reference")
lines!(ax_u, freq, 20log10.(abs.(uest)), linestyle = :dash, label = "Estimated")
axislegend(ax_u, position = :rt, backgroundcolor = (:white, 0.5),)
xlims!(ax_u, 0., 50.)
ylims!(ax_u, -110., -80.)

display(fig_u);
```

== Autopower & Cross Spectral Density functions

Autopower functions are used to estimate the power of a signal in the frequency domain. `StructuralVibration.jl` allows to compute the following autopower functions:

- Autopower Spectrum
- Autopower Linear
- Autopower Power Spectral Density (PSD)
- Autopower Energy Spectral Density (ESD)

Cross Spectral Density (CSD) functions are used to estimate the relationship between two signals in the frequency domain. `StructuralVibration.jl` allows to compute the following CSD functions using various scaling options:

- Cross Spectral Density (CSD)
- Cross Linear
- Cross Power Spectral Density (CPSD)
- Cross Energy Spectral Density (CESD)

#note[
For a detailed discussion on the differences between these functions, please refer to this excellent blogpost #link("https://community.sw.siemens.com/s/article/the-autopower-function-demystified")[The Autopower function… Demystified!].
]

=== API

#api("welch")[
```julia
#| echo: false
#| results: typst
apidoc(@doc welch)
```
]

#api("csd")[
```julia
#| echo: false
#| results: typst
apidoc(@doc csd)
```
]

=== Example

This example is based on the one provided in the `DSP.jl` documentation. It generates a signal composed of two sine waves at 100 Hz and 150 Hz with amplitudes equal to 1 and 2 respectively, and then estimates the power spectral density using the Welch method.

```julia
#| results: hide
import DSP

# Acquisition parameters
fs = 1000
bs = 100

fft_params = FFTParameters(fs, bs)
freq = fft_params.freq
t = (1:fs)/fs

# Signal generation
f = [100 150]                      # 100Hz & 150Hz frequencies
A = [1; 2]                         # Amplitudes
x = sin.(2π*f.*t)*A + randn(1000)

# PSD estimation from DSP.jl
psd = DSP.welch_pgram(x, bs; fs = fs, window = hamming)
pxx_ref = DSP.power(psd)

# PSD estimation from StructuralVibration.jl
pxx = welch(x, bs, hamming, fs = fs, overlap = 0.5)[1]
pxx_csd = csd(x, x, bs, hamming, fs = fs, overlap = 0.5)[1]
```

```julia
#| echo: false
fig_pxx = Figure()
ax_pxx = Axis(fig_pxx[1, 1], xlabel = "Frequency (Hz)", ylabel = "Amplitude (dB)")
lines!(ax_pxx, freq, 10log10.(pxx_ref)[1:length(pxx)], label = "DSP.jl")
lines!(ax_pxx, freq, 10log10.(pxx), linestyle = :dash, label = "welch - StructuralVibration.jl")
lines!(ax_pxx, freq, 10log10.(abs.(pxx_csd)), linestyle = :dot, label = "csd - StructuralVibration.jl")
axislegend(ax_pxx, position = :rt, backgroundcolor = (:white, 0.5),)
xlims!(ax_pxx, 0., freq[end])

display(fig_pxx);
```

== Octave and fractional-octave bands <sec-octave>

The spectra used in acoustics and in vibration comfort or environmental testing are often given in bands of constant relative width. For bands of width $1\/b$ octave, IEC 61260-1 @iec61260 defines the exact mid-band frequencies $f_c$ from the octave ratio $G = 10^(3\/10)$ and the reference frequency $f_r = 1000$ Hz:
$
f_c = cases(f_r G^(k\/b) & "if" b "is odd", f_r G^((2 k + 1)\/(2 b)) & "if" b "is even"),quad f_l = f_c G^(-1\/(2 b)),quad f_u = f_c G^(1\/(2 b)),
$
where $k$ is an integer, and $f_l$ and $f_u$ are the band-edge frequencies. The nominal frequencies (31.5, 63, 125 Hz...) are only labels: the computations are made with the exact frequencies.

`octave_spectrum` integrates the one-sided power spectral density $S_(x x)$ over each band, which gives the mean square value of the signal in the band:
$
p = integral_(f_l)^(f_u) S_(x x)(f) thin d f .
$

Each frequency line represents an interval of width $Delta f$, centered on the line. The lines located at the limit between two bands are shared in proportion to their width in each band, so that the sum of the bands is equal to the integral over the whole range.

The other spectra, such as the autopower spectrum or the complex amplitudes computed by `spectrum` or by a frequency-domain solver, contain the contribution of each line instead of a density. Their type is given by the keyword `scaling`, and the mean square values of the lines of each band are summed:
$
p = 1/B sum_k p_k quad "with" quad p_k = abs(X_k)^2/2 "for a peak amplitude" X_k,
$
where $B$ corrects the effect of the window $w$ applied to the blocks of $N$ samples. These spectra are divided by the sum of the window, for the amplitude of a sine wave to be correct:
$
X_k = 2/(sum_n w_n) sum_(n = 0)^(N - 1) w_n x_n e^(-2 j pi k n\/N) .
$
According to Parseval's theorem, the sum of the mean square values of the lines is then, on average, proportional to the mean square value $x_"rms"^2$ of the signal:
$
sum_k abs(X_k)^2/2 = N (sum_n w_n^2 x_n^2)/(sum_n w_n)^2 approx B thin x_"rms"^2 quad "with" quad B = N (sum_n w_n^2)/(sum_n w_n)^2 .
$

$B$ is the equivalent noise bandwidth of the window, expressed in frequency lines. It is equal to 1 for a rectangular window and to 1.5 for a Hann window, for which the level of the bands would be overestimated by $10 log_10(1.5) = 1.8$ dB without the correction. The window used to compute the spectrum is thus given by the keyword `window`. The spectral densities do not need this correction, since they are already divided by $sum_n w_n^2$.

Finally, the functions of the frequency that are not the spectrum of a signal, such as a FRF, a transmission factor or an absorption coefficient, must be averaged over each band and not summed:
$
x_m = 1/(f_u - f_l) integral_(f_l)^(f_u) x(f) thin d f .
$
This is the purpose of `octave_average`. For a FRF $H$, $x = abs(H)^2$ is averaged.

#warning(title: [Resolution at low frequencies])[
The width of a band is proportional to its mid-band frequency: about $0.70 f_c$ for an octave and $0.23 f_c$ for a one-third octave. The first bands may thus contain too few frequency lines to be reliable. `octave_spectrum` displays a warning if some bands are narrower than three lines, which is a practical threshold and not a requirement of the standard. In this case, increase the block size, or the lower limit of `frange`.
]

#note[
The bands computed from a spectrum are suited to stationary signals. They are not equivalent to the time-domain filters specified by IEC 61260-1, and do not comply with any class of this standard.
]

=== API

#api("Octave, ThirdOctave, FractionalOctave")[
```julia
#| echo: false
#| results: typst
apidoc(@doc FractionalOctave)
```
]

#api("octave_bands")[
```julia
#| echo: false
#| results: typst
apidoc(@doc octave_bands)
```
]

#api("octave_spectrum")[
```julia
#| echo: false
#| results: typst
apidoc(@doc octave_spectrum)
```
]

#api("octave_average")[
```julia
#| echo: false
#| results: typst
apidoc(@doc octave_average)
```
]

=== Example

The one-third-octave spectrum of a pink noise, whose power spectral density decreases by 3 dB per octave, is constant since the width of the bands increases by 3 dB per octave. A sine wave at 250 Hz, of amplitude 0.5, is added to the noise. Its mean square value, equal to 0.125, appears in the corresponding band.

```julia
#| results: hide
using Random

# Acquisition parameters
fs_oct = 8192
bs_oct = 8192
t_oct = (0:2^18 - 1)/fs_oct

# Pink noise and sine wave
noise = ColoredNoise(0., 0., t_oct[end] + 1., 0.3, color = :pink)
x_oct = excitation(noise, t_oct, rng = MersenneTwister(1)) + 0.5sin.(2π*250*t_oct)

# Power spectral density
pxx_oct, freq_oct = welch(x_oct, bs_oct, fs = fs_oct, scaling = :psd)

# Mean square value in the one-third-octave bands from 20 Hz to 2 kHz
p_oct, bands = octave_spectrum(pxx_oct, freq_oct, ThirdOctave(), frange = [20., 2000.])

# Levels, with a reference of 1
L_oct = to_dB(p_oct, type = :power)
```

```julia
#| echo: false
fig_oct = Figure()
ax_oct1 = Axis(fig_oct[1, 1], xlabel = "Frequency (Hz)", ylabel = "PSD (dB ref. 1/Hz)", xscale = log10, xticks = [20, 50, 100, 200, 500, 1000, 2000])
idx_oct = findall(bands.fl[1] .≤ freq_oct .≤ bands.fu[end])
lines!(ax_oct1, freq_oct[idx_oct], to_dB(pxx_oct[idx_oct], type = :power))
xlims!(ax_oct1, bands.fl[1], bands.fu[end])

labels_oct = [isinteger(f) ? string(Int(f)) : string(f) for f in bands.fnom]
ax_oct2 = Axis(fig_oct[2, 1], xlabel = "Nominal mid-band frequency (Hz)", ylabel = "Level (dB ref. 1)", xticks = (eachindex(L_oct), labels_oct), xticklabelrotation = π/4)
barplot!(ax_oct2, eachindex(L_oct), L_oct .+ 40, offset = -40, gap = 0.1)
ylims!(ax_oct2, -40., 0.)

display(fig_oct);
```

The same levels are obtained from another type of spectrum, provided that its scaling and the window are given. Here, the autopower spectrum computed with a Hann window is used:

```julia
pxx_line, _ = welch(x_oct, bs_oct, hanning, fs = fs_oct, scaling = :spectrum)
p_line, _ = octave_spectrum(pxx_line, freq_oct, scaling = :spectrum, window = hanning, frange = [20., 2000.])

maximum(abs, to_dB(p_line, type = :power) - L_oct)     # Maximum difference [dB]
```

The squared magnitude of a FRF is averaged as follows:

```jl
H = solve(SdofFRFProblem(sdof, freq)).u
H2, bands = octave_average(abs2.(H), freq, Octave())
```

== Frequency Response Function

The frequency response function (FRF) is the relation between an input $x$ and the resulting output $y$ of a linear and time-invariant system. Independent of the input, it is an intrinsic property of the system describing its dynamic behavior w.r.t. the frequency.

#note(title: [Convention for the spectra])[
`StructuralVibration.jl` follows the convention of Allemang (University of Cincinnati), in which the second signal of a cross-spectrum is conjugated. For an input $x$ and an output $y$, whose Fourier transforms are $X(omega)$ and $Y(omega)$:
$
& G_(x x)(omega) = E [X X^(*)],quad G_(y y)(omega) = E [Y Y^(*)],\
 & G_(y x)(omega) = E [Y X^(*)],quad G_(x y)(omega) = E [X Y^(*)] = G_(y x)^(*)(omega),
$
where $E\[dot.op\]$ denotes the average over the blocks and $""^(*)$ the complex conjugate. With the notation of the UC short course notes, where $F$ is the force and $X$ the response, $G_(y x)$ is $G_(X F)$ and $G_(x y)$ is $G_(F X)$. This convention is used by `csd`, i.e.~`csd(x, y)` returns $G_(x y)$, and by `tfestimate`. For multichannel signals, `csd(y, y)` returns the Hermitian matrix $bm(G)_(y y) = E [bm(Y) bm(Y)^sf(H)]$.

Some references, such as Bendat and Piersol, conjugate the first signal instead, so that their $G_(x y)$ is the $G_(y x)$ used here.
]

In practice, the FRF is computed from estimators. In `StructuralVibration.jl`, the following estimators are implemented. The estimator is selected by passing the corresponding struct to `tfestimate`, e.g.~`tfestimate(x, y, bs, H2Est())` or `tfestimate(x, y, bs, window_input, window_output, HvEst())`:

- #strong[H1 estimator] (`H1Est()`, default): It is the most common estimator used in structural dynamics. It assumes that the noise only affects the output signal. It is defined as:
  $
  H_1(omega) = (G_(y x)(omega))/(G_(x x)(omega)) .
  $

  Generally, the $H_1$ estimator estimates the anti-resonances better than the resonances @simcenter2020. Furthermore, as the number of averages increases, the $H_1$ estimator converges to the true FRF if the input is not corrupted by noise.

- #strong[H2 estimator] (`H2Est()`): It is used when the noise is assumed to affect the input signal only. It is defined as:
  $
  H_2(omega) = (G_(y y)(omega))/(G_(x y)(omega)) .
  $

  Contrary to the $H_1$ estimator, the $H_2$ estimator estimates the resonances better than the anti-resonances.

- #strong[H3 estimator] (`H3Est()`): It is defined as the arithmetic mean of the H1 and H2 estimators:
  $
  H_3(omega) = (H_1(omega) + H_2(omega))/2 .
  $

  This estimator offers a simple compromise between the $H_1$ and $H_2$ estimators, but it is not as commonly used as the $H_1$ and $H_2$ estimators.

- #strong[Hv estimator] (`HvEst()`): It is used when the noise is assumed to affect both the input and output signals @vold1984. It is the total least-squares solution of the problem, given by the eigenvector $bm(v) =\[v_1,v_2\]^top$ associated with the smallest eigenvalue of the matrix:
  $
  mat(G_(x x)(omega), G_(x y)(omega); G_(y x)(omega), G_(y y)(omega)),quad upright("with") quad H_v (omega) = - v_1^(*) / v_2^(*) .
  $

  For a single input, this eigenvalue problem has a closed-form solution, which is used in practice (see the Hs estimator below with $s = 1$). The magnitude of $H_v$ lies between those of $H_1$ and $H_2$. Because the $H_v$ estimator assumes that the noise levels on the input and output are equal, it depends on the units of the signals: changing the unit of one of them changes the estimate.

- #strong[Hs estimator] (`HsEst(s)`): It generalizes the $H_v$ estimator to a known ratio $s^2$ between the power spectral densities of the noise on the input and on the output @shin2008:
  $
  H_s (omega) = (s^2 G_(y y)(omega)- G_(x x)(omega) + sqrt((s^2 G_(y y) ( omega ) - G_(x x) ( omega ))^2 + 4 s^2 abs(G_(y x) ( omega ))^2))/(2 s^2 G_(x y)(omega)) .
  $

It tends to $H_1$ when $s arrow.r 0$ (no noise on the input), is equal to $H_v$ for $s = 1$, and tends to $H_2$ when $s arrow.r oo$ (no noise on the output).

By default, `HsEst()` uses $s^2 = G_(x x)(omega)\/G_(y y)(omega)$, which amounts to normalizing the input and the output to the same power. The estimate then does not depend on the units of the signals, and reduces to:
$
H_s (omega) = (G_(y x)(omega))/abs(G_(y x) ( omega )) sqrt((G_(y y)(omega))/(G_(x x)(omega))),
$
i.e.~its magnitude is the geometric mean of those of $H_1$ and $H_2$ and its phase is that of $H_1$.

#warning[
Before version 2.1.0, `HvEst()` computed the geometric mean of $H_1$ and $H_2$, which is now given by `HsEst()`.
]

These estimators are generally completed by other information such as the coherence function, which measures how much the output is linearly related to the input. In this sense, it can be an indicator of the quality of the FRF estimate. It can also serve to check the repeatability of individual FRF estimates. It is expressed as:
$
gamma^2(omega) = (abs(G_(y x) ( omega ))^2)/(G_(x x)(omega)G_(y y)(omega)) = (H_1(omega))/(H_2(omega)) .
$

#note[
In absence of averaging, the coherence is equal to 1 over all the frequency range!
]

#warning(title: [Windows applied to the input and output signals])[
`tfestimate` does not apply any correction for the windows, because the FRF is a ratio of spectra:

- #strong[Same window for both signals]: the corrections cancel out.
- #strong[Impact test], with a force window on the input and an exponential window on the output: the two windows must have the same value at the time of the impact, so that the amplitude of the FRF is correct. This is the case for `force` and `exponential` if they have the same end value `exponential_end`. Applying the usual energy corrections would bias the FRF.
- #strong[Random or periodic excitation]: different windows bias the FRF, and the usual corrections do not remove this bias. For a stationary random excitation and a response that is short compared to the block, the $H_1$ estimate is multiplied by $sum_t w_x (t) w_y (t) \/ sum_t w_x^2(t)$, e.g.~by 1/2 for a rectangular window on the input and a Hann window on the output, and the coherence is lower than 1 even without noise. #strong[The same window must be applied to both signals.]
]

#important(title: [Damping added by the exponential window])[
The exponential window $w(t) = e^(- sigma t)$ shifts the poles of the measured system, which overestimates the damping ratios. The poles of the structure are obtained from the identified poles $lambda_i^"id"$ by:
$
lambda_i = lambda_i^"id" + sigma,quad upright("with") quad sigma = - ln(w_"end")/T,
$
where $w_"end"$ is the end value of the window and $T$ its duration. For lightly damped modes, this amounts to subtracting $sigma\/omega_i$ from the damping ratios:

```julia
#| eval: false
win_input(n) = force(n, 0.1, 0.05)
win_output(n) = exponential(n, 0.05)
H, freq, coh = tfestimate(x, y, bs, win_input, win_output, H1Est(), fs = fs)

poles_id = poles_extraction(EMAProblem(H, freq), order, LSCF())

σ = -log(0.05)*fs/(bs - 1)
fn, ξn = poles2modal(poles_id .+ σ)
```
]

=== MIMO systems

The previous expressions are valid for a single input and a single output. When `tfestimate` is applied to signals with several inputs and outputs, two types of estimation are available:

- `SISO()` (default): the FRF of each input/output pair is estimated independently of the other signals, using the previous expressions.
- `MIMO()`: the FRF matrix is estimated from all the signals simultaneously.

The type is an argument of the estimator, e.g.~`tfestimate(x, y, bs, H1Est(MIMO()))` or `tfestimate(x, y, bs, HsEst(0.5, MIMO()))`.

#important(title: [Which type should be used?])[
With a single input, `SISO()` is suitable. When several inputs act simultaneously, `MIMO()` should be used: the SISO estimators assign to each input the part of the response due to the inputs correlated with it, which biases the FRFs. Even with uncorrelated inputs, the SISO estimators treat the contribution of the other inputs as noise.

The MIMO estimation requires inputs that are not fully correlated, and at least as many blocks as inputs. In practice, many more blocks are needed to average out the noise. If the inputs are fully correlated at some frequencies, their contributions cannot be separated: a warning is issued and the minimum-norm solution is returned.
]

#tip(title: [Roving hammer test])[
When the inputs are applied one after the other, each impact point is a separate single-input test. The responses must then be stored in an array of size $(n_o,n_i,n_t)$, where `y[:, i, :]` contains the responses to the force `x[i, :]`. The FRFs are estimated point by point, and the FRFs and the ordinary coherence are both of size $(n_o,n_i,n_f)$:

```julia
#| eval: false
# x: forces (ni x nt) - y: responses (no x ni x nt)
H, freq, coh = tfestimate(x, y, bs, rect, fs = fs)
```

The records of the different impact points should not be concatenated in time before calling `tfestimate` with `SISO()`. The power of each output would then include the responses to all the impact points, so that the coherence would be underestimated (about $1\/n_i$ for responses of similar levels) and the FRFs biased, except with the $H_1$ estimator.
]

For $n_i$ inputs and $n_o$ outputs, the input-output relation is $bm(Y)(omega) = bm(H)(omega)bm(X)(omega)$, and the spectra become matrices:
$
& bm(G)_(x x) = E [bm(X) bm(X)^sf(H)],quad bm(G)_(y y) = E [bm(Y) bm(Y)^sf(H)],\
 & bm(G)_(y x) = E [bm(Y) bm(X)^sf(H)],quad bm(G)_(x y) = E [bm(X) bm(Y)^sf(H)] = bm(G)_(y x)^sf(H) .
$

The estimators are then defined as follows:

- #strong[H1 estimator]:
  $
  bm(H)_1(omega) = bm(G)_(y x)(omega)bm(G)_(x x)^(- 1)(omega).
  $

- #strong[H2 estimator]:
  $
  bm(H)_2(omega) = bm(G)_(y y)(omega)bm(G)_(x y)^(- 1)(omega).
  $
  It requires at least as many outputs as inputs. If $n_o > n_i$, the inverse is replaced by a pseudo-inverse, computed after normalizing the outputs to the same power, so that the result does not depend on their units. All the outputs then contribute to the estimation of each FRF, so that the result differs from the SISO estimate even for a single input.

- #strong[H3 estimator]: arithmetic mean of $bm(H)_1$ and $bm(H)_2$, with the same requirement as the $bm(H)_2$ estimator.

- #strong[Hv estimator]: the eigenvalue problem is solved for each output $p$, with all the inputs. Its FRFs are obtained from the eigenvector $bm(v) =\[bm(v)_x^top,v_y\]^top$ associated with the smallest eigenvalue $mu$ of the matrix:
  $
  mat(bm(G)_(x x)(omega), bm(G)_(x y_p)(omega); bm(G)_(y_p x)(omega), G_(y_p y_p)(omega)),quad upright("with") quad bm(H)_(v,p)(omega) = - bm(v)_x^sf(H) / v_y^(*) = bm(G)_(y_p x)\(omega\)[bm(G)_(x x) ( omega ) - mu bm(I)]^(- 1) .
  $
  Here, $mu$ is a non-negative scalar, computed at each frequency and for each output $p$. It is an estimate of the #strong[power spectral density of the noise], assumed to be uncorrelated and of the same level on all the inputs and on the output $p$. Indeed, without noise, the output is a linear combination of the inputs, so that the matrix is singular and $mu = 0$. A noise of power spectral density $sigma^2(omega)$ on each signal adds $sigma^2(omega)bm(I)$ to the matrix, which shifts all its eigenvalues by $sigma^2(omega)$. Hence, $mu approx sigma^2(omega)$ if the number of averages is sufficient.

  The last expression of $bm(H)_(v,p)$ thus shows that the $bm(H)_v$ estimator is an $bm(H)_1$ estimator in which the noise power $mu$ has been removed from the auto-spectra of the inputs. Both estimators are identical when $mu = 0$.

- #strong[Hs estimator]: same as the $bm(H)_v$ estimator, after dividing the inputs by $s$. In that case, $mu$ is an estimate of the noise power spectral density on the output, and $s^2 mu$ of that on the inputs. By default, each input and the output $p$ are normalized to the same power, so that the result does not depend on the units, even if the inputs are of different natures (e.g.~forces and moments).

In the MIMO case, the ordinary coherence is replaced by the #strong[multiple coherence], which is the fraction of the power of the output $p$ that is linearly explained by all the inputs:
$
gamma_p^2(omega) = (bm(G)_(y_p x)(omega)bm(G)_(x x)^(- 1)(omega)bm(G)_(x y_p)(omega))/(G_(y_p y_p)(omega)) .
$
There is one multiple coherence per output, so that the coherence returned by `tfestimate` is of size $(n_o,n_f)$ with `MIMO()`, instead of $(n_o,n_i,n_f)$ with `SISO()`.

=== Excitation signals and leakage <sec-leakage-excitation>

With a continuous random excitation, the response measured in a block also depends on the excitation that precedes the block. The Hann window reduces the resulting leakage but does not remove it, which biases the FRF close to the resonances and decreases the coherence. This error can be avoided with #link("../models/excitation.html#sec-periodic-random")[burst random, periodic random and pseudorandom] excitations, whose period is equal to the duration $T$ of a block @phillips2003. No window must then be applied, i.e.~the window is `rect`, without overlap:

- #strong[Burst random]: the response must vanish before the end of the block. Otherwise, reduce the duration of the bursts, which usually lasts between 50 and 80 % of a block, or increase that of the blocks.

- #strong[Periodic random] and #strong[pseudorandom]: the blocks measured before the steady state (delay blocks) must be discarded. This is the role of `steady_blocks`, which only keeps the last blocks (capture blocks) of each group of identical periods. Discarding blocks is necessary after each draw of a periodic random signal, but only at the beginning of a pseudorandom signal whose period does not change.

The transient response of a mode of natural angular frequency $omega_n$ and damping ratio $xi_n$ decays as $e^(-xi_n omega_n t)$. To reduce it by a factor $epsilon$, the number of discarded blocks must verify:
$
n_(upright("discard")) >= (ln(1\/epsilon))/(xi_n omega_n T),
$
where $n_(upright("discard"))$ is the number of delay blocks, for the lowest value of $xi_n omega_n$ among the modes in the frequency band. For example, with $xi_n = 1$ %, a natural frequency of 50 Hz and $T = 2$ s, one block divides the transient response by about 500.

`steady_blocks` is suited to any periodic signal, provided that a block contains a whole number of periods. The processing depends on the type of excitation:

#figure(
  table(
    columns: (24%, 40%, 21%, 15%),
    align: (left, left, left, left),
    table.header([Excitation], [`steady_blocks`], [Window], [Overlap]),
    table.hline(),
    [Periodic random], [Yes, after each draw: `steady_blocks(x, bs, nperiods)`], [`rect`], [0],
    [Pseudorandom, multisine, repeated swept sine], [Yes, at the beginning only if the signal does not change: `steady_blocks(x, bs)`], [`rect`], [0],
    [Stepped sine], [Yes, after each step: `steady_blocks(x, bs, nperiods)`. The FRF is only valid at the excited frequency lines], [`rect`], [0],
    [Continuous random], [Optional, to remove the initial transient response. The leakage remains], [`hanning`], [Yes, e.g. `overlap = 0.5`],
    [Burst random, impact], [No: the transient response is part of the measurement, and must vanish before the end of the block], [`rect`, or force and exponential windows for an impact], [0],
  ),
)

#warning(title: [Window and overlap])[
- By default, the blocks do not overlap. If an overlap is used, the same value must be given to all the functions applied to the same signals (`tfestimate`, `csd`, `effective_averages`).
- For a periodic signal in steady state, use `rect` without overlap. A shifted block contains the same period, up to a circular permutation, and the noise is already entirely used: an overlap does not bring anything.
- Do not apply a Hann window to such a signal: it mixes the neighboring frequency lines. The resulting bias is not reduced by an overlap.
- Do not use an overlap on the output of `steady_blocks` if it contains several groups: some blocks would straddle two groups, which biases the FRFs.
- For a continuous random signal, the Hann window and the overlap reduce the variance, but the bias due to the leakage remains. To reduce it, increase the block size.
]

#note(title: [Number of periods and number of draws])[
Repeating the same period reduces the effect of the measurement noise, but not that of the nonlinearities: they respond identically to identical periods, so that their contribution is not averaged. It is reduced by averaging several draws of the random signal, i.e.~several groups of periods. A pseudorandom signal whose period does not change is thus not suited to nonlinear systems.

The number of averages required by `frf_variance` is the number of blocks that are kept.
]

=== Uncertainty of the estimates

Because the number of averages is finite, the estimated FRF is a random variable. Its variance can be computed from the FRF, the coherence and the number of averages with `frf_variance`, i.e.~without the time signals. It can thus be applied to the FRFs exported by an acquisition system. For the $H_1$ and $H_2$ estimators, it is given by @bendat1978:
$
sigma_H^2(omega) = E [abs(H - E [H])^2] = (1 - gamma^2(omega))/(gamma^2(omega) (n_d - 1)) abs(H(omega))^2,
$
where $n_d$ is the number of averages. The coherence is estimated from the same data as the FRF, which explains the use of $n_d - 1$ instead of $n_d$. The error is equally distributed between the real and imaginary parts. To the first order, the standard deviation of the magnitude is thus approximately $sigma_H\/sqrt(2)$, and that of the phase $sigma_H\/(sqrt(2) abs(H))$ (in radians). This approximation is only valid if $sigma_H$ is small compared to $abs(H)$. It fails where the response is weak, e.g.~at the antiresonances (see #link(<sec-frf-interval>)[Credible intervals]).

For the $H_3$, $H_v$ and $H_s$ estimators, the variance is obtained by a first-order propagation of the errors of the spectra. The phase of all the estimators is that of $G_(y x)$. Hence, only the variance of their magnitude differs, and it tends to that of $H_1$ when the coherence tends to 1.

If several inputs act simultaneously, the FRFs of a given output are estimated together, and their errors depend on the correlation between the inputs. For the $H_1$ estimator of type `MIMO()`, $bm(H) = bm(G)_(y x) bm(G)_(x x)^(-1)$, the errors $delta H_(o i)$ and $delta H_(o j)$ of the FRFs between the output $o$ and the inputs $i$ and $j$ have the following covariance:
$
E [delta H_(o i) thin delta H_(o j)^(*)] = G_(v v,o) / (n_d - n_i) (bm(G)_(x x)^(-1))_(j i),quad upright("with") quad G_(v v,o) = (1 - gamma_o^2)/gamma_o^2 thin bm(H)_o bm(G)_(x x) bm(H)_o^sf(H),
$
where $n_i$ is the number of inputs, $bm(H)_o$ is the row of $bm(H)$ associated with the output $o$, $gamma_o^2$ is its multiple coherence, and $G_(v v,o)$ is the autopower of the noise on this output. For a single input, the previous expression is recovered. The more the inputs are correlated, the larger the variances, since the contributions of the inputs become difficult to separate. The multiple coherence is therefore not sufficient, and the cross-spectral matrix $bm(G)_(x x)$ of the inputs is also required. It must be computed with the same parameters as the FRFs:

```julia
#| eval: false
H, freq, coh = tfestimate(x, y, bs, hanning, H1Est(MIMO()), fs = fs)
Gxx, _ = csd(x, x, bs, hanning, fs = fs)
navg = effective_averages(size(x, 2), bs, hanning)

varH = frf_variance(H, coh, Gxx, navg)      # Size (no, ni, nf)
covH = frf_covariance(H, coh, Gxx, navg)    # Size (no, ni, ni, nf)
```

The variance is not available for the other estimators of type `MIMO()`. If the inputs are applied one after the other in separate tests, the estimators of type `SISO()` must be used.

If the blocks overlap, they are not independent. The number of averages must then be replaced by the effective number of averages computed by `effective_averages` @welch1967:
$
n_d = n / (1 + 2 sum_(k = 1)^(n - 1) (1 - k/n) rho_k),quad upright("with") quad rho_k = (sum_t w_x (t) w_x (t + k d))/(sum_t w_x^2(t)) thin (sum_t w_y (t) w_y (t + k d))/(sum_t w_y^2(t)),
$
where $n$ is the number of blocks, $w_x$ and $w_y$ the windows applied to the input and output signals, and $d$ the shift between two consecutive blocks.

#warning(title: [Random error only])[
The variance does not include the bias of the FRF due to the leakage, to the noise on the input ($H_1$) or on the output ($H_2$), or to other inputs correlated with the one considered. Furthermore, the approximation is only valid if the number of averages is sufficient, i.e.~$(1 - gamma^2)\/(gamma^2 n_d) << 1$.

With several simultaneous inputs, the noise on the inputs and the correlation between the noises on the outputs, due e.g.~to an unmeasured excitation, are not taken into account.
]

=== Credible intervals <sec-frf-interval>

When $sigma_H$ is small compared to $abs(H)$, the magnitude is approximately Gaussian, and its 95 % interval is $abs(H) plus.minus 1.96 thin sigma_H\/sqrt(2)$. This approximation fails where the response is weak, e.g.~at the antiresonances: the lower bound can be negative, although a magnitude cannot. Furthermore, it ignores that $sigma_H$ is itself estimated, from a limited number of averages.

`frf_interval` gives positive bounds and takes the uncertainty on $sigma_H$ into account. The errors of the FRF are assumed to be Gaussian and equally distributed between the real and imaginary parts, and no prior information is given on the exact value. Given the estimate $H$, the exact value is then distributed around $H$ in the complex plane:

- If $sigma_H$ is known, its magnitude follows a Rice distribution @rice1945 of parameters $abs(H)$ and $s = sigma_H\/sqrt(2)$. The probability that its phase differs by more than $Delta phi$ from that of $H$ is @pawula1982:
  $
  P(abs(phi - phi_H) > Delta phi) = 1/pi integral_0^(pi - Delta phi) exp(-(kappa^2 sin^2 Delta phi)/(2 sin^2 theta)) thin upright(d) theta,quad upright("with") quad kappa = abs(H)/s.
  $
- If $sigma_H$ is estimated from the data, the Gaussian distribution is replaced by a bivariate Student distribution with $nu$ degrees of freedom. In the previous expression, $exp(-x\/2)$ becomes $(1 + x\/nu)^(-nu\/2)$. The number of degrees of freedom is $nu = 2(n_d - 1)$ for a single input, and $nu = 2(n_d - n_i)$ for $n_i$ simultaneous inputs.

The table below gives the percentage of the 95 % intervals of the magnitude that contain the exact value, for a static system, the $H_1$ estimator and a noise on the output. In the last two lines, the magnitude of the FRF is not larger than the noise level.

#figure(
  table(
    columns: (34%, 22%, 22%, 22%),
    align: (left, center, center, center),
    table.header([Case], [Linearized], [`dof = Inf`], [`dof = 2(navg - 1)`]),
    table.hline(),
    [5 averages, $sigma_H = 0.1 abs(H)$], [91.3 %], [91.3 %], [94.9 %],
    [10 averages, $sigma_H = 0.1 abs(H)$], [93.4 %], [93.3 %], [94.9 %],
    [20 averages, $sigma_H = 0.1 abs(H)$], [94.2 %], [94.2 %], [94.9 %],
    [10 averages, $sigma_H = abs(H)$], [94.5 %], [91.7 %], [92.7 %],
    [10 averages, $sigma_H = 4 abs(H)$], [89.8 %], [51.0 %], [49.3 %],
  ),
)

The value of `dof` should therefore be given, especially if the number of averages is low:

```julia
#| eval: false
interval = frf_interval(H, varH, dof = 2(navg - 1))     # 95 % by default
interval.magnitude.lower, interval.magnitude.upper
interval.phase.lower, interval.phase.upper              # In rad, not wrapped
```

To compute the uncertainty of a quantity that depends on several FRFs, `frf_samples` draws random samples of the FRFs, from which the quantity is computed. If several inputs act simultaneously, their covariance must be given, since the errors are correlated:

```julia
#| eval: false
# Magnitude of the response of each output to two forces of amplitudes F1 and F2
samples = frf_samples(H, covH, 1000, dof = 2(navg - 2))     # Size (no, ni, nf, 1000)
Y = abs.(F1*samples[:, 1, :, :] .+ F2*samples[:, 2, :, :])
lower = [quantile(y, 0.025) for y in eachslice(Y, dims = (1, 2))]
upper = [quantile(y, 0.975) for y in eachslice(Y, dims = (1, 2))]
```

#warning(title: [Validity of the intervals])[
- The intervals are suited to the $H_1$ estimator, and to the first order to $H_2$. For $H_3$, $H_v$ and $H_s$, the variances of the magnitude and phase differ, so that the intervals are only correct if the coherence is close to 1.
- The interval of the magnitude never contains 0. If the exact magnitude is lower than $sigma_H$, e.g.~at the bottom of an antiresonance, it is often below the lower bound, as in the last line of the table: without prior information, a magnitude much lower than the noise is considered unlikely. Where $abs(H)$ is of the order of $sigma_H$ or lower, only the upper bound is meaningful.
- The FRF is real at 0 Hz: the intervals do not apply to this line.
- If the blocks overlap, `navg` is the effective number of averages, and the number of degrees of freedom is approximate.
- The intervals are valid for each frequency line separately: on average, 5 % of the lines are outside the 95 % intervals. The bias is not included.
]

=== API

#strong[Data types]

#api("H1Est")[
```julia
#| echo: false
#| results: typst
apidoc(@doc H1Est)
```
]

#api("H2Est")[
```julia
#| echo: false
#| results: typst
apidoc(@doc H2Est)
```
]

#api("H3Est")[
```julia
#| echo: false
#| results: typst
apidoc(@doc H3Est)
```
]

#api("HvEst")[
```julia
#| echo: false
#| results: typst
apidoc(@doc HvEst)
```
]

#api("HsEst")[
```julia
#| echo: false
#| results: typst
apidoc(@doc HsEst)
```
]

#api("SISO")[
```julia
#| echo: false
#| results: typst
apidoc(@doc SISO)
```
]

#api("MIMO")[
```julia
#| echo: false
#| results: typst
apidoc(@doc MIMO)
```
]

#strong[Related functions]

#api("tfestimate")[
```julia
#| echo: false
#| results: typst
apidoc(@doc tfestimate)
```
]

#api("steady_blocks")[
```julia
#| echo: false
#| results: typst
apidoc(@doc steady_blocks)
```
]

#api("frf_variance")[
```julia
#| echo: false
#| results: typst
apidoc(@doc frf_variance)
```
]

#api("frf_covariance")[
```julia
#| echo: false
#| results: typst
apidoc(@doc frf_covariance)
```
]

#api("frf_interval")[
```julia
#| echo: false
#| results: typst
apidoc(@doc frf_interval)
```
]

#api("frf_samples")[
```julia
#| echo: false
#| results: typst
apidoc(@doc frf_samples)
```
]

#api("effective_averages")[
```julia
#| echo: false
#| results: typst
apidoc(@doc effective_averages)
```
]

=== Example

```julia
#| results: hide
# Structural parameters
m = 1.
f0 = 25.
ξ = 0.1

sdof = Sdof(m, f0, ξ)

# Acquisition parameters for one block
sample_rate = 256
block_size = 1024
fft_params = FFTParameters(sample_rate, block_size)

# Reference FRF
freq = fft_params.freq
prob_frf = SdofFRFProblem(sdof, freq)
H = solve(prob_frf).u

# Signal generation - Input signal
nblocks = 5
tb = fft_params.t
dt = fft_params.dt
t = tb[1]:dt:(nblocks*(tb[end] + dt) - dt)

F0 = 10.
chirp = SweptSine(F0, tb[1], 0.8tb[end], freq[1], freq[end], zero_end = true)
x = repeat(excitation(chirp, tb), outer = nblocks)

# Signal generation - Output signal
prob = SdofForcedTimeProblem(sdof, [0., 0.], t, x)
y = solve(prob).u

# FRF estimation
win(x) = tukey(x, 0.25)
H1 = tfestimate(x, y, block_size, win, fs = sample_rate)[1]
```

```julia
#| echo: false
fig_h = Figure()
ax_h = Axis(fig_h[1, 1], xlabel = "Frequency (Hz)", ylabel = "Amplitude (dB)")
lines!(ax_h, freq, 20log10.(abs.(H)), label = "Reference")
lines!(ax_h, freq, 20log10.(abs.(H1)), linestyle = :dash, label = "H1 estimator")
axislegend(ax_h, position = :rt, backgroundcolor = (:white, 0.5),)
xlims!(ax_h, 0., 50.)
ylims!(ax_h, -100., -70.)

display(fig_h);
```

==== Burst random, periodic random and pseudorandom

This example compares the FRFs of a lightly damped system, estimated with four random excitations and the same number of averages.

```julia
#| results: hide
using Random

# System
sdof_r = Sdof(1., 50., 0.01)

# Acquisition parameters
fs_r = 1024
bs_r = 2048
T_r = bs_r/fs_r             # Duration of a block
navg_r = 20                 # Number of averages
np_r = 2                    # Number of identical periods (periodic random)

time_vector(nblocks) = (0:nblocks*bs_r - 1)/fs_r
response(F, t) = solve(SdofForcedTimeProblem(sdof_r, [0., 0.], t, F)).u
rng = MersenneTwister(1)

# Continuous random - Hann window
t_r = time_vector(navg_r)
F_cont = excitation(ColoredNoise(0., 0., 2t_r[end], color = :white), t_r; rng)
H_cont, freq_r, coh_cont = tfestimate(F_cont, response(F_cont, t_r), bs_r, hanning, fs = fs_r)

# Burst random - No window
F_burst = excitation(BurstRandom(0., 0., navg_r*T_r, period = T_r, ratio = 0.5), t_r; rng)
H_burst, _, coh_burst = tfestimate(F_burst, response(F_burst, t_r), bs_r, rect, fs = fs_r)

# Periodic random - One block out of two is discarded, no window
t_per = time_vector(np_r*navg_r)
F_per = excitation(PeriodicRandom(0., 0., np_r*navg_r*T_r, period = T_r, nperiods = np_r), t_per; rng)
x_per = response(F_per, t_per)
H_per, _, coh_per = tfestimate(steady_blocks(F_per, bs_r, np_r), steady_blocks(x_per, bs_r, np_r), bs_r, rect, fs = fs_r)

# Pseudorandom - Only the first block is discarded, no window
nblocks_r = navg_r + 1
t_pse = time_vector(nblocks_r)
F_pse = excitation(PseudoRandom(0., 0., nblocks_r*T_r, period = T_r), t_pse; rng)
x_pse = response(F_pse, t_pse)
H_pse, _, coh_pse = tfestimate(steady_blocks(F_pse, bs_r), steady_blocks(x_pse, bs_r), bs_r, rect, fs = fs_r)

# Reference
H_ref = solve(SdofFRFProblem(sdof_r, freq_r)).u
```

```julia
#| echo: false
fig_r = Figure(size = (700, 600))
ax_r1 = Axis(fig_r[1, 1], ylabel = "Amplitude (dB)")
ax_r2 = Axis(fig_r[2, 1], ylabel = "Relative error (%)", yscale = log10)
ax_r3 = Axis(fig_r[3, 1], xlabel = "Frequency (Hz)", ylabel = "Coherence")
for (H, coh, label) in ((H_cont, coh_cont, "Continuous"), (H_burst, coh_burst, "Burst"), (H_per, coh_per, "Periodic"), (H_pse, coh_pse, "Pseudo"))
    lines!(ax_r1, freq_r, 20log10.(abs.(H)), label = label)
    lines!(ax_r2, freq_r, 100abs.(H - H_ref)./abs.(H_ref))
    lines!(ax_r3, freq_r, coh)
end
lines!(ax_r1, freq_r, 20log10.(abs.(H_ref)), color = :black, linestyle = :dash, label = "Reference")
for ax in (ax_r1, ax_r2, ax_r3)
    xlims!(ax, 40., 60.)
end
Legend(fig_r[0, 1], ax_r1, orientation = :horizontal)

display(fig_r);
```

The leakage of the continuous random excitation underestimates the resonance peak, where the coherence decreases although the signals do not contain any noise. The error is much smaller with the burst random excitation, and smaller still with the periodic random one, at the cost of a measurement twice as long. The pseudorandom excitation is as accurate as the latter, with only one additional block.

==== MIMO estimation

This example compares the SISO and MIMO estimations for a two-degree-of-freedom system excited by two simultaneous and partially correlated random forces.

```julia
#| results: hide
using LinearAlgebra, Random
Random.seed!(1)

# Two-degree-of-freedom system
M2 = Matrix(1.0I, 2, 2)
K2 = [3e4 -1e4; -1e4 2e4]
ω2, Φ2 = eigenmode(K2, M2)
ξ2 = 0.03

# Acquisition parameters
fs2 = 256
bs2 = 1024
params2 = FFTParameters(fs2, bs2)
freq2 = params2.freq
t2 = range(0., step = params2.dt, length = 100bs2)

# Reference FRF matrix
H_ref = solve(ModalFRFProblem(ω2, ξ2, freq2, Φ2, Φ2)).u

# Simultaneous and partially correlated random forces
F2 = randn(2, length(t2)) .+ 0.75randn(1, length(t2))

# Displacements
u02 = (zeros(2), zeros(2))
prob2 = ForcedModalTimeProblem(ω2, Φ2, ξ2*ones(2), Φ2'*F2, u02, t2)
X2 = solve(prob2).u

# FRF estimation
H_siso = tfestimate(F2, X2, bs2, hanning, H1Est(), fs = fs2, overlap = 0.5)[1]
H_mimo = tfestimate(F2, X2, bs2, hanning, H1Est(MIMO()), fs = fs2, overlap = 0.5)[1]
```

```julia
#| echo: false
fig_mimo = Figure()
for i in 1:2, j in 1:2
    ax = Axis(fig_mimo[i, j], title = "Output $i - Input $j", xlabel = i == 2 ? "Frequency (Hz)" : "", ylabel = j == 1 ? "Amplitude (dB)" : "")
    lines!(ax, freq2, 20log10.(abs.(H_ref[i, j, :])), label = "Reference")
    lines!(ax, freq2, 20log10.(abs.(H_siso[i, j, :])), linestyle = :dot, label = "H1 - SISO")
    lines!(ax, freq2, 20log10.(abs.(H_mimo[i, j, :])), linestyle = :dash, label = "H1 - MIMO")
    xlims!(ax, 5., 50.)
    ylims!(ax, -120., -60.)
    i == j == 1 && Legend(fig_mimo[3, 1:2], ax, orientation = :horizontal)
end

display(fig_mimo);
```

The MIMO estimate matches the reference, whereas the SISO estimate is biased by the correlation between the two forces.

==== Uncertainty of the FRF

This example compares the error of the $H_1$ estimate with the 95 % credible interval given by `frf_interval`, for the first mass of the previous system excited by a random force and a measurement noise on the displacement.

```julia
#| results: hide
using Statistics

# Acquisition parameters
fs3 = 1024
bs3 = 4096
t3 = range(0., step = 1/fs3, length = 20bs3)

# Single random force on the first mass
F3 = [randn(1, length(t3)); zeros(1, length(t3))]
x3 = solve(ForcedModalTimeProblem(ω2, Φ2, ξ2*ones(2), Φ2'*F3, u02, t3)).u[1, :]
y3 = x3 .+ std(x3)*randn(length(x3))

# FRF estimation and variance
H3, freq3, coh3 = tfestimate(F3[1, :], y3, bs3, hanning, H1Est(), fs = fs3, overlap = 0.5)
navg = effective_averages(length(t3), bs3, hanning, overlap = 0.5)
varH3 = frf_variance(H3, coh3, navg)

# Reference
H3_ref = solve(ModalFRFProblem(ω2, ξ2, freq3, Φ2, Φ2)).u[1, 1, :]

# 95 % credible interval of the magnitude
(; lower, upper) = frf_interval(H3, varH3, dof = 2(navg - 1)).magnitude
```

```julia
#| echo: false
fig_var = Figure()
ax_var = Axis(fig_var[1, 1], xlabel = "Frequency (Hz)", ylabel = "Amplitude (dB)")
band!(ax_var, freq3, 20log10.(lower), 20log10.(upper), color = (:orange, 0.4), label = "95 % credible interval")
lines!(ax_var, freq3, 20log10.(abs.(H3)), label = "H1 estimator")
lines!(ax_var, freq3, 20log10.(abs.(H3_ref)), color = :black, linestyle = :dash, label = "Reference")
axislegend(ax_var, position = :lb, backgroundcolor = (:white, 0.5))
xlims!(ax_var, 5., 50.)
ylims!(ax_var, -120., -60.)

display(fig_var);
```

The interval is wider where the response is weak compared to the measurement noise, i.e.~around the anti-resonance and at high frequencies, and contains the reference at most frequencies. Close to the resonances, where the random error is small, the leakage can bias the estimate by more than the width of the interval, since it is not included in the variance. This bias is reduced by increasing the block size.
