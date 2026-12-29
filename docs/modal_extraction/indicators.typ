#import "/_lib/ui.typ": *
#show: page.with(
  title: [Quality and analysis indicators],
  summary: "Assess and compare the quality of identified modes.",
)
#metadata((title: "Quality and analysis indicators", summary: "Assess and compare the quality of identified modes.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

= Mode complexity indicators

The following indicators can be used to assess the complexity of the identified modes.

== Mode Overcomplexity Value

The Mode Overcomplexity Value (MOV) of a mode $i$ is defined as:
$
"MOV"_i = (sum_(n = 1)^N s_(n i)abs(phi.alt_(n i))^2)/(sum_(n = 1)^N abs(phi.alt_(n i))^2),
$
where $phi.alt_(n i)$ is the mode shape value at degree of freedom $n$ for mode $i$, and $s_(n i)$ is a weighted factor. The latter is given by:
$
s_(n i) = cases(delim: "{", 0 & upright("if ") "Im"(- lambda_i^2 phi.alt_(n i)^2 c_i)> 0, 1 & upright("if ") "Im"(- lambda_i^2 phi.alt_(n i)^2 c_i)lt.eq 0),
$
where $lambda_i$ is the complex eigenvalue for mode $i$, and $c_i$ is the corresponding scaling factor.

A value close to 1 indicates physical modes, while a value close to 0 indicates spurious modes (or computational modes).

#api("mov")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mov)
```
]

== Mode Phase Collinearity

The Mode Phase Collinearity (MPC) aims at determining whether a mode is real or complex. It is an indicator defined in $\[0,1\]$. For a mode $i$, it is given by:
$
"MPC"_i = ((lambda_1 - lambda_2)/(lambda_1 + lambda_2))^2,
$
where $lambda_1 = (S_(x x) + S_(y y))/2 + sqrt(((S_(x x) - S_(y y))/2)^2 + S_(x y)^2)$ and $lambda_2 = (S_(x x) + S_(y y))/2 - sqrt(((S_(x x) - S_(y y))/2)^2 + S_(x y)^2)$ are the eigenvalues of the covariance matrix $bm(S)$:
$
bm(S) = mat(S_(x x), S_(x y); S_(x y), S_(y y)) upright(" with ") {S_(x x) = "Re"(tilde(phi.alt)_i)^top "Re"(tilde(phi.alt)_i)\
S_(y y) = "Im"(tilde(phi.alt)_i)^top "Im"(tilde(phi.alt)_i)\
S_(x y) = "Re"(tilde(phi.alt)_i)^top "Im"(tilde(phi.alt)_i)
$
Here, $tilde(phi.alt)_i$ is the corrected mode shape vector for the mode $i$ such that:
$
tilde(phi.alt)_(n i) = phi.alt_(n i) - (sum_(m = 1)^N phi.alt_(m i))/N .
$

A value close to 1 indicates a real mode, while a value close to 0 indicates a complex mode.

#api("mpc")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mpc)
```
]

== Mode Complexity Factor

The Mode Complexity Factor (MCF) for a mode $i$ is defined as:
$
"MCF"_i = 1 - ((S_(x x) - S_(y y))^2 + 4 S_(x y)^2)/((S_(x x) + S_(y y))^2)
$

A value close to 0 indicates a real mode, while a value close to 1 indicates a complex mode.

== Mean Phase Deviation

The Mean Phase Deviation (MPD) indicator aims to measure the complexity of a mode. Its value is close to 0 for real modes, and increases as the mode becomes more complex. It is defined as:
$
"MPD"_i = (sum_(n = 1)^N abs(phi.alt_(n i)) thick "acos" abs(("Re"(phi.alt_(n i))V_22 - "Im"(phi.alt_(n i))V_12)/(sqrt(V_12^2 + V_22^2) thick abs(phi.alt_(n i)))))/(sum_(n = 1)^N abs(phi.alt_(n i))),
$
where $V_12$ and $V_22$ are the components of the right singular vector associated to the singular value decomposition of the 2 $times$ 2 matrix $bm(P)$ expressed as:
$
bm(P) = mat("Re"(tilde(phi.alt)_i), "Im"(tilde(phi.alt)_i)) .
$

For real modes, the indicator is close to 0, while it increases for complex modes.

#api("mpd")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mpd)
```
]

= Correlation indicators

The following indicators can be used to assess the correlation between measured and reconstructed quantities.

== Modal Assurance Criterion

The Modal Assurance Criterion (MAC) is a widely used indicator to quantify the correlation between two sets mode shapes. For two mode shapes $phi.alt_i$ and $psi_j$ (column vectors), it is defined as:
$
"MAC"_(i j) = (abs(psi_j^sf(H) phi.alt_i)^2)/((phi.alt_i^sf(H) phi.alt_i)(psi_j^sf(H) psi_j)),
$
where the superscript $H$ denotes the Hermitian transpose.

A value close to 1 indicates a strong correlation between the two mode shapes, while a value close to 0 indicates no correlation.

#note[
In `StructuralVibration.jl`, it is assumed that $phi.alt_i$ is the theoretical (or reference) mode shape, while $psi_j$ is the experimental (or identified) mode shape.
]

#api("mac")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mac)
```
]

== Mode matching

The COMAC and ECOMAC require paired mode shapes. However, two sets of modes, identified from two tests or from a test and a model, may contain different numbers of modes, in a different order. The modes can be paired with `mode_matching`, by increasing values of the distance:
$
d_(i j) = abs(hat(f)_j - f_i)/f_i + 1 - "MAC"_(i j),
$
where $f_i$ and $hat(f)_j$ are the reference and experimental natural frequencies. Each mode is paired at most once, and only if the MAC and the relative difference between the natural frequencies are acceptable. The modes that are not paired are also returned.

```julia
using StructuralVibration

# Reference modes
x = 0.05:0.05:0.95
fn_ref = [10., 40., 90., 160.]
ms_ref = [sin(m*π*xi) for xi in x, m in 1:4]

# Experimental modes: the third one is missing, and the others are not sorted
fn_exp = [165., 9.8, 41.]
ms_exp = -2ms_ref[:, [4, 1, 2]]

match = mode_matching(ms_exp, ms_ref, fn_exp, fn_ref)
```

The paired modes can then be compared:

```julia
#| eval: false
comac(ms_exp[:, match.idx_exp], ms_ref[:, match.idx_ref])
```

#note[
If there are only a few measurement points, different modes may have similar mode shapes at these points, and thus a high MAC. In this case, the natural frequencies must be given to `mode_matching`.
]

#api("mode_matching")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mode_matching)
```
]

#api("ModeMatching")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ModeMatching)
```
]

== Coordinate Modal Assurance Criterion

The Coordinate Modal Assurance Criterion (COMAC) is a variant of the MAC that considers the correlation between two sets of $N$ paired mode shapes at a given coordinate. For a coordinate $p$, it is defined as:
$
"COMAC"_p = (abs(sum_(i = 1)^N phi.alt_(p i) thin tilde(psi)_(p i)^(*))^2)/((sum_(i = 1)^N abs(phi.alt_(p i))^2)(sum_(i = 1)^N abs(tilde(psi)_(p i))^2)),
$
where $phi.alt_(p i)$ is the component $p$ of the reference mode shape $phi.alt_i$, $tilde(psi)_(p i)$ that of the experimental mode shape $psi_i$ scaled to $phi.alt_i$ (see the note below), and $""^(*)$ denotes the complex conjugate.

#note[
The computation of the COMAC indicator requires that the two sets of mode shapes have the same number of coordinates and modes, and the same scaling. For the latter, each experimental mode shape is multiplied by the modal scale factor:
$
tilde(psi)_i = "MSF"_i thin psi_i quad upright("with") quad "MSF"_i = (psi_i^sf(H) phi.alt_i)/(psi_i^sf(H) psi_i),
$
which is the least-squares solution of $phi.alt_i approx "MSF"_i thin psi_i$, where $""^sf(H)$ denotes the Hermitian transpose. This scaling is performed by `comac`.
]

A value close to 1 indicates a strong correlation between the two sets of mode shapes at the coordinate $p$, while a value close to 0 indicates no correlation.

#api("comac")[
```julia
#| echo: false
#| results: typst
apidoc(@doc comac)
```
]

== Enhanced Coordinate Modal Assurance Criterion

The Enhanced Coordinate Modal Assurance Criterion (ECOMAC) extends the COMAC to take into account potential calibration scaling errors and/or sensor orientation errors by computing the mean deviations of the mode amplitudes at each coordinate. It is defined as:
$
"ECOMAC"_p = (sum_(i = 1)^N abs(phi.alt_(p i) - tilde(psi)_(p i)))/(2 N),
$
where $N$ is the number of modes and $tilde(psi)_i$ is the experimental mode shape scaled to the reference one, as for the COMAC.

#note[
As for the COMAC indicator, the two sets of mode shapes must have the same number of coordinates and modes, and the scaling is performed by `ecomac`. Contrary to the COMAC, the ECOMAC is proportional to the amplitude of the reference mode shapes. To compare its values between different cases, normalize the reference mode shapes beforehand, e.g.~to a unit maximum amplitude.
]

Low values of the indicator indicates a strong correlation between the two mode shapes, while high values indicate very little correlation.

#api("ecomac")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ecomac)
```
]

== Frequency response assurance criterion

The Frequency Response Assurance Criterion (FRAC) is an indicator that quantifies the correlation between two frequency response functions (FRFs) over a given frequency range for a given measurement point $p$ and a given excitation point $q$. For two FRFs $H_(p q)(omega)$ and $G_(p q)(omega)$, it is defined as:
$
"FRAC"_(p q) = (abs(sum_(omega = omega_1)^(omega_2) H_(p q)(omega)G_(p q)^(*)(omega)thin)^2)/((sum_(omega = omega_1)^(omega_2) abs(H_(p q) ( omega ))^2) (sum_(omega = omega_1)^(omega_2) abs(G_(p q) ( omega ))^2)),
$
$G_(p q)^(*)(omega)$ is the complex conjugate of $G_(p q)(omega)$, and $omega_1$ and $omega_2$ define the frequency range of interest.

#api("frac")[
```julia
#| echo: false
#| results: typst
apidoc(@doc frac)
```
]

= Indicator functions

The following indicator functions can be used to estimate the number of modes of a structure.

== Complex Mode Indicator Function

The Complex Mode Indicator Function (CMIF) is a global indicator that helps identify the number of modes in a system. It is defined as the singular values of the frequency response function (FRF) matrix $bm(H)(omega)$ over a frequency range of interest. The FRF matrix is constructed by stacking the FRFs for all measurement points and excitation points.

When admittance or accelerance are used, the CMIF is computed as the singular values of the imaginary part of the FRF matrix, while for mobility, the real part is used. From a general standpoint, the CMIF is given by:
$
"CMIF"(omega) = bm(Sigma)(omega),
$
where $bm(Sigma)(omega)$ is the vector of singular values obtained from the singular value decomposition of the FRF matrix.

#api("cmif")[
```julia
#| echo: false
#| results: typst
apidoc(@doc cmif)
```
]

== Power spectrum indicator function

The Power Spectrum Indicator Function (PSIF) is another global indicator that helps identify the number of modes in a system. It is defined as the sum of the squared magnitudes of the FRFs over all measurement points and excitation points. The PSIF is given by:
$
"PSIF"(omega) = sum_(p = 1)^(N_p) sum_(q = 1)^(N_q) abs(H_(p q)(omega))^2,
$
where $N_p$ is the number of measurement points, $N_q$ is the number of excitation points, and $H_(p q)(omega)$ is the FRF between measurement point $p$ and excitation point $q$.

#api("psif")[
```julia
#| echo: false
#| results: typst
apidoc(@doc psif)
```
]

