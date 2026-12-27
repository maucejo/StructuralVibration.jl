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
M O V_i = frac(sum_(n = 1)^N s_(n i)\|phi.alt_(n i)\|^2, sum_(n = 1)^N\|phi.alt_(n i)\|^2),
$
where $phi.alt_(n i)$ is the mode shape value at degree of freedom $n$ for mode $i$, and $s_(n i)$ is a weighted factor. The latter is given by:
$
s_(n i) = cases(delim: "{", 0 & upright("if ") upright("Im")(- lambda_i^2 phi.alt_(n i)^2 c_i)> 0, 1 & upright("if ") upright("Im")(- lambda_i^2 phi.alt_(n i)^2 c_i)lt.eq 0),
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
M P C_i = (frac(lambda_1 - lambda_2, lambda_1 + lambda_2))^2,
$
where $lambda_1 = frac(S_(x x) + S_(y y), 2) + sqrt((frac(S_(x x) - S_(y y), 2))^2 + S_(x y)^2)$ and $lambda_2 = frac(S_(x x) + S_(y y), 2) - sqrt((frac(S_(x x) - S_(y y), 2))^2 + S_(x y)^2)$ are the eigenvalues of the covariance matrix $bm(S)$:
$
bm(S) = mat(S_(x x), S_(x y); S_(x y), S_(y y)) upright(" with ") {S_(x x) = upright("Re")(tilde(phi.alt)_i)^top upright("Re")(tilde(phi.alt)_i)\
S_(y y) = upright("Im")(tilde(phi.alt)_i)^top upright("Im")(tilde(phi.alt)_i)\
S_(x y) = upright("Re")(tilde(phi.alt)_i)^top upright("Im")(tilde(phi.alt)_i)
$
Here, $tilde(phi.alt)_i$ is the corrected mode shape vector for the mode $i$ such that:
$
tilde(phi.alt)_(n i) = phi.alt_(n i) - frac(sum_(m = 1)^N phi.alt_(m i), N) .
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
M C F_i = 1 - frac((S_(x x) - S_(y y))^2 + 4 S_(x y)^2, (S_(x x) + S_(y y))^2)
$

A value close to 0 indicates a real mode, while a value close to 1 indicates a complex mode.

== Mean Phase Deviation

The Mean Phase Deviation (MPD) indicator aims to measure the complexity of a mode. Its value is close to 0 for real modes, and increases as the mode becomes more complex. It is defined as:
$
M P D_i = frac(sum_(n = 1)^N\|phi.alt_(n i)\|thick upright("acos") lr(|frac(upright("Re")(phi.alt_(n i))V_22 - upright("Im")(phi.alt_(n i))V_12, sqrt(V_12^2 + V_22^2) thick\|phi.alt_(n i)\|)|), sum_(n = 1)^N\|phi.alt_(n i)\|),
$
where $V_12$ and $V_22$ are the components of the right singular vector associated to the singular value decomposition of the 2 $times$ 2 matrix $bm(P)$ expressed as:
$
bm(P) = mat(upright("Re")(tilde(phi.alt)_i), upright("Im")(tilde(phi.alt)_i)) .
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
M A C_(i j) = frac(\|psi_j^H phi.alt_i\|^2, (phi.alt_i^H phi.alt_i)(psi_j^H psi_j)),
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

== Coordinate Modal Assurance Criterion

The Coordinate Modal Assurance Criterion (COMAC) is a variant of the MAC that considers the correlation between the coordinates of two mode shapes. For a coordinate $p$ of two mode shapes $phi.alt_p$ and $psi_p$ (row vectors), it is defined as:
$
C O M A C_p = frac(\|phi.alt_(p i) psi_(p i)^H\|^2, (phi.alt_(p i) phi.alt_(p i)^H)(psi_(p i) psi_(p i)^H)),
$
where the superscript $H$ denotes the Hermitian transpose.

#note[
The computation of the COMAC indicator requires that the two mode shapes have the same number of coordinates and similar scaling. For the the latter, one of the mode shapes is multiplied by the modal scaling factor:
$
M S F_i = frac(phi.alt_i^H psi_i, phi.alt_i^H phi.alt_i) .
$
The previous equation assumes that $phi.alt_i$ is the reference mode shape to which $psi_i$ is scaled.
]

A value close to 1 indicates a strong correlation between the two mode shapes, while a value close to 0 indicates no correlation.

#api("comac")[
```julia
#| echo: false
#| results: typst
apidoc(@doc comac)
```
]

== Enhanced Coordinate Modal Assurance Criterion

The Enhanced Coordinate Modal Assurance Criterion (ECOMAC) extends the COMAC to take into account potential calibration scaling errors and/or sensor orientation errors by compouting the mean deviations of mode amplitudes of each coordinate. It is defined as:
$
E C O M A C_p = frac(sum_(i = 1)^N\|phi.alt_(p i) - psi_(p i)\|, 2 N),
$
where $N$ is the number of modes.

#note[
As for the COMAC indicator, the computation of the ECOMAC indicator requires that the two mode shapes have the same number of coordinates and similar scaling.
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
F R A C_(p q) = frac(\|sum_(omega = omega_1)^(omega_2) H_(p q)(omega)G_(p q)^(*)(omega)thin\|^2, (sum_(omega = omega_1)^(omega_2) \| H_(p q) ( omega ) \|^2) (sum_(omega = omega_1)^(omega_2) \| G_(p q) ( omega ) \|^2)),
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
C M I F(omega) = bm(Sigma)(omega),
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
P S I F(omega) = sum_(p = 1)^(N_p) sum_(q = 1)^(N_q)\|H_(p q)(omega)\|^2,
$
where $N_p$ is the number of measurement points, $N_q$ is the number of excitation points, and $H_(p q)(omega)$ is the FRF between measurement point $p$ and excitation point $q$.

#api("psif")[
```julia
#| echo: false
#| results: typst
apidoc(@doc psif)
```
]

