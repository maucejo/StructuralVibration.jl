#import "/_lib/ui.typ": *
#import "/_lib/figures.typ": nyquist-circle
#show: page.with(
  title: [Experimental Modal Analysis],
  summary: "Extract modal parameters from FRFs, with Sdof and Mdof methods.",
)
#metadata((title: "Experimental Modal Analysis", summary: "Extract modal parameters from FRFs, with Sdof and Mdof methods.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, CairoMakie
```

The modal approach enables the dynamic behavior of a structure to be predicted based on knowledge of its natural modes of vibration, which are intrinsic to the system. From a practical point of view, this information can be used to determine the frequencies at which the structure is most likely to vibrate. For industry, this information is invaluable, as vibrations can cause discomfort, noise, premature wear and tear, or even damage to a system. This is where #strong[Experimental Modal Analysis] (EMA) comes in. Experimental identification of vibration modes can also be used to calibrate a finite element model or certify a product (e.g.~ground vibration testing or regulations related to the modal behavior of the structure).

EMA aims to estimate the natural frequencies of the system and other characteristic parameters (e.g.~damping ratios and mode shapes) from the vibration measurements in order to obtain a modal model of the system under consideration. This model can then be used to determine the structure's dynamic behaviour for a given excitation.

To reach these goals, it is supposed that:

- the system is #strong[linear and time-invariant] \;
- the modal damping is of #strong[viscous] type.

EMA is a family of #strong[inverse methods] attempting to determine the modal characteristics of a structure from the responses measured at each point of the mesh.

= General principles

To identify the modal parameters of a structure or mechanical system, EMA relies on the measurement of the structure's transfer function matrix. By definition, the transfer function $H_(p q)(omega)$ can be seen as the frequency response of the system at a point $x_p$ to an excitation of unit amplitude at a point $x_q$. Classically, the transfer function matrix (here the admittance) is given by the relation

$
H_(p q)(omega) = sum_(i = 1)^(+ oo) (phi.alt_i (x_p)thin phi.alt_i (x_q))/(M_i (omega_i^2 - omega^2 + 2 j xi_i omega_i omega)) = sum_(i = 1)^(+ oo) [(zws_i R_(p q))/(j omega - lambda_i) + (zws_i R_(p q)^(*))/(j omega - lambda_i^(*))],
$
where:

- $lambda_i = - xi_i omega_i + j thin Omega_i$ is the pole related to the mode $i$, with:
  - $omega_i = abs(lambda_i)$ is the natural angular frequency of the system
  - $Omega_i = omega_i sqrt(1 - xi_i^2)$ is the damped natural frequency of the mode $i$
  - $xi_i = - (upright("Re")(lambda_i))/omega_i$ the modal damping factor of the mode $i$
- $zws_i R_(p q) = c_i thin phi.alt_i (x_p)thin phi.alt_i (x_q)$ is the residue of the mode $i$, with:
  - $phi.alt_i (x_p)$ the mode shape of the mode $i$ at point $x_p$
  - $c_i = 1/(2 j M_i Omega_i)$ the normalization constant of the mode shape of the mode $i$

The objective of an EMA is therefore to identify the residuals $zws_i R_(p q)$ and the poles $lambda_i$ of the transfer function $H_(p q)(omega)$ in order to extract, in a second step, the modal parameters of the system under study (natural angular frequencies $omega_i$, modal damping factors $xi_i$ and mode shapes $phi.alt_i$).

In `StructuralVibration.jl`, two families of modal extraction methods are implemented:

- methods based on the use of single degree of freedom (sdof) models, known as #strong[Sdof methods]. These methods seek to adjust ideal transfer functions of Sdof systems to experimental curves around their resonances. These methods therefore consist of identifying the modal parameters mode by mode. To do this, the operator must select a frequency band around each resonance to perform the extraction.

- methods based on the use of multiple degree of freedom (mdof) models, known as #strong[Mdof methods]. These methods consider that the system can be represented as a multiple degree of freedom system. They are generally based on the construction of a high-order polynomial matrix whose coefficients are estimated from the measured transfer functions.

= Sdof methods

The Sdof methods are based on the assumption that the system can be represented as a single degree of freedom system. This means that the system can be described by a single natural frequency, damping ratio, and mode shape. The Sdof methods are typically used for systems that are lightly damped and for which the modes are well separated.

For these methods, it is assumed that the FRF (admittance) is given by:
$
H_(p q)(omega) = sum_(i = 1)^N (""_i R_(p q))/(omega_i^2 - omega^2 + j eta_i omega_i^2)
$
where, for a mode $i$, $""_i R_(p q) = phi.alt_i (x_p)phi.alt_i (x_q)$ is the residue, $omega_i$ is the natural frequency, $eta_i$ is the modal damping factor, and $phi.alt_i (x_p)$ is the mass-normalized mode shape at the point $x_p$.

When the natural frequencies of the modes are sufficiently spaced and the damping is low, one can write at a frequency $omega$ close to the natural frequency $omega_i$:
$
H_(p q)(omega)approx (phi.alt_i (x_p)phi.alt_i (x_q))/(omega_i^2 - omega^2 + j eta_i omega_i^2) .
$

#note[
One can note that the modal damping factor $eta_i$ is related to the damping ratio $xi_i$ by the relation:
$
eta_i = 2 xi_i .
$
]

== Poles extraction

`StructuralDynamics.jl` provides three SDOF methods for extracting the poles of a system from its frequency response function (FRF):

- Peak picking method
- Circle fit method
- Least squares fit method

=== Peak picking method

The peak picking method is a simple and effective way to extract the natural frequencies and damping ratios of a system. The method consists of the following steps:

+ #strong[Identification of natural frequencies]

  They are identified from the peaks of the amplitude of the FRF. The natural frequencies are identified as the frequencies at which the FRF has a local maximum. The local maxima are determined using `Peaks.jl`.

  To check the peak detection, one can use the `peaksplot` function from `StructuralVibration.jl` (see #link("../extensions/index.html#peaks-plot")[Peaks plot] for more details).

+ #strong[Estimation of modal damping factors]

  To estimate the value of the damping factor for mode $i$, the half power bandwidth method is used. This procedure, valid for low damping ($eta_i < 0.1$), first determines the frequencies $omega_1$ and $omega_2$ such that:
  $
  abs(H_(p q)(omega_1)) = abs(H_(p q)(omega_2)) = (abs(H_(p q)(omega_i)))/sqrt(2),
  $
  with $omega_i in\[omega_1,omega_2\]$. These frequencies are computed from a linear interpolation of the magnitude of the FRF between the frequency lines.

  Knowing the values of $omega_i$, $omega_1$, and $omega_2$, the damping ratio for mode $i$ is determined using the formula:
  $
  eta_i = (omega_2^2 - omega_1^2)/(2 omega_i^2) .
  $

#note[
If we consider that the shape of a resonance peak is symmetric then $omega_i = (omega_1 + omega_2)/2$.

It comes that:
$
omega_2^2 - omega_1^2 approx 2 omega_i (omega_2 - omega_1).
$

Hence, the damping ratio can be approximated as:
$
eta_i approx (omega_2 - omega_1)/omega_i .
$

This formula is often given in textbooks when dealing with the half power bandwidth method.
]

Once the natural frequencies and damping ratios have been determined, the poles are recovered using the relation:
$
lambda_i = - xi_i omega_i + j omega_i sqrt(1 - xi_i^2) .
$

#warning[
Thanks to its extreme simplicity, this method allows for quick analysis. However, this method generally does not provide satisfactory results, as it relies on measuring the resonance peak, which is very difficult to measure precisely. This is why this method is mainly applicable to lightly damped structures with well-separated modes, whose transfer functions have been measured with good frequency resolution.
]

=== Circle fit method

The circle fit method is a more sophisticated method for extracting the natural frequencies and damping ratios of a system. It allows for more accurate results than the peak picking method. It is based on the fact that the admittance forms a circle (Nyquist circle) when plotted in the complex plane (see @fig-cfm). Indeed, assuming that the modes are mass-normalized, it can be shown that:
$
R e [H_(p q) ( omega )]^2 + (I m [H_(p q) ( omega )] + (Phi_i (x_p)Phi_i (x_q))/(2 eta_i omega_i^2))^2 = ((Phi_i (x_p)Phi_i (x_q))/(2 eta_i omega_i^2))^2,
$
which is the equation of a circle of radius $R = (abs(Phi_i (x_p)Phi_i (x_q)))/(2 eta_i omega_i^2)$ and center $(x_c,y_c) = lr(( 0,- (Phi_i (x_p)Phi_i (x_q))/(2 eta_i omega_i^2) ))$.

#figure(
  drawing(nyquist-circle, alt: "Circle in the lower half of the complex plane, tangent to the real axis at the origin O, with center C and the angles psi at O and theta at C locating a point of the admittance", width: 75%),
  caption: [Typical Nyquist circle of an admittance $H_(p q)(omega)$],
) <fig-cfm>
The circle fit method consists of the following steps:

+ #strong[Identification of natural frequencies]

  To identify the natural frequency of a mode $i$, we start by parameterizing the Nyquist circle by defining the angles $psi$ and $theta$ as shown in @fig-cfm. Mathematically, it can then be shown that:
  $
  omega_i^2 = (omega_1^2 tan theta_2 / 2 - omega_2^2 tan theta_1 / 2)/(tan theta_2 / 2 - tan theta_1 / 2),
  $
  where $omega_1$ and $omega_2$ are the angular frequencies such that $omega_1 < omega_i < omega_2$, while $theta_1$ and $theta_2$ are the corresponding angles of the Nyquist circle.

  These angles are defined for a circle located in the lower half-plane, i.e.~$Phi_i (x_p) Phi_i (x_q) > 0$. If the points $x_p$ and $x_q$ vibrate in opposite phase, the circle is located in the upper half-plane. The sign of the FRF is then changed, which does not modify its poles.

+ #strong[Estimation of modal damping factors]

  The damping ratio is estimated using the following formula:
  $
  eta_i = (omega_2^2 - omega_1^2)/omega_i^2 1/(tan theta_1 / 2 - tan theta_2 / 2) .
  $

#note[
Generally, the angles $theta_1$ and $theta_2$ are chosen so that:
$
theta_1 = pi / 2 upright(" and ") theta_2 = - pi / 2 .
$

The corresponding frequencies are computed from a linear interpolation of the FRF between the frequency lines.

In doing so, we have:
$
omega_i^2 = (omega_1^2 + omega_2^2)/2 upright(" and ") eta_i = (omega_2^2 - omega_1^2)/(2 omega_i^2) .
$
]

=== Least squares fit method

The least squares fit method is based on the idea of fitting the frequency response function (FRF) around the resonance peaks using a least squares approach @brandt2011.

When the natural frequencies of the modes are sufficiently spaced and the damping is low, one can write at a frequency $omega$ close to the natural frequency $f_i$:
$
H_(p q)(f)approx (zws_i A_(p q))/(f_i^2 - f^2 + 2 j xi_i f_i f) .
$

The least squares fit method consists of the following steps:

+ #strong[Definition of the system matrices]

  To construct the system matrices, we start by rewriting the previous equation as:
  $
  H_(p q)(f)(f_i^2 - f^2 + 2 j xi_i f_i f) - zws_i A_(p q) = 0 .
  $

  This equation can be rewritten as:
  $
  mat(H_(p q)(f), 2 j f H_(p q)(f), - 1) mat(f_i^2; xi_i f_i; ""_i A_(p q)) = f^2 H_(p q)(f).
  $

  If we consider $M$ frequency points around the resonance peak, we can construct the following system of equations:
  $
  mat(H_(p q)(f_1), 2 j f_1 H_(p q)(f_1), - 1; H_(p q)(f_2), 2 j f_2 H_(p q)(f_2), - 1; dots.v, dots.v, dots.v; H_(p q)(f_M), 2 j f_M H_(p q)(f_M), - 1) mat(f_i^2; xi_i f_i; ""_i A_(p q)) = mat(f_1^2 H_(p q)(f_1); f_2^2 H_(p q)(f_2); dots.v; f_M^2 H_(p q)(f_M)) .
  $

+ #strong[Least squares solution]

  The least squares solution of the previous system of equations is given by:
  $
  mat(f_i^2; xi_i f_i; ""_i A_(p q)) = (bm(A)^H bm(A))^(- 1) bm(A)^H bm(b),
  $
  where $bm(A)$ is the matrix on the left-hand side of the system of equations, $bm(b)$ is the vector on the right-hand side, and $bm(A)^H$ is the conjugate transpose of $bm(A)$.

#note[
In practice, the least squares solution is not directly computed using complex numbers, as this can lead to numerical issues. Instead, the only the real part is used to solve a real system of the same size.

The frequency points $f_1, dots, f_M$ are uniformly distributed over a band around the peak, in which the FRF is linearly interpolated between the frequency lines. The limits of the band are the points at which the average magnitude of the FRFs (in dB) is equal to the mean of its values at the peak and at the base of the peak, defined from its prominence.
]

=== Practical considerations

When using Sdof methods for modal parameter extraction, the detection of the resonance peaks is a crucial step. The accuracy of the extracted modal parameters heavily depends on the correct identification of these peaks. It is therefore recommended to visually inspect the detected peaks using the `peaks_plot` function from `StructuralVibration.jl` to ensure that they correspond to actual resonances in the FRF.

Internally, `poles_extraction` functions use the `Peaks.jl` package for peak detection. The parameters for peak detection (such as minimum prominence and width) can be adjusted to improve the accuracy of peak identification. In this functions, the average FRF amplitude across all measurement points converted in dB scale, i.e.~$macron(H)(f) = 20 log_10 (1/(n_o n_i) sum_(o = 1)^(n_o) sum_(i = 1)^(n_i) abs(H_(o i) ( f )))$, is used for peak detection.

It results that when using `peaks_plot`, it is recommended to display $macron(H)(f)$ to be consistent with the peak detection performed in `poles_extraction`.

The poles are extracted from each FRF, then averaged. The average is weighted by the squared magnitude of the FRFs at the peak $f_i$:
$ p_i = (sum_(o, i_e) abs(H_(o i_e)(f_i))^2 p_(i, o i_e))/(sum_(o, i_e) abs(H_(o i_e)(f_i))^2). $
The variance of a pole extracted from an FRF is inversely proportional to this squared magnitude. The sensors close to a node of a mode, whose FRFs are dominated by the noise and by the other modes, have thus almost no influence on its pole.

== Mode shape extraction

The mode shapes are extracted from the admittance matrix at the resonance frequency $omega_i$. In this situation, the admittance matrix is defined as:
$
bm(H) = 1/(j eta_i omega_i^2) mat(Phi_i (x_1)^2, Phi_i (x_1)Phi_i (x_2), dots.h med, Phi_i (x_1)Phi_i (x_N); Phi_i (x_2)Phi_i (x_1), Phi_i (x_2)^2, , Phi_i (x_2)Phi_i (x_N); dots.v, , dots.down, dots.v; Phi_i (x_N)Phi_i (x_1), dots.h, dots.h, Phi_i (x_N)^2),
$

where $omega_i$ and $eta_i$ have been determined using the peak picking method or the circle fit method.

To determine the mode shapes from the knowledge of a column $q$ (or a row $p$), proceed as follows:

- From the measurement of an input admittance (diagonal term of the admittance matrix), the mode shape value at point $x_q$ is obtained:
  $
  Phi_i (x_q)^2 = - eta_i omega_i^2 upright("Im")(H_(q q)(omega_i)).
  $

- From the cross-admittances (off-diagonal terms of the admittance matrix), the mode shape value at a point $x_p$ is calculated:
  $
  Phi_i (x_p)Phi_i (x_q) = - eta_i omega_i^2 upright("Im")(H_(p q)(omega_i))
  $

= Mdof methods

The Mdof methods are based on the assumption that the system can be represented as a multiple degree of freedom system. They are generally based on the construction of a high-order polynomial matrix whose coefficients are estimated from the measured FRFs. As for the SDOF methods, the estimation of the modal parameters is divided into two steps:

+ estimation of the poles of the system to extract the natural frequencies and modal damping ratios,
+ estimation of the residues to extract the mode shapes.

== Poles extraction

The poles of the system are then obtained as the roots of the characteristic polynomial associated with this polynomial matrix. Three methods are implemented in this package:

- the Least-Squares Complex Exponential (LSCE) method
- the Least-Squares Complex Frequency-domain (LSCF) method
- the Polyreference Least-Squares Complex Frequency-domain (pLSCF) method

=== LSCE method

The LSCE method is based on the assumption that the system can be modeled as a sum of complex exponentials in the time domain. The impulse response function (IRF) between an output $o$ ($o = 1,dots.h,n_o$) and an input $i$ ($i = 1,dots.h,n_i$) can be modeled as:
$
h_(o i)(t) = sum_(k = 1)^n (c_k e^(lambda_k t) + c_k^(*) e^(- lambda_k^(*) t)) = 2 R e (sum_(k = 1)^n c_k e^(lambda_k t)) .
$

When sampling the IRF at a sampling period $T_s$, one obtains the following discrete-time model:
$
h_(o i)\[m\]= 2 R e (sum_(k = 1)^n c_k z_k^m) upright(" with ") z_k = e^(lambda_k T_s),
$

for $m = 0,1,dots.h,2 n$, ($n$ is the model order). According to the Prony's method, the poles $lambda_k$ can be calculated from the roots of the following characteristic polynomial:
$
sum_(m = 0)^(2 n) beta_m z_k^m = 0 upright(" with ") beta_(2 n) = 1 .
$

The coefficients $beta_l$ of the characteristic polynomial can be estimated from the sampled IRF $h_(o i)\[m\]$. Todo so, one first multiply $h_(o i)\[m\]$ by the corresponding coefficients $beta_m$ and then sums the resulting equations for $m = 0,1,dots.h,2 n$. This leads to the following homogeneous set of equations:
$
sum_(m = 0)^(2 n) beta_m h_(o i)\[m\]= 2 R e (sum_(k = 1)^n c_k sum_(m = 0)^(2 n) beta_m z_k^m) .
$

When $z_k$ is a root of the characteristic polynomial, the right-hand side of the previous equation is equal to zero. Therefore, one can estimate the coefficients $beta_m$ by solving the following set of linear equations:
$
sum_(m = 0)^(2 n) beta_m h_(o i)\[m\]= 0 .
$

The previous equation can be derived using different set of data points, $h_(o i)\[m\]$, $h_(o i)\[m + 1\]$, $dots.h$, $h_(o i)\[m + 2 n\]$ to obtain an overdetermined set of linear equations that can be solved in the least-squares sense @brown1979. In this package, the coefficients $beta_m$ are estimated by solving the following set of equations:
$
mat(h_(o i)\[0\], h_(o i)\[1\], dots.h, h_(o i)\[2 n - 1\]; h_(o i)\[1\], h_(o i)\[2\], dots.h, h_(o i)\[2 n\]; dots.v, dots.v, dots.down, dots.v; h_(o i)\[2 n - 1\], h_(o i)\[2 n\], dots.h, h_(o i)\[4 n - 2\]) mat(beta_0; beta_1; dots.v; beta_(2 n - 1)) = - mat(h_(o i)\[2 n\]; h_(o i)\[2 n + 1\]; dots.v; h_(o i)\[4 n - 1\])
$

Once the coefficients $beta_m$ are estimated, the poles $lambda_k$ can be obtained from the roots $z_k$ of the characteristic polynomial.

=== LSCF method

According to Guillaume et al. @guillaume2003, the transfer function between an output $o$ ($o = 1,dots.h,n_o$) and an input $i$ ($i = 1,dots.h,n_i$) can be modeled in the frequency domain as:
$
hat(H)_k (omega) = (N_k (omega))/d(omega),
$

where $k = 1,dots.h,n_o n_i$ ($k =(o - 1)n_i + i$). Here, $N_k (omega)$ is the $k$-th element of the numerator matrix defined as:
$
N_k (omega) = bm(Omega)(omega)^top bold(beta)_k,
$

while $d(omega)$ is the common denominator polynomial defined as:
$
d(omega) = bm(Omega)(omega)^top bold(alpha) .
$

In the previous equations, $bm(Omega)(omega)$ is the vector of polynomial basis functions defined as:
$
bm(Omega)(omega)^top =\[1,Omega_1(omega),dots.h,Omega_n (omega)\]upright(" with ") Omega_n (omega) = exp(- i omega n T_s),
$

where $n$ is the order of the denominator polynomial (a.k.a the model order) and $T_s$ is the sampling period. The vectors $bold(beta)_k$ and $bold(alpha)$ contain the coefficients of the numerator and denominator polynomials, respectively.

Based on the previous formulation of the FRFs, the LSCF method consists in estimating the coefficients of the numerator $bold(beta)_k$ and denominator $bold(alpha)$ polynomials by minimizing the following functional:
$
J(bold(theta)) = sum_(k = 1)^(n_o n_i) sum_(j = 1)^(n_f) abs(W_k ( omega_j ) [H_k ( omega_j ) d ( omega_j ) - N_k ( omega_j )])^2,
$

where $bold(theta) =\[bold(beta)_1^top,dots.h,bold(beta)_(n_o n_i)^top,bold(alpha)^top\]^top$ is the vector of unknown parameters to be estimated, $H_k (omega_j)$ is the measured FRF at frequency $omega_j$, $n_f$ is the number of frequency lines used for the identification and $W_k (omega_j)$ is an arbitrary weighting function. In the package, a unitary weighting function is used, i.e.~$W_k (omega_j) = 1$.

The poles of the transfer function are obtained from the roots of the characteristic polynomial associated with the denominator polynomial $d(omega)$, which are computed after having estimated the coefficients $bold(alpha)$ as the argument of the minimum of the functional $J(bold(theta))$ (see Ref. \[2\] for details).

=== pLSCF method

The pLSCF method is an extension of the LSCF method that makes it possible to take into account multiple reference sensors simultaneously (see Ref. \[3\] for details). When using only one reference sensor, the pLSCF method is equivalent to the LSCF method.

In this approach, the transfer function $hat(bm(H))_o (omega)in bb(C)^(1 times n_i)$ between an output $o$ ($o = 1,dots.h,n_o$) and a set of $n_i$ inputs can be modeled in the frequency domain as:
$
hat(bm(H))_o (omega) = bm(N)_o (omega)bm(D)(omega)^(- 1),
$

where $bm(N)_o (omega)in bb(C)^(1 times n_i)$ is the numerator matrix defined as:
$
bm(N)_o (omega) = bm(Omega)(omega)^top bold(beta)_o,
$

while $bm(D)(omega)in bb(C)^(n_i times n_i)$ is the denominator matrix defined as:
$
bm(D)(omega) = bm(Omega)(omega)^top bold(alpha) .
$

Based on the previous formulation of the FRFs, the pLSCF method consists in estimating the coefficients of the numerator $bold(beta)_o$ and denominator $bold(alpha)$ polynomials. To this end, one defines the weighted error between the measured and modeled FRFs as:
$
bold(epsilon)_o (omega_j,bold(theta)) = W_o (omega_j)[bm(H)_o ( omega_j ) bm(D) ( omega_j ) - bm(N)_o ( omega_j )]
$

Then, an error matrix $bm(E)_o (bold(theta))in bb(C)^(n_f times n_i)$ is constructed by stacking the weighted errors $bold(epsilon)_o (omega_j,bold(theta))in bb(C)^(1 times n_i)$ for all frequency lines, that is:
$
bm(E)_o (bold(theta)) = mat(bold(epsilon)_o (omega_1,bold(theta)); dots.v; bold(epsilon)_o (omega_(n_f),bold(theta)))
$

Finally, the coefficients of the numerator and denominator polynomials are estimated by minimizing the following functional:
$
J(bold(theta)) = sum_(o = 1)^(n_o) norm(space.thin bm(E)_o (bold(theta)))^2 .
$

The poles of the transfer function are obtained from the characteristic polynomial associated with the denominator matrix $bm(D)(omega)$, by computing the eigenvalues of the so-called companion matrix @elkafafy2012.

=== Stabilization diagram

When carrying out an EMA, the main question that arises is how many modes (or, more precisely, poles) are contained within the frequency band of interest. Analyzing the frequency response functions (transfer functions) provides an initial estimate. However, it is difficult to distinguish between multiple or nearby modes.

The stabilisation diagram is a fundamental EMA tool as it provides a clear and concise presentation of the poles of the system under study. The idea is to adjust the transfer function model by increasing the number of poles and displaying the results on a graph. Broadly speaking, increasing the order of the model (i.e.~the number of poles) causes the true vibration modes to converge to a stable value, whereas the numerical modes appear inconsistently or randomly on the graph. Thus, as the poles converge to stable ones, markers appear on the graph to indicate the identified poles, as the order of the model is gradually increased.

The selection of poles is generally based on the stability of natural frequencies, modal damping and/or mode shapes, moving from a model order $n$ to an order $n + 1$. In this package, the stability of the natural frequencies, damping ratios and mode shapes is used to identify the physical poles of the system. By default, the maximum relative variation is set to 1% for the natural frequencies and 5% for the damping ratios, following common practice in the EMA field. The mode shapes $bm(phi.alt)^((n))$ and $bm(phi.alt)^((n + 1))$ are compared with the Modal Assurance Criterion (see #link("indicators.html")[Indicators]), which must be greater than 0.95:
$
"MAC" = abs(bm(phi.alt)^((n) sf(H)) bm(phi.alt)^((n + 1)))^2/((bm(phi.alt)^((n) sf(H)) bm(phi.alt)^((n)))(bm(phi.alt)^((n + 1) sf(H)) bm(phi.alt)^((n + 1)))) >= 0.95 .
$
The mode shapes are estimated from the residues of the poles identified at each order. With a single FRF, the MAC is always equal to 1 and does not provide any information.

In `StructuralVibration.jl`, the stabilization diagram can be obtained using the `stabilization` function along with any of the Mdof methods described above. The identified stable poles can then be visualized using the `stabilization_plot` function (see #link("../extensions/index.html#stabilization-plot")[Stabilization plot]). The diagram distinguishes the poles that are stable in frequency, damping and mode shape, those that are stable in frequency and damping only, those that are stable in frequency but not in damping, and the others. The `stabilization` function returns an `StabilizationAnalysis` structure that contains all the information related to the stabilization analysis, which allows the user to manually select the appropriate poles and to further analyze (e.g.~by using quality and analysis indicators) and visualize the results.

=== Automatic selection of the poles

The poles can be selected automatically from the stabilization diagram with `poles_selection`. The poles that are stable in natural frequency, damping ratio and mode shape are gathered by agglomerative clustering, using the following distance between two poles $i$ and $j$ @magalhaes2009:
$
d_(i j) = abs(f_i - f_j)/f_j + 1 - "MAC"_(i j) .
$
The closest poles are merged first. Two poles can be linked only if their natural frequencies differ by less than 1 % and if their MAC is greater than 0.95 (default values). In addition, a cluster contains at most one pole per model order, so that two close modes identified at the same order are not merged. Finally, the clusters whose number of poles is at least equal to 30 % of the maximum model order are assumed to be physical, and the natural frequency and damping ratio of each mode are the medians over its cluster.

```julia
#| eval: false
stab = stabilization(prob, 40, pLSCF())
sel = poles_selection(stab)
res = mode_residues(prob, sel.poles)
```

#note[
- The maximum model order must be much larger than the expected number of modes. The modes whose resonance hardly exceeds the noise are only identified at high orders: if a mode is missing, increase the maximum order, or decrease `min_ratio`.
- For close modes, `pLSCF` should be preferred to `LSCF`, provided that several references are available. With `LSCF`, noisy close modes can be replaced by a single pole.
- The result must always be checked on the stabilization diagram and by comparing the reconstructed FRFs with the measured ones.
]

=== Uncertainty of the poles <sec-poles-variance>

The random errors of the measured FRFs propagate to the poles. The resulting variances of the natural frequencies and damping ratios can be computed with `poles_variance` for the Sdof and Mdof methods, from the variance of the FRFs (see #link("../signal_processing/index.html#uncertainty-of-the-estimates")[Uncertainty of the estimates]). The complete procedure is as follows:

```julia
#| eval: false
# FRFs and their variance
H, freq, coh = tfestimate(x, y, bs, hanning, H1Est(), fs = fs)
navg = effective_averages(size(x, 2), bs, hanning)
varH = frf_variance(H, coh, navg)

# Poles and variances of the natural frequencies and damping ratios
prob = EMAProblem(H, freq, varfrf = varH)
poles, varfn, varξn = poles_variance(prob, order, LSCF(), window_input = hanning)
```

For the LSCF and pLSCF methods, the errors are propagated to the first order through each step of the method @detroyer2009. The coefficients of the denominator are the solution of the normal equations $bm(M) bold(alpha) = bm(0)$, where the last block of $bold(alpha)$ is set to the identity matrix. If $bm(M)_1$ and $bold(alpha)_1$ denote the parts of $bm(M)$ and $bold(alpha)$ associated with the unknown coefficients, a small variation $delta bm(H)$ of the FRFs leads to:
$
delta bold(alpha)_1 = - bm(M)_1^(- 1) [delta bm(M) thin bold(alpha)]_1,quad delta z_i = (bm(w)_i^sf(H) delta bm(C) thin bm(v)_i)/(bm(w)_i^sf(H) bm(v)_i),quad delta lambda_i = - (delta z_i)/(z_i Delta t),
$
where $bm(C)$ is the companion matrix, which depends linearly on $bold(alpha)_1$, $z_i = e^(- lambda_i Delta t)$ is one of its eigenvalues, and $bm(v)_i$ and $bm(w)_i$ are the corresponding right and left eigenvectors. The variation of the natural frequency and of the damping ratio are then deduced from $delta lambda_i$. They are thus expressed as:
$
delta f_i = Re (sum_(p, q, k) b_(p q k) thin delta H_(p q)(omega_k)) .
$
For the LSCE method, the errors are propagated in the same way through the inverse Fourier transform, the least-squares problem that gives the coefficients $beta_m$, and the roots of the characteristic polynomial. The low model orders and the noise can lead to a significant bias, which is not included in the variances.

For errors equally distributed between the real and imaginary parts, and independent from one FRF to another, the variance is:
$
sigma_(f_i)^2 = 1/2 sum_(p, q) sum_(k, l) sigma_(p q)(omega_k) thin sigma_(p q)(omega_l) thin Re (rho_(k - l) thin b_(p q k) b_(p q l)^(*)),
$
where $sigma_(p q)^2(omega)$ is the variance of $H_(p q)(omega)$ and $rho_(k - l)$ is the correlation between the errors at two frequency lines. It is due to the windows used to estimate the FRFs. Since the error is proportional to the product of the spectrum of the noise on the output and of the conjugate of that of the input, it involves the windows $w_x$ and $w_y$ applied to the input and output signals, of length $N$:
$
rho_m = rho_(y,m) thin rho_(x,m)^(*),quad upright("with") quad rho_(s,m) = (sum_t w_s^2(t) e^(-j 2 pi m t \/ N))/(sum_t w_s^2(t)) .
$
#note(title: [Several simultaneous inputs])[
If several correlated inputs act simultaneously, the errors of the FRFs of a given output are correlated. The covariance between the inputs, computed with `frf_covariance`, must then be given instead of the variance. Otherwise, the variances of the poles can be strongly over- or underestimated:

```julia
#| eval: false
H, freq, coh = tfestimate(x, y, bs, hanning, H1Est(MIMO()), fs = fs)
Gxx, _ = csd(x, x, bs, hanning, fs = fs)
covH = frf_covariance(H, coh, Gxx, navg)

prob = EMAProblem(H, freq, covfrf = covH)
```

The covariance matrix of each output is factorized as $bm(C)_p (omega) = bm(L)_p (omega) bm(L)_p^sf(H) (omega)$, and $b_(p q k) thin sigma_(p q)(omega_k)$ is replaced with $sum_i b_(p i k) thin L_(p,i q)(omega_k)$ in the previous expression.
]

If rectangular windows are applied to both signals, there is no correlation between different lines. If Hann windows are applied to both signals, the correlation is equal to 4/9 between two adjacent lines. Neglecting it leads to underestimating the standard deviations by about 25 to 30 % in this case. This is why the windows are arguments of `poles_variance`. If they are different, e.g.~for an impact test, both must be given, as for `tfestimate`:

```julia
#| eval: false
win_input(n) = force(n, 0.1, 0.05)
win_output(n) = exponential(n, 0.05)

H, freq, coh = tfestimate(x, y, bs, win_input, win_output, H1Est(), fs = fs)
varH = frf_variance(H, coh, nimpacts) # One block per impact, no overlap

prob = EMAProblem(H, freq, varfrf = varH)
poles, varfn, varξn = poles_variance(prob, order, LSCF(),
    window_input = win_input, window_output = win_output)
```

The same approach is applied to the Sdof methods, for which the order of the model is not required and the parameters of the peak detection can be given, as for `poles_extraction`:

```julia
#| eval: false
poles, varfn, varξn = poles_variance(prob, LSFit(), pks_indices = pks_indices)
```

The errors are propagated for each FRF, then to the weighted average of the poles over the FRFs, whose weights also depend on the FRFs. The following points must be considered:

- #strong[Peak picking:] The natural frequency is that of a frequency line, which hardly changes if the test is repeated. Its variance is therefore mainly due to the frequency resolution $Delta f$. Assuming that the error is uniformly distributed over the width of the line, $Delta f^2\/12$ is added to `varfn`. The variance of the damping ratio is accurate if the half-power level is reached on both sides of the peak. For noisy FRFs, the frequency band around the peak can be too narrow to contain it in some tests. The damping ratio is then poorly estimated and its variance can be strongly underestimated.
- #strong[Least-squares fitting:] The poles depend on the frequency band selected around each peak, because of the contribution of the neighboring modes. Since this band changes with the errors of the FRFs, the variation of its limits is included in the propagation of the errors. For closely spaced modes, it can be the main source of scatter.
- #strong[Circle fitting:] The errors change the frequencies $omega_1$ and $omega_2$ of the two points of the circle, whose angles remain equal to $plus.minus pi\/2$. The variances are accurate if the errors are small compared to the FRFs, even if the resonance is described by only a few frequency lines. For larger errors (e.g.~a standard deviation of 1 % of the maximum of the FRFs), the variances computed from a single test are scattered: they are generally of the right order, but can be strongly overestimated for some tests.
- #strong[Peak detection:] The peaks are assumed to be the same if the test is repeated. For noisy FRFs, `pks_indices` or `min_prom` should be used to discard the spurious peaks.

#warning(title: [The variance is not the total error])[
The variance describes the scatter of the poles that would be obtained by repeating the test. It does not include the #strong[bias], i.e.~the difference between the average of the identified poles and the true ones, due to the leakage, to the choice of the model order, and to the method itself. In particular, the LSCF and pLSCF methods are biased in the presence of noise, and mainly underestimate the damping ratios. The Sdof methods are biased by the frequency resolution and by the contribution of the neighboring modes. As the number of FRFs and frequency lines increases, the variance tends to zero, but not the bias, which can then be much larger than the standard deviation. The interval $f_i plus.minus 2 sigma_(f_i)$ must therefore not be considered as an interval containing the true value without checking the bias, e.g.~by comparing several model orders.

Furthermore, the errors are assumed to be independent from one output to another, which is not the case if they come from an unmeasured excitation or from the leakage. This also applies if the covariance between the inputs is given.
]

== Mode shape extraction

Once the poles of the system have been identified using one of the Mdof methods described above, the residues can be computed to extract the mode shapes. In this package, the residues are computed using a least-squares approach based on the formulation of the FRFs as a sum of rational functions. The FRF between an output $p$ ($p = 1,dots.h,n_o$) and an input $q$ ($q = 1,dots.h,n_i$) can be expressed as:
$
H_(p q)(omega) = sum_(i = 1)^n ((zws_i R_(p q))/(j omega - lambda_i) + (zws_i R_(p q)^(*))/(j omega - lambda_i^(*))),
$

where $zws_i R_(p q)$ is the residue associated with the pole $lambda_i$.

At a frequency line $omega$, the previous equation can be rewritten in matrix form as:
$
H_(p q)(omega) = mat(1/(j omega - lambda_1), dots.h, 1/(j omega - lambda_n), 1/(j omega - lambda_1^(*)), dots.h, 1/(j omega - lambda_n^(*))) mat(zws_1 R_(p q); dots.v; zws_n R_(p q); zws_1 R_(p q)^(*); dots.v; zws_n R_(p q)^(*))
$

Repeating the previous equation for all frequency lines leads to the following system of equations:
$
mat(H_(p q)(omega_1); H_(p q)(omega_2); dots.v; H_(p q)(omega_(n_f))) = mat(1/(j omega_1 - lambda_1), dots.h, 1/(j omega_1 - lambda_n), 1/(j omega_1 - lambda_1^(*)), dots.h, 1/(j omega_1 - lambda_n^(*)); 1/(j omega_2 - lambda_1), dots.h, 1/(j omega_2 - lambda_n), 1/(j omega_2 - lambda_1^(*)), dots.h, 1/(j omega_2 - lambda_n^(*)); dots.v, dots.v, dots.v, dots.v, dots.v, dots.v; 1/(j omega_(n_f) - lambda_1), dots.h, 1/(j omega_(n_f) - lambda_n), 1/(j omega_(n_f) - lambda_1^(*)), dots.h, 1/(j omega_(n_f) - lambda_n^(*))) mat(zws_1 R_(p q); dots.v; zws_n R_(p q); zws_1 R_(p q)^(*); dots.v; zws_n R_(p q)^(*))
$

This system of equations can be solved in the least-squares sense to estimate the residues $zws_i R_(p q)$. However, the measured FRFs also contain the contribution of the modes outside the frequency range, which would be assigned to the identified modes. To avoid this, the `mode_residues` function solves the following problem:
$
min_(zws_i R_(p q), zws_i S_(p q), L_(p q), U_(p q)) sum_k w_(p q)(omega_k)^2 abs(H_(p q)(omega_k) - sum_(i = 1)^n [(zws_i R_(p q))/(j omega_k - lambda_i) + (zws_i S_(p q))/(j omega_k - lambda_i^(*))] + L_(p q) / omega_k^2 - U_(p q))^2,
$
where:

- the lower and upper residuals $L_(p q)$ and $U_(p q)$, and the residues $zws_i S_(p q)$ of the conjugate poles, which are independent unknowns, vary slowly over the frequency range. They absorb the contribution of the modes outside this range. The residuals alone would not be sufficient when a mode is close to the limits of the frequency range, because its contribution is not constant.

- the weights $w_(p q)(omega_k)$ are equal to 1 by default. If the variance of the FRFs is given by the keyword `varfrf` of `EMAProblem` (see #link(<sec-poles-variance>)[Uncertainty of the poles]), they are equal to the inverse of the standard deviation of $H_(p q)(omega_k)$, so that the most accurate frequency lines have more importance.

Only the residues $zws_i R_(p q)$ are returned. The other terms have no physical meaning when taken separately, since they compensate for each other. In particular, $L_(p q)$ and $U_(p q)$ are not the residuals used to reconstruct the FRFs (see #link(<sec-frf-reconstruction>)[FRF reconstruction]).

From the estimated residues, the mode shapes can be extracted using the following relation:
$
zws_i R_(p q) = c_i phi.alt_(p,i) phi.alt_(q,i),
$

where $c_i$ is a scaling factor, $phi.alt_(p,i)$ (resp. $phi.alt_(q,i)$) is the $p$-th (resp. $q$-th) component of the mode shape associated with the $i$-th mode.

To solve for the mode shapes, a collocated measurement is required, i.e.~$p = q$. Thus, the mode shape components can be obtained as:
$
phi.alt_(p,i) = sqrt((zws_i R_(p p))/c_i) thick upright(" and ") thick phi.alt_(q,i) = (zws_i R_(p q))/sqrt(c_i thick zws_i R_(p p)) .
$

Here, the scaling factors $c_i$ can be computed based on a normalization criterion. In this package, the scaling factors are computed such that the modal mass of each mode shape is equal to one (mass normalization). The mode shapes can then be extracted using the `modeshape_extraction` function.

At this stage, it is important to note that the mode shapes are complex-valued. If the modes are known to be real (after checking the #link("indicators.html#mode-complexity-indicators")[Mode complexity indicators]), a real-normalization transformation can be applied to the mode shapes @hiremaglur2014. Here, we adopt the widely used approach based on the computation of the phase angle that minimizes the imaginary part of the mode shape.

Given a complex mode shape $bold(Psi)_i$, the real-normalized mode shape $macron(bold(Psi))_i^(r e a l)$ is obtained as:

$
macron(bold(Psi))_i^(r e a l) = Re (bold(Psi)_i e^(- j theta_i)),
$
where $theta_i$ is the phase angle between the real and imaginary parts of the mode shape. This angle is computed from the coefficient (gradient) of the straight line that best fits the points $(Re(Psi_k),Im(Psi_k))$. This procedure is implemented in the `real_normalization` function.

=== Uncertainty of the residues and mode shapes <sec-residues-variance>

The approach described in #link(<sec-poles-variance>)[Uncertainty of the poles] is extended to the residues with `residues_variance`, and to the mode shapes with `modeshapes_variance`:

```julia
#| eval: false
prob = EMAProblem(H, freq, varfrf = varH)
poles = poles_extraction(prob, order, LSCF())

res, varres = residues_variance(prob, poles, order, LSCF(), window_input = hanning)
ms, varms = modeshapes_variance(prob, poles, order, LSCF(), dpi = dpi,
    modetype = RealModes(), real_normalized = true, window_input = hanning)
```

For a given FRF, the residues and the residuals are gathered in the solution $bold(x)$ of the least-squares problem $bm(W) bm(P) bold(x) = bm(W) bold(h)$, where $bold(h)$ contains the values of the FRF, $bm(W)$ the weights and $bm(P)$ the basis functions, which depend on the poles. To the first order, the variation of the solution is:
$
delta bold(x) = bm(P)^+ (delta bold(h) - delta bm(P) thin bold(x)) + (bm(P)^sf(H) bm(W)^2 bm(P))^(- 1) delta bm(P)^sf(H) bm(W)^2 (bold(h) - bm(P) bold(x)),quad upright("with") quad bm(P)^+ = (bm(P)^sf(H) bm(W)^2 bm(P))^(- 1) bm(P)^sf(H) bm(W)^2 .
$

The first term is the direct effect of the errors of the FRF. The others are due to the variations $delta lambda_i$ of the poles, which determine $delta bm(P)$. Since the poles are extracted from the same FRFs, these effects are correlated. They must be expressed as a function of the errors of the FRFs before computing the variances, instead of adding their variances. The mode shapes are differentiable functions of the residues and of the poles, to which the errors are propagated in the same way, including the scaling by the driving point residue, the modal mass and the real normalization.

The following points must be considered:

- The poles can be a selection of those extracted at the given order, e.g.~the physical ones.
- If `order` and the algorithm are omitted, the poles are assumed to be exact. The variances can then be strongly underestimated, because the error of a residue is strongly related to that of the damping ratio.
- The variance of a complex quantity is the sum of the variances of its real and imaginary parts. To obtain the standard deviations of real mode shapes, use `real_normalized = true`.
- Only the random errors are included. The bias due to the modes out of the frequency range or to the leakage is not.

== Maximum likelihood estimation (MLMM) <sec-mlmm>

The poles and the residues are identified above in two successive steps, by linear least-squares methods whose weights are not optimal. The MLMM method (Maximum Likelihood estimation based on the Modal Model) refines these results by fitting directly the modal model to the FRFs @elkafafy2013. It is not a new way to extract the poles from a model order: it starts from poles that are already selected, and improves them together with the residues.

```julia
#| eval: false
prob = EMAProblem(H, freq, varfrf = varH)
poles = poles_selection(stabilization(prob, 30, pLSCF()))

mlmm = solve(prob, poles, MLMM(), window_input = hanning)
mlmm.sol       # EMASolution: poles, mode shapes, residues, residuals
mlmm.varfn     # Variances of the natural frequencies
mlmm.varξn     # Variances of the damping ratios
```

The FRFs are described by the model used for the #link(<sec-frf-reconstruction>)[FRF reconstruction], in which the residues are the product of a mode shape $bold(psi)_i$ and of the participation factors $bold(l)_i$ of the inputs:
$
hat(bm(H))(omega) = sum_(i = 1)^M [(bold(psi)_i bold(l)_i^sf(T))/(j omega - lambda_i) + (bold(psi)_i bold(l)_i^sf(T))^(*)/(j omega - lambda_i^(*))] - bm(L)/omega^2 + bm(U),
$
where the residuals $bm(L)$ and $bm(U)$ are real. The parameters minimize the following cost function, which gives the maximum likelihood estimates if the errors of the FRFs are Gaussian and independent from one frequency line to another:
$
ell = sum_(p, q, k) abs(H_(p q)(omega_k) - hat(H)_(p q)(omega_k))^2 / (upright("var")[H_(p q)(omega_k)]).
$

If the covariance between the inputs is given (keyword `covfrf` of `EMAProblem`), it replaces the variance in this expression. If neither of them is given, all the values of the FRFs have the same weight, and the variances of the modal parameters are not computed.

The minimization is performed as follows:

- The initial residues are given by `mode_residues`, and factorized by a singular value decomposition. Since $bold(psi)_i$ and $bold(l)_i$ are defined up to a constant, the largest component of $bold(l)_i$ is set to 1.
- For given poles and participation factors, the mode shapes and the residuals are the solution of a linear least-squares problem, independent for each output. They are eliminated, so that only the poles and the participation factors remain in the nonlinear problem, whose size does not depend on the number of outputs.
- This problem is solved with the Levenberg-Marquardt algorithm. A step is accepted if it reduces the cost and if the poles remain stable. The fields `cost0`, `cost`, `niter` and `converged` of the solution describe the convergence.

The variances of the natural frequencies and damping ratios are deduced from the Jacobian matrix of the errors at the solution. Because of the windows, the errors of neighboring lines are correlated (see #link(<sec-poles-variance>)[Uncertainty of the poles]). The variances take this correlation into account, whereas the inverse of the normal matrix alone would underestimate them.

#note(title: [`poles_variance` or MLMM?])[
`poles_variance` quantifies the uncertainty of the poles given by a method, without modifying them. MLMM estimates new poles, and gives the uncertainty of these new poles. The two sets of variances are thus not interchangeable.

In both cases, only the random errors are included. Neither the leakage, nor a missing or superfluous mode, nor a nonlinear behavior is covered. If the model is exact, the final cost is close to twice the number of values of the FRFs, minus the number of real parameters. A much larger cost reveals errors of the model, and variances that are too small.
]

The following points must be considered:

- The initial poles must be physical. MLMM does not add modes, and only removes some of them if it is requested (see #link(<sec-mlmm-reject>)[Rejection of non-physical modes]). A spurious pole can prevent the convergence or lead to a meaningless mode.
- The algorithm converges to a local minimum. The initial poles must therefore be close enough to the solution, as those given by the stabilization diagram.
- The modes outside the frequency range are only described by the residuals. If a mode is close to the limits of the range, extend the range to include it.

=== Physical constraints

Two constraints can be imposed during the minimization @elkafafy2016. The result is then the best model that satisfies them, whereas modifying the modal parameters afterwards degrades the fit.

```julia
#| eval: false
alg = MLMM(modetype = RealModes(), reciprocity = true)
mlmm = solve(prob, poles, alg, driving_points = [(1, 1), (5, 2)])
```

- `modetype = RealModes()` imposes real mode shapes, i.e. purely imaginary residues. This corresponds to a proportional damping, as in most finite element models. If the damping is not proportional, the damping ratios can be biased.
- `reciprocity = true` imposes $H_(p q) = H_(q p)$ between the driving points, given by `driving_points` as pairs (output, input). For each mode, the components of the mode shape at the driving points are then proportional to the participation factors, and the corresponding residuals are symmetric. At least two driving points are required.

The final cost cannot be lower than that obtained without constraint. A large increase shows that the structure, or the measurement, does not satisfy the constraint. The variances assume that it is satisfied.

=== Rejection of non-physical modes <sec-mlmm-reject>

Adding a mass to a structure cannot increase its natural frequencies. The sensitivity of the damped natural frequency $Omega_i$ of the mode $i$ to a mass $m_p$ added at a driving point $p$ is @elkafafy2019:
$
(partial Omega_i)/(partial m_p) = upright("Im")(- lambda_i^2 thin zws_i R_(p p)).
$

With `MLMM(reject = true)`, the modes for which it is positive are removed from the initial set, then after each iteration. The field `kept` of the solution gives the indices of the initial poles that are kept.

- The article does not specify how several driving points are combined. Here, a mode is rejected if the sensitivity is positive at one of them. This choice is consistent with the simulation example of the article, in which the four spurious modes added to the five physical ones are all rejected in 88 % of the tests, compared to 83 to 91 % with this implementation.
- The driving points must not be on a node of a physical mode, where the sign of the sensitivity is determined by the noise. An error in the sign of a sensor leads to the rejection of the physical modes.
- Some spurious modes can remain. They can generally be recognized by the large variance of their natural frequency.

= FRF reconstruction <sec-frf-reconstruction>

From the identified modal parameters (poles and residues), it is possible to reconstruct the frequency response functions (FRFs) of the system under study using the `frf_reconstruction` function. This function implements the following relation for a number $M$ of identified modes:

$
H_(p q)(omega) = sum_(i = 1)^M [(zws_i R_(p q))/(j omega - lambda_i) + (zws_i R_(p q)^(*))/(j omega - lambda_i^(*))],
$

where:

- $lambda_i = - xi_i thin omega_i + j thin Omega_i$ is the pole related to the mode $i$, with:
  - $Omega_i = omega_i sqrt(1 - xi_i^2)$ is the damped natural frequency of the mode $i$, with $omega_i = abs(lambda_i)$.
  - $xi_i = - (upright("Re")(lambda_i))/omega_i$ the modal damping factor of the mode $i$
- $zws_i R_(p q) = c_i thin phi.alt_i (x_p)thin phi.alt_i (x_q)$ is the residue of the mode $i$, with:
  - $phi.alt_i (x_p)$ the mode shape of the mode $i$ at point $x_p$
  - $c_i = 1/(2 j M_i Omega_i)$ the normalization constant of the mode shape of the mode $i$

In practice, however, the reconstructed FRF may not perfectly match the experimental FRF due to the unmodeled contribution of the modes outside the frequency range of interest. To account for this, it is common to include lower and upper residuals in the FRF reconstruction. This means that the admittance matrix can be expressed as:
$
H_(p q)(omega) = sum_(i = 1)^M [(zws_i R_(p q))/(j omega - lambda_i) + (zws_i R_(p q)^(*))/(j omega - lambda_i^(*))] - L_(p q) / omega^2 + U_(p q),
$

where $L_(p q)$ and $U_(p q)$ are the lower and upper residuals, respectively. These residuals can be computed using the `compute_residuals` function.

#note(title: [Residuals and reconstruction])[
Residuals are also estimated by `mode_residues`, but together with independent residues for the conjugate poles, whereas the previous equation assumes that they are the conjugates of $zws_i R_(p q)$. The residuals consistent with this assumption must therefore be computed afterwards with `compute_residuals`, from the poles and the residues. The same weighting is applied if the variance of the FRFs is given.
]

Finally, when only real mode shapes are available, it is possible to compute the residues from the modal parameters using the `mode2residues` function. This function implements the following relation:
$
zws_i R_(p q) = c_i thin phi.alt_i (x_p)thin phi.alt_i (x_q),
$

where $phi.alt_i (x_p)$ is the mode shape of the mode $i$ at point $x_p$ and $c_i = 1/(2 j M_i Omega_i)$ is the normalization constant of the mode shape of the mode $i$. Here, $M_i = 1$, since the mode shapes are mass-normalized during the extraction process.

= API

#strong[Data types]

#api("EMAProblem")[
```julia
#| echo: false
#| results: typst
apidoc(@doc EMAProblem)
```
]

#api("EMASolution")[
```julia
#| echo: false
#| results: typst
apidoc(@doc EMASolution)
```
]

#api("StabilizationAnalysis")[
```julia
#| echo: false
#| results: typst
apidoc(@doc StabilizationAnalysis)
```
]

#api("PolesSelection")[
```julia
#| echo: false
#| results: typst
apidoc(@doc PolesSelection)
```
]

#api("PeakPicking")[
```julia
#| echo: false
#| results: typst
apidoc(@doc PeakPicking)
```
]

#api("CircleFit")[
```julia
#| echo: false
#| results: typst
apidoc(@doc CircleFit)
```
]

#api("LSFit")[
```julia
#| echo: false
#| results: typst
apidoc(@doc LSFit)
```
]

#api("LSCE")[
```julia
#| echo: false
#| results: typst
apidoc(@doc LSCE)
```
]

#api("LSCF")[
```julia
#| echo: false
#| results: typst
apidoc(@doc LSCF)
```
]

#api("pLSCF")[
```julia
#| echo: false
#| results: typst
apidoc(@doc pLSCF)
```
]

#api("MLMM")[
```julia
#| echo: false
#| results: typst
apidoc(@doc MLMM)
```
]

#api("MLMMSolution")[
```julia
#| echo: false
#| results: typst
apidoc(@doc MLMMSolution)
```
]

#strong[Related functions]

#api("poles_extraction")[
```julia
#| echo: false
#| results: typst
apidoc(@doc poles_extraction(::EMAProblem, ::CircleFit))
```
]

#api("poles_selection")[
```julia
#| echo: false
#| results: typst
apidoc(@doc poles_selection)
```
]

#api("poles_variance")[
```julia
#| echo: false
#| results: typst
apidoc(@doc poles_variance(::EMAProblem, ::Int, ::LSCF))
```
]

#api("mode_residues")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mode_residues)
```
]

#api("modeshape_extraction")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modeshape_extraction(::EMAProblem, ::Vector{T}, ::CircleFit; ::Symbol) where {T <: Complex})
```
]

#api("residues_variance")[
```julia
#| echo: false
#| results: typst
apidoc(@doc residues_variance)
```
]

#api("modeshapes_variance")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modeshapes_variance)
```
]

#api("modal2poles")[
```julia
#| echo: false
#| results: typst
apidoc(@doc modal2poles)
```
]

#api("poles2modal")[
```julia
#| echo: false
#| results: typst
apidoc(@doc poles2modal)
```
]

#api("real_normalization")[
```julia
#| echo: false
#| results: typst
apidoc(@doc real_normalization)
```
]

#api("solve")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(::EMAProblem, ::PeakPicking))
```
]

#api("solve (MLMM)")[
```julia
#| echo: false
#| results: typst
apidoc(@doc solve(::EMAProblem, ::AbstractVector{<:Complex}, ::MLMM))
```
]

#api("frf_reconstruction")[
```julia
#| echo: false
#| results: typst
apidoc(@doc frf_reconstruction)
```
]

#api("compute_residuals")[
```julia
#| echo: false
#| results: typst
apidoc(@doc compute_residuals)
```
]

#api("mode2residues")[
```julia
#| echo: false
#| results: typst
apidoc(@doc mode2residues)
```
]

= Example

== Data preparation and FRF calculation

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
xexc = 0:0.05:L
xm = xexc[2]

# Mode calculation - Simply supported boundary conditions
beam = Beam(L, S, Iz, E, ρ)
fmax = 500.

ωn, kn = modefreq(beam, 2fmax)
ms_exc = modeshape(beam, kn, xexc)
ms_m = modeshape(beam, kn, xm)

# FRF calculation
freq = 1.:0.1:fmax
prob = ModalFRFProblem(ωn, ξ, freq, ms_m, ms_exc)
H = solve(prob).u
```

== Sdof methods

=== Peak detection checking

```julia
using Statistics

Habs_dB = vec(20log10.(mean(abs, H, dims = [1, 2])))
peaks_plot(freq, Habs_dB, xlabel = "Frequency (Hz)", ylabel = "Admittance (dB, ref: 1 m/N)")
```

=== Modes extraction

```julia
#| results: hide
# Natural frequencies and damping ratios extraction
prob_sdof = EMAProblem(H, freq)
poles_pp = poles_extraction(prob_sdof, PeakPicking())
poles_cf = poles_extraction(prob_sdof, CircleFit())
poles_lsf = poles_extraction(prob_sdof, LSFit())

# Mode shape extraction
dpi = [1, 2]
ms_id = modeshape_extraction(prob_sdof, poles_lsf, LSFit(), dpi = dpi)
```

```julia
#| echo: false
# Natural frequencies and damping ratios
fn_pp, ξn_pp = poles2modal(poles_pp)
fn_cf, ξn_cf = poles2modal(poles_cf)
fn_lsf, ξn_lsf = poles2modal(poles_lsf)

fig_f = Figure()
ax_f1 = Axis(fig_f[1, 1], title = "Natural frequencies", xlabel = "Mode ID", ylabel = "Natural frequency (Hz)")
ax_f2 = Axis(fig_f[1, 2], title = "Damping ratios", xlabel = "Mode ID", ylabel = "Damping ratio  (%)")

scatter!(ax_f1, 1:4, ωn[1:4]/2π, marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f1, 1:4, fn_pp, markersize = 20, label = "Peak picking")
scatter!(ax_f1, 1:4, fn_cf, marker = :star4, markersize = 15, label = "Circle fit")
scatter!(ax_f1, 1:4, fn_lsf, marker = :circle, markersize = 10, label = "Least squares fit")
axislegend(ax_f1, position = :lt)

scatter!(ax_f2, 1:4, 100ξ*ones(4), marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f2, 1:4, 100ξn_pp, markersize = 20, label = "Peak picking")
scatter!(ax_f2, 1:4, 100ξn_cf, marker = :star4, markersize = 15, label = "Circle fit")
scatter!(ax_f2, 1:4, 100ξn_lsf, marker = :circle, markersize = 10, label = "Least squares fit")

display(fig_f);

# Mode shapes
fig_mode = Figure()
ax_mode1 = Axis(fig_mode[1, 1], title = "Mode shape 1", ylabel = "Value")
ax_mode2 = Axis(fig_mode[1, 2], title = "Mode shape 2")
ax_mode3 = Axis(fig_mode[2, 1], title = "Mode shape 3", xlabel = "Position (m)", ylabel = "Value")
ax_mode4 = Axis(fig_mode[2, 2], title = "Mode shape 4", xlabel = "Position (m)")

lines!(ax_mode1, xexc, ms_exc[:, 1], label = "Reference")
lines!(ax_mode1, xexc, ms_id[:, 1], linestyle = :dash, label = "Estimated")
xlims!(ax_mode1, 0, L)
axislegend(ax_mode1, position = :cb)

lines!(ax_mode2, xexc, ms_exc[:, 2], label = "Reference")
lines!(ax_mode2, xexc, ms_id[:, 2], linestyle = :dash, label = "Estimated")
xlims!(ax_mode2, 0, L)

lines!(ax_mode3, xexc, ms_exc[:, 3], label = "Reference")
lines!(ax_mode3, xexc, ms_id[:, 3], linestyle = :dash, label = "Estimated")
xlims!(ax_mode3, 0, L)

lines!(ax_mode4, xexc, ms_exc[:, 4], label = "Reference")
lines!(ax_mode4, xexc, ms_id[:, 4], linestyle = :dash, label = "Estimated")
xlims!(ax_mode4, 0, L)

display(fig_mode);
```

=== FRF reconstruction

```julia
#| results: hide
# Computation of the mode residues
res_pp = mode2residues(ms_id, poles_pp, [2], 1:21)[1]

# FRF reconstruction - without residuals
H_sdof = frf_reconstruction(res_pp, poles_pp, freq)

# FRF reconstruction - with residuals
lr, ur = compute_residuals(prob_sdof, res_pp, poles_pp)
H_sdof2 = frf_reconstruction(res_pp, poles_pp, freq, lr = lr, ur = ur)
```

```julia
#| echo: false
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Frequency (Hz)", ylabel = "Admittance (dB, ref: 1 m/N)", title = "FRF Reconstruction using Sdof method")
lines!(ax, freq, 20log10.(abs.(H[1, 2, :])), label = "Original FRF")
lines!(ax, freq, 20log10.(abs.(H_sdof[1, 2, :])); linestyle = :dash, label = "Reconstructed FRF (no residuals)")
lines!(ax, freq, 20log10.(abs.(H_sdof2[1, 2, :])); linestyle = :dot, label = "Reconstructed FRF (with residuals)")
xlims!(ax, freq[1], freq[end])
axislegend(ax; position = :rt)

display(fig);
```

== Mdof methods

=== Poles extraction

```julia
# EMA problem
prob_mdof = EMAProblem(H, freq)

# Poles extraction
order = 10 # Model order
p_lsce = poles_extraction(prob_mdof, order, LSCE())
p_lscf = poles_extraction(prob_mdof, order, LSCF())
p_plscf = poles_extraction(prob_mdof, order, pLSCF())

# Stabilization diagram analysis using the LSCF method
stab = stabilization(prob_mdof, order, LSCF())

# Visualization of the stabilization diagram
stabilization_plot(stab)
```

The poles can also be selected automatically, from a stabilization diagram with a higher maximum order:

```julia
sel = poles_selection(stabilization(prob_mdof, 30, LSCF()))
fn_sel, ξn_sel = poles2modal(sel.poles)

for (f, ξ, n) in zip(fn_sel, ξn_sel, sel.noccur)
    println("f = ", round(f, digits = 2), " Hz, ξ = ", round(100ξ, digits = 2), " %, stable at ", n, " orders")
end
```

```julia
#| echo: false
# Natural frequencies and damping ratios

fn_lsce, dr_lsce = poles2modal(p_lsce)
fn_lscf, dr_lscf = poles2modal(p_lscf)
fn_plscf, dr_plscf = poles2modal(p_plscf)

fig_f = Figure()
ax_f1 = Axis(fig_f[1, 1], title = "Natural frequencies", xlabel = "Mode ID", ylabel = "Natural frequency (Hz)")
ax_f2 = Axis(fig_f[1, 2], title = "Damping ratios", xlabel = "Mode ID", ylabel = "Damping ratio  (%)")

scatter!(ax_f1, 1:4, ωn[1:4]/2π, marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f1, 1:4, fn_lsce, markersize = 20, label = "LSCE")
scatter!(ax_f1, 1:4, fn_lscf, marker = :star4, markersize = 15, label = "LSCF")
scatter!(ax_f1, 1:4, fn_plscf, marker = :circle, markersize = 10, label = "pLSCF")
axislegend(ax_f1, position = :lt)

scatter!(ax_f2, 1:4, 100ξ*ones(4), marker = :rect, markersize = 25, label = "Reference")
scatter!(ax_f2, 1:4, 100dr_lsce, markersize = 20, label = "LSCE")
scatter!(ax_f2, 1:4, 100dr_lscf, marker = :star4, markersize = 15, label = "LSCF")
scatter!(ax_f2, 1:4, 100dr_plscf, marker = :circle, markersize = 10, label = "pLSCF")

display(fig_f);
```

=== Uncertainty of the poles

In this example, the standard deviations computed by `poles_variance` for a single test are compared to those of the poles identified from 100 simulated tests. Three FRFs are used, with independent errors, whose standard deviation is equal to 2 % of the RMS value of the FRFs.

```julia
#| results: hide
using Random, Statistics
Random.seed!(1)

# Exact FRFs and variance of the errors
freq_var = 1.:0.2:fmax
H_var = solve(ModalFRFProblem(ωn, ξ, freq_var, ms_m, ms_exc[[2, 7, 10], :])).u
varH = fill(0.02^2*mean(abs2, H_var), size(H_var))

# Simulated tests
function identify()
    noise = sqrt.(varH/2).*complex.(randn(size(varH)), randn(size(varH)))
    prob = EMAProblem(H_var .+ noise, freq_var, varfrf = varH)

    # The errors are independent from one frequency line to another
    return poles_variance(prob, 20, LSCF(), window_input = rect)
end

# Standard deviations computed from one test
poles_var, varfn, varξn = identify()

# Standard deviations of the poles identified from 100 tests
tests = [poles2modal(identify()[1]) for _ in 1:100]
std_fn = std(first.(tests))
std_ξn = std(last.(tests))
```

```julia
#| echo: false
fig_std = Figure()
ax_std1 = Axis(fig_std[1, 1], title = "Natural frequencies", xlabel = "Mode ID", ylabel = "Standard deviation (Hz)", limits = (nothing, (0, nothing)))
ax_std2 = Axis(fig_std[1, 2], title = "Damping ratios", xlabel = "Mode ID", ylabel = "Standard deviation (%)", limits = (nothing, (0, nothing)))

scatter!(ax_std1, 1:4, std_fn, marker = :rect, markersize = 20, label = "100 tests")
scatter!(ax_std1, 1:4, sqrt.(varfn), markersize = 14, label = "poles_variance")
axislegend(ax_std1, position = :lt)

scatter!(ax_std2, 1:4, 100std_ξn, marker = :rect, markersize = 20, label = "100 tests")
scatter!(ax_std2, 1:4, 100sqrt.(varξn), markersize = 14, label = "poles_variance")

display(fig_std);
```

A single test is sufficient to estimate the scatter of the identified poles.

=== Mode shape extraction

```julia
#| results: hide
# Driving point indices
dpi = [1, 2]

# Computation of the mode residues
res = mode_residues(prob_mdof, p_lscf)

# Extraction of the mode shapes
ms_est = modeshape_extraction(res, p_lscf, LSCF(), dpi = dpi, modetype = RealModes())[1]

# Convert to real mode shapes
ms_est_real = real_normalization(ms_est)
```

```julia
#| echo: false
# Mode shapes
fig_mode = Figure()
ax_mode1 = Axis(fig_mode[1, 1], title = "Mode shape 1", ylabel = "Value")
ax_mode2 = Axis(fig_mode[1, 2], title = "Mode shape 2")
ax_mode3 = Axis(fig_mode[2, 1], title = "Mode shape 3", xlabel = "Position (m)", ylabel = "Value")
ax_mode4 = Axis(fig_mode[2, 2], title = "Mode shape 4", xlabel = "Position (m)")

lines!(ax_mode1, xexc, ms_exc[:, 1], label = "Reference")
lines!(ax_mode1, xexc, ms_est_real[:, 1], linestyle = :dash, label = "Estimated")
xlims!(ax_mode1, 0, L)
axislegend(ax_mode1, position = :cb)

lines!(ax_mode2, xexc, ms_exc[:, 2], label = "Reference")
lines!(ax_mode2, xexc, ms_est_real[:, 2], linestyle = :dash, label = "Estimated")
xlims!(ax_mode2, 0, L)

lines!(ax_mode3, xexc, ms_exc[:, 3], label = "Reference")
lines!(ax_mode3, xexc, ms_est_real[:, 3], linestyle = :dash, label = "Estimated")
xlims!(ax_mode3, 0, L)

lines!(ax_mode4, xexc, ms_exc[:, 4], label = "Reference")
lines!(ax_mode4, xexc, ms_est_real[:, 4], linestyle = :dash, label = "Estimated")
xlims!(ax_mode4, 0, L)

display(fig_mode);
```

=== Uncertainty of the mode shapes

The standard deviations computed by `modeshapes_variance` for a single test are compared to those of the mode shapes identified from 100 simulated tests, with the same level of errors as for the poles.

```julia
#| results: hide
# Exact FRFs and variance of the errors
H_msv = solve(ModalFRFProblem(ωn, ξ, freq_var, ms_m, ms_exc)).u
varH_msv = fill(0.02^2*mean(abs2, H_msv), size(H_msv))

# Simulated tests
function noisy_problem()
    noise = sqrt.(varH_msv).*randn(ComplexF64, size(H_msv))
    return EMAProblem(H_msv .+ noise, freq_var, varfrf = varH_msv)
end

kw_ms = (dpi = dpi, modetype = RealModes())
function identify_modeshapes()
    prob = noisy_problem()
    poles = poles_extraction(prob, 20, LSCF())
    Ψ = modeshape_extraction(mode_residues(prob, poles), poles, LSCF(); kw_ms...)[1]

    return real_normalization(Ψ)
end

# Standard deviations computed from one test
prob_msv = noisy_problem()
poles_msv = poles_extraction(prob_msv, 20, LSCF())
ms_var, varms = modeshapes_variance(prob_msv, poles_msv, 20, LSCF(); kw_ms..., real_normalized = true, window_input = rect)

# Standard deviations of the mode shapes identified from 100 tests
std_ms = std([identify_modeshapes() for _ in 1:100])
```

```julia
#| echo: false
fig_msv = Figure()
for i in 1:4
    row, col = fldmod1(i, 2)
    ax = Axis(fig_msv[row, col], title = "Mode shape $i", xlabel = row == 2 ? "Position (m)" : "", ylabel = col == 1 ? "Standard deviation" : "", limits = (0, L, 0, nothing))
    scatter!(ax, xexc, std_ms[:, i], marker = :rect, markersize = 12, label = "100 tests")
    scatter!(ax, xexc, sqrt.(varms[:, i]), markersize = 8, label = "modeshapes_variance")
    i == 1 && Legend(fig_msv[3, 1:2], ax, orientation = :horizontal)
end

display(fig_msv);
```

=== Maximum likelihood estimation

The poles identified from the previous simulated test are refined with the MLMM method. The errors of the FRFs being independent here, the rectangular window is used.

```julia
mlmm = solve(prob_msv, poles_msv, MLMM(), window_input = rect)

(; converged = mlmm.converged, niter = mlmm.niter, cost0 = mlmm.cost0, cost = mlmm.cost)
```

For an exact model, the expected cost would be 104622, i.e.~twice the number of values of the FRFs (21 FRFs and 2496 frequency lines) minus the 210 real parameters. The final cost is slightly higher, because the residuals do not describe exactly the contribution of the two modes above the frequency range.

The errors of the damping ratios are then computed for 100 simulated tests, before and after the refinement.

```julia
#| results: hide
function identify_damping()
    prob = noisy_problem()
    poles = poles_extraction(prob, 20, LSCF())
    refined = solve(prob, poles, MLMM(), window_input = rect).sol.poles

    return [poles2modal(poles)[2] poles2modal(refined)[2]]
end

ξ_tests = [identify_damping() for _ in 1:100]
rms_ξ = sqrt.(mean([abs2.(x .- ξ) for x in ξ_tests]))
```

```julia
#| echo: false
fig_mlmm = Figure()
ax_mlmm = Axis(fig_mlmm[1, 1], xlabel = "Mode", ylabel = "Error of the damping ratio (%)", yscale = log10, xticks = 1:4)
scatter!(ax_mlmm, 1:4, 100rms_ξ[:, 1]/ξ, marker = :rect, markersize = 12, label = "LSCF, RMS error")
scatter!(ax_mlmm, 1:4, 100rms_ξ[:, 2]/ξ, markersize = 12, label = "MLMM, RMS error")
scatter!(ax_mlmm, 1:4, 100sqrt.(mlmm.varξn)/ξ, marker = :xcross, markersize = 10, label = "MLMM, standard deviation computed from one test")
Legend(fig_mlmm[2, 1], ax_mlmm, orientation = :horizontal, nbanks = 2)

display(fig_mlmm);
```

The improvement depends on the initial method, on the noise and on the frequency range. It cannot be generalized from this example, in which the number of modes is known and the noise fulfills the assumptions of the method.

=== FRF reconstruction

```julia
#| results: hide
# Problem definition
prob_mdof = EMAProblem(H, freq)

# Poles extraction using the Least-Squares Complex Frequency-domain method
poles_lscf = poles_extraction(prob_mdof, 20, LSCF())

# Residues extraction
res_lscf = mode_residues(prob_mdof, poles_lscf)

# FRF reconstruction - without residuals
H_mdof = frf_reconstruction(res_lscf, poles_lscf, freq)

# FRF reconstruction - with residuals
lr, ur = compute_residuals(prob_mdof, res_lscf, poles_lscf)
H_mdof2 = frf_reconstruction(res_lscf, poles_lscf, freq, lr = lr, ur = ur)
```

```julia
#| echo: false
fig1 = Figure()
ax1 = Axis(fig1[1, 1], xlabel = "Frequency (Hz)", ylabel = "Admittance (dB, ref: 1 m/N)", title = "FRF Reconstruction using Mdof method")
lines!(ax1, freq, 20log10.(abs.(H[1, 2, :])), label = "Original FRF")
lines!(ax1, freq, 20log10.(abs.(H_mdof[1, 2, :])); linestyle = :dash, label = "Reconstructed FRF (no residuals)")
lines!(ax1, freq, 20log10.(abs.(H_mdof2[1, 2, :])); linestyle = :dot, label = "Reconstructed FRF (with residuals)")
xlims!(ax1, freq[1], freq[end])
axislegend(ax1; position = :rt)

display(fig1);
```
