#import "/_lib/ui.typ": *
#show: page.with(
  title: [Release Notes],
  summary: "What changed in each version of the package.",
)
#metadata((title: "Release Notes", summary: "What changed in each version of the package.",)) <website-metadata>

= 2.8.0

#strong[Breaking changes]

- The blocks no longer overlap by default in `welch`, `csd`, `spectrum` and `OMAProblem`, as in `tfestimate` and `effective_averages`. The default value of `overlap` was 0.5 for these functions, so that the spectra were not always estimated from the same blocks as the FRFs. To obtain the same results as before, e.g.~to reduce the variance with a Hann window and a continuous random excitation, give the overlap:
  ```jl
  prob = OMAProblem(y, t, fs, bs)                   # Before
  prob = OMAProblem(y, t, fs, bs, overlap = 0.5)    # Now
  ```

#strong[New features]

- Add `frf_interval`, which computes the credible intervals of the magnitude and phase of the FRFs from their variance. Unlike those of the linearized interval $|H| plus.minus 1.96 sigma_H\/sqrt(2)$, the bounds of the magnitude are always positive. The uncertainty on the variance, which is estimated from a limited number of averages, is taken into account through the keyword `dof`.
- Add `frf_samples`, which draws random samples of the FRFs from their variance or from their covariance between the inputs, to propagate their uncertainty to any quantity.
- Add `measurement_app`, an interactive application that simulates the measurement of a transfer function, from the sensors and the acquisition system to the estimation. Predefined scenarios illustrate the leakage, the aliasing, the overload, the quantization and the noise on the input.
- Add `ema_app`, an interactive application that performs an experimental modal analysis from an `EMAProblem`. The poles are selected on a stabilization diagram, automatically or by clicking on them. The reconstructed FRFs, the MAC matrix and the modal parameters, with their uncertainties if the variance of the FRFs is known, are displayed, and the modal model can be refined with `MLMM()`. The application does not block the REPL and returns an object giving access to the selected poles and to the solutions.
- Add `oma_app`, an interactive application that performs an operational modal analysis from an `OMAProblem`. The poles are selected on a stabilization diagram computed with `CovSSI`, `DataSSI`, `LSCF` or `pLSCF`, and the results are compared with those of `FSDD`, obtained from the singular values of the cross-spectral density matrix. The solutions are returned in the new structure `OMASolution`, whose mode shapes are not mass-normalized.
- `ema_app` and `oma_app` display the indicators of the identified modes (MPC, MCF, MPD, MOV, MOF, MAC and FRAC), and give access to their values in the new structure `ModalIndicators`.
- The Sdof methods `PeakPicking`, `CircleFit` and `LSFit` are available in `ema_app`. The modes are selected by clicking on the peaks of the average magnitude of the FRFs.
- `ema_app` and `oma_app` display the mode shapes, channel by channel or on the geometry of the structure (beam, plate or 3D structure), given by the keywords `nodes`, `directions` and `elts`.

#strong[Improvements]

- The apps return their window, so that `wait(screen)` keeps it open when an app is launched from a script.

#strong[Bug fixes]

- Fix the poles given by the Sdof methods, which were the plain average of those extracted from each FRF. The sensors close to a node of a mode could shift its natural frequency by several percent, in particular with `LSFit`. The average is now weighted by the squared magnitude of the FRFs at the peak, and `poles_variance` takes these weights into account.
- Translate the French words that remained in the apps.
- Fix `mpd`, which threw a `BoundsError` for mode shapes with a single component. It now returns 0.

#strong[Documentation]

- Specify that the standard deviations of the magnitude and phase deduced from the variance of an FRF are first-order approximations.
- Use `frf_interval` instead of truncated linearized intervals in the page on signal processing and in the tutorial on the uncertainty of a modal analysis.

#strong[Internals]

- Separate the computations of the apps from their display, and test them automatically. The common elements of the apps (window, control panel, menus, buttons) are shared, and the long computations are launched by a button.

= 2.7.0

#strong[New features]

- Add the MLMM method (`MLMM`), which refines the poles and the residues identified by another method, by a maximum likelihood estimation of the modal model. `solve(prob, poles, MLMM())` accepts a vector of poles or the result of `poles_selection`, and returns an `MLMMSolution`, which contains an `EMASolution`, the variances of the natural frequencies and damping ratios, and information about the convergence. The variance or the covariance of the FRFs, if given, is used to weight the FRFs. Real mode shapes (`modetype = RealModes()`) and the reciprocity between the driving points (`reciprocity = true`) can be imposed, and the modes whose mass sensitivity is positive can be rejected (`reject = true`).
- Add `residues_variance` and `modeshapes_variance`, which compute the variances of the mode residues and of the mode shapes due to the random errors of the FRFs. The errors of the poles, which are correlated with those of the residues, are taken into account. The mode shapes can be complex, scaled to unit modal mass and converted into real mode shapes.
- `poles_variance` is available for `LSCE()`.

#strong[Bug fixes]

- Fix the natural frequencies given by `LSCE()`, which were shifted, typically by less than 0.2 %, when 2.56 times the number of frequency intervals was not an integer. The sampling frequency of the impulse responses did not take into account the rounding of the number of points of the inverse Fourier transform. #strong[The poles given by `LSCE()` differ from those of the previous versions in this case.]
- Fix `half_csd`, and thus `OMAProblem`, which threw a `DimensionMismatch` for many numbers of frequency lines (from a spectral density) or block sizes, e.g.~when they were not a power of 2 (from signals), and could omit a frequency line in other cases.
- Fix `poles_variance` with `PeakPicking()`, which underestimated the variances of the damping ratios, by a factor of up to 25 for low noise levels and a coarse frequency resolution. The half-power frequencies were searched on a grid of 250 points on each side of the peak, so that the damping ratios changed by jumps with the errors of the FRFs. They are now computed exactly from the linear interpolation of the magnitude of the FRFs, as done for `CircleFit()` in the version 2.6.0. #strong[The damping ratios given by `PeakPicking()` differ slightly from those of the previous versions.]
- Fix `poles_variance` with `LSFit()`, whose variances were overestimated or underestimated, sometimes strongly, when the frequency band selected around a peak changed with the errors of the FRFs. The limits of the band were rounded to the nearest outer frequency lines, so that the poles changed by jumps. They are no longer rounded, and their variation is propagated to the first order together with the other errors. #strong[The poles given by `LSFit()`, the default Sdof method, differ slightly from those of the previous versions.]

#strong[Documentation]

- Add a tutorial on the #link("../tutorials/uncertainty.html")[uncertainty of a modal analysis], from the variance of the FRFs to those of the poles and mode shapes.

= 2.6.0

#strong[New features]

- Add `frf_covariance`, which computes the covariance between the transfer functions estimated by `tfestimate` with `H1Est(MIMO())`, i.e.~with several simultaneous inputs, from the multiple coherence, the cross-spectral matrix of the inputs and the number of averages. `frf_variance(H, coh, Gxx, navg)` gives the corresponding variances. The existing calls are unchanged.
- `EMAProblem` accepts the covariance of the FRFs between the inputs, through the new keyword `covfrf`. It is taken into account by `poles_variance`, whose results were wrong for correlated inputs. The variance `varfrf` is deduced from it.

#strong[Improvements]

- The argument `nperiods` of `steady_blocks` is optional. By default, the same block is assumed to be repeated during the whole measurement, e.g.~with `PseudoRandom` or a repeated swept sine.
- `mode_residues` takes into account the contribution of the modes outside the frequency range for an `EMAProblem`, as for an `OMAProblem`. Lower and upper residuals are estimated together with the residues, which are no longer contaminated by these modes. #strong[The residues, and the quantities computed from them (mode shapes, residuals, reconstructed FRFs), differ slightly from those of the previous versions.] The residuals required for the reconstruction must still be computed with `compute_residuals`. The results are unchanged for an `OMAProblem`.
- `mode_residues` and `compute_residuals` weight the FRFs by the inverse of their standard deviation when their variance is given by the keyword `varfrf` of `EMAProblem`.

#strong[Bug fixes]

- Fix `poles_variance` with `CircleFit()`, which underestimated the variances, by a factor of up to 20 for low noise levels and a coarse frequency resolution. The two points of the circle were searched on a grid of 500 frequencies, so that the poles changed by jumps with the errors of the FRFs, and this change was neglected. The frequencies of these points are now computed exactly from the linear interpolation of the FRFs, and their variation is taken into account. #strong[The poles given by `CircleFit()` differ slightly from those of the previous versions], and are less scattered for low noise levels.

#strong[Documentation]

- Specify the processing suited to each type of excitation (`steady_blocks`, window and overlap).
- Describe the least-squares problem solved by `mode_residues` for an `EMAProblem`.
- Correct the accuracy of the variances computed by `poles_variance` with `CircleFit()`.

#strong[Internals]

- Add automated tests for the residues and the residuals of an `EMAProblem`, based on the exact FRFs of a beam.

= 2.5.0

#strong[New features]

- Add the excitations `BurstRandom`, `PeriodicRandom` and `PseudoRandom`, used to estimate FRFs without leakage. The signal is defined by periods, whose color and frequency range can be chosen.
- `excitation` accepts a random number generator for the random signals (`ColoredNoise`, `BurstRandom`, `PeriodicRandom` and `PseudoRandom`), through the new keyword `rng`, e.g.~to obtain uncorrelated and reproducible inputs. The default signals are unchanged.
- Add `steady_blocks`, which removes the transient blocks from signals measured with a periodic random or pseudorandom excitation, before estimating the FRFs with `tfestimate`.
- Add `octave_spectrum`, which computes the mean square value of a signal in octave (`Octave()`), one-third-octave (`ThirdOctave()`) or fractional-octave bands (`FractionalOctave(b)`) from its power spectral density, its autopower spectrum or its complex amplitudes, `octave_average`, which averages a function of the frequency, e.g.~a squared FRF or an absorption coefficient, in the same bands, and `octave_bands`, which gives the frequencies of the bands according to IEC 61260-1.

#strong[Bug fixes]

- Fix `excitation` when the amplitude is an integer, e.g.~`HalfSine(1, 0., 0.5)`, which threw an `InexactError` for `Triangle`, `Hammer`, `SmoothRect`, `HalfSine`, `HaverSine`, `SweptSine` and `GaussianPulse`. The signal now always contains floating-point numbers, including for `Rectangle`, which returned integers. Their type is deduced from the amplitude and the time vector.
- Fix the standard deviation and the mean of `ColoredNoise`, as well as the SNR of `acn`, when the noise is filtered with `frange`. The filter was applied after the scaling of the noise, which reduced its standard deviation, and to the mean amplitude `F`, which was removed. #strong[The level of the filtered noises is thus higher than before.]
- `FiltDuhamel()` (default) and `ConvDuhamel()` are now of order 2 for any excitation. They were of order 1 when the force was not zero at the initial time, because the first term of the integral was counted entirely, instead of half. The results of the Sdof and modal solvers and of `srs(..., BasicSRS())` change slightly in this case.
- `modefreq` returns the rigid-body mode of the simply supported - free beams (`:SF`), and `modeshape` its mode shape, as for the free - free beams. #strong[The indices of the other modes are thus shifted by one.]
- Fix the response of overdamped systems, which contained `NaN` at large times because of the overflow of the hyperbolic functions.
- The Sdof and modal time solvers, `impulse_response` and `srs` accept integer time vectors, frequencies and initial conditions, e.g.~`t = 0:5`, which threw an `InexactError`. `SdofHarmonicTimeProblem` accepts an amplitude and a frequency of any real type, e.g.~`SdofHarmonicTimeProblem(sdof, u0, t, 1, 2)`.

#strong[Internals]

- The extension `SVUFFExt` requires `UFFFiles.jl` 2.0.
- Add automated tests, based on analytical solutions, for the Sdof solvers, the simply supported - free beams, the shock response spectrum, the plates and membranes, the colored noises and the modal density.

= 2.4.0

#strong[New features]

- `stabilization` checks the stability of the mode shapes between two consecutive orders, using the MAC. The minimum value is given by the new keyword `min_mac` (default: 0.95). The results are stored in the new fields `mode_stabms` and `modeshapes` of `StabilizationAnalysis`. `stabilization_plot` distinguishes the poles that are stable in frequency, damping and mode shape, in frequency and damping, in frequency only, and the others. `display_poles` contains one value for each of these four categories. The calls with three values are still accepted.
- Add `poles_selection`, which selects automatically the physical poles from a stabilization diagram, by clustering the stable poles according to their natural frequencies and mode shapes.
- Add `mode_matching`, which pairs the modes of two sets, e.g.~identified from two tests or computed from a model, according to their MAC and natural frequencies.
- Add the extension `SVUFFExt`, loaded with `UFFFiles.jl`, to exchange measured data with the acquisition systems and modal analysis software:
  - `frf_from_uff` reads the FRFs and the coherence functions, with their units, response quantity and degrees of freedom. The result can be directly given to `EMAProblem`.
  - `signals_from_uff` reads the time signals.
  - `frf_to_uff` writes FRFs.
- Add `acquire`, which simulates a measurement chain from its sensors (`Sensor`) and its acquisition system (`AcquisitionSystem`): calibration errors, bandwidth, noise, anti-aliasing filter, delays and clock errors of the channels, jitter, saturation and quantization.

#strong[Improvements]

- `LSCF()` and `pLSCF()` are about 10 to 20 times faster, for a single order as well as for a stabilization diagram. The Toeplitz structure of the normal equations is exploited, and they are computed only once for all the model orders. The poles are unchanged, up to round-off errors. An `ArgumentError` is thrown if the model order is too large for the number of frequency lines.

#strong[Documentation]

- Document the automatic selection of the poles, the matching of the modes, the use of UFF files and the simulation of a measurement chain.

= 2.3.0

#strong[New features]

- Add `poles_variance`, which computes the variances of the natural frequencies and damping ratios identified with the Sdof methods (`PeakPicking()`, `CircleFit()`, `LSFit()`), `LSCF()` and `pLSCF()`, from the variance of the FRFs. The latter is given by the new keyword `varfrf` of `EMAProblem`.
- `effective_averages` accepts different windows for the input and output signals, as `tfestimate`. The existing calls are unchanged.

#strong[Bug fixes]

- Fix `poles_extraction` with `CircleFit()` for the FRFs whose residue is negative, i.e.~when the input and output points vibrate in opposite phase. The poles were equal to `NaN`, so that these FRFs were silently discarded from the average, or no pole was found if all of them were concerned. #strong[The poles identified from several FRFs can thus slightly differ from those of the previous versions.] They are unchanged if all the residues are positive.
- Fix `frf_reconstruction` and `half_csd_reconstruction`, which returned `NaN` at 0 Hz, even without residuals. With a non-zero lower residual, the result is now infinite at 0 Hz, except for the accelerance, which is finite.

#strong[Documentation]

- Specify when different windows can be applied to the input and output signals in `tfestimate`, and how to remove the damping added by an exponential window.

= 2.2.0

#strong[New features]

- Add `frf_variance`, which computes the variance of the transfer functions estimated by `tfestimate` with the `SISO()` estimators, from the coherence and the number of averages.
- Add `effective_averages`, which computes the effective number of averages when the blocks overlap.

#strong[Bug fixes]

- Fix `c2d` with `ZOH()` (default method) and `FOH()` for structures with rigid-body modes (e.g.~free-free structures), and consequently `solve(::StateSpaceTimeProblem)` with these methods. The input matrices were computed by inverting the system matrix, which is singular in this case: depending on round-off errors, a `SingularException` was thrown or #strong[wrong results were silently returned]. The matrices are now computed from the exponential of an augmented matrix @vanloan1978. For the other structures, the results are unchanged, up to round-off errors.
- Fix the contamination of the residues of the weak modes by the dominant ones in `mode_residues` for an `OMAProblem`. The least-squares problem is now weighted by the inverse of the norm of the half-spectrum matrix at each frequency, and the lower and upper residuals are estimated together with the residues. #strong[The residues, and the quantities computed from them, differ from those of the previous versions.] The residues computed from an `EMAProblem` are unchanged.
- Fix the mode shapes returned by `modeshape_extraction` with `OMAModes()`. The mode shape is now always the first left singular vector of the residue matrix. The previous selection, based on the spatial distribution of the first mode and on the MAC between the modes, compensated for the contamination of the residues, but could select a vector dominated by noise or by another mode, in particular with few sensors.
- Fix the support of sparse matrices, which was announced in the documentation, but threw errors in `eigenmode`, `ss_model`, `impulse_response` (Mdof) and in the solvers of `DirectTimeProblem`, `DirectFreqProblem`, `StateSpaceTimeProblem` and of the modal time problems. The excitation and selection matrices can also be sparse. The solutions are always returned as dense arrays. `eigenmode` and the state-space models convert the sparse matrices into dense ones. Results are unchanged for dense matrices.
- Fix `DirectTimeProblem(K, M, C, u0, t)`, which threw an error when `K` was not a `Matrix`.
- Fix `comac` and `ecomac` for complex mode shapes. The experimental mode shapes were scaled by the conjugate of the modal scale factor, so that two sets of mode shapes identical up to a complex factor were reported as different. These functions and `msf` also threw an error when only the reference mode shapes were complex. Results are unchanged for real mode shapes.
- `EMAProblem` and `OMAProblem` no longer modify the vector given as `frange` when its lower bound is zero.
- Fix the docstring of `impulse_response` (Mdof): with `ismodal = true`, the natural angular frequencies must be given, not their squares.

#strong[Documentation]

- Document the computation of the discrete-time matrices for the ZOH and FOH methods.
- Document the estimation of the residues in OMA.
- Fix the expressions of the COMAC (missing sum over the modes) and of the modal scale factor (the mode shapes were interchanged), and specify the scaling used by the ECOMAC.

#strong[Internals]

- Add `SparseArrays` (standard library) to the dependencies.
- Add tests for sparse matrices, `c2d`, `impulse_response` (Mdof), `mode_residues` and the extraction of the OMA mode shapes.
- Add tests of the EMA and OMA methods and of the modal indicators against analytical solutions.
- Run the tests with GitHub Actions, on Julia 1.10 and on the latest stable version.

= 2.1.0

#strong[Breaking changes]

- The cross-spectra and correlation functions now follow the convention of Allemang (University of Cincinnati) throughout the package: the second signal is conjugated, i.e.~$G_(x y) = E\[X Y^(*)\]$, and the FRF estimators are written $H_1 = G_(y x)\/G_(x x)$ and $H_2 = G_(y y)\/G_(x y)$. The FRFs returned by `tfestimate` with `H1Est()`, `H2Est()` and `H3Est()` are unchanged.
  - `csd(x, y)` with matrices `x` (nx × nt) and `y` (ny × nt) now returns an array of size (nx, ny, nf), with `pxy[i, j, :] = csd(x[i, :], y[j, :])`. It was previously of size (ny, nx, nf). In particular, `csd(y, y)` is now the Hermitian matrix $E\[bm(Y) bm(Y)^H\]$, consistent with `csd_from_tf` ($bm(H) bm(G)_(x x) bm(H)^H$). It was previously its complex conjugate. The result of `csd` for vectors is unchanged.
  - `xcorr(y, yref, N)` now returns $R_(i j)(tau) = E\[y_i (t + tau)y_(upright(r e f),j)(t)\]$, whose Fourier transform is the cross-spectrum $E\[Y Y_(upright(r e f))^(*)\]$, as assumed by the covariance-driven SSI. It was previously $E\[y_i (t)y_(upright(r e f),j)(t + tau)\]$.
  - `OMAProblem` built from time signals now stores a full spectrum `fullspec` and a half spectrum `halfspec` consistent with those built from FRFs (`csd_from_tf`). The identified natural frequencies are unchanged, while the mode shapes identified by the EMA-based methods (e.g.~`LSCF()`) and by `CovSSI()` are slightly improved.
- `HvEst()` now computes the Hv estimator as defined in the literature, i.e.~the total least-squares solution obtained from the eigenvalue problem associated with the matrix $\[G_(x x),G_(x y)\;G_(y x),G_(y y)\]$, using its closed form for a single input. It previously computed the geometric mean of $H_1$ and $H_2$, which is now available as `HsEst()`.

#strong[New features]

- Add the `HsEst(s)` estimator (scaled total least-squares) to `tfestimate`, where $s^2$ is the ratio between the noise power spectral densities on the input and on the output. It tends to $H_1$ when $s arrow.r 0$, is equal to $H_v$ for $s = 1$ and tends to $H_2$ when $s arrow.r oo$. By default, `HsEst()` normalizes the input and the output to the same power, so that the estimate does not depend on the units of the signals.
- Add the MIMO estimation of the transfer functions to `tfestimate`. The type of estimation is an argument of the estimators, e.g.~`H1Est(MIMO())` or `HsEst(0.5, MIMO())`. With `MIMO()`, the transfer function matrix is estimated from the cross-spectral matrices of all the inputs and outputs, which removes the bias due to the correlation between simultaneous inputs, and the multiple coherence is returned (size (no, nf)). The default type is `SISO()`, which processes each input/output pair independently, as before.
- Add a method to `tfestimate` for inputs applied in separate tests, such as roving hammer tests. The output signals are given as an array of size (no, ni, nt), and the transfer functions and the ordinary coherence are of size (no, ni, nf).

#strong[Documentation]

- Document the convention used for the spectra and correct the expressions of the $H_2$ estimator and of the coherence.

= 2.0.1

- Fix the overestimation of the noise variance by `varest(x, BayesianEst())` (default method) for signals of small amplitude, such as displacements in meters. The scale of the inverse-gamma priors `InvGammaPrior()` was an absolute value (1e-10), not negligible compared to the variances to be estimated. It is now relative to the mean power of the signal, so that the results no longer depend on its unit. `denoising` with `BayesDenoising()` and `KalmanDenoising()`, which rely on the same priors, are also fixed. The other methods are not affected.

#strong[Documentation]

- Document the assumptions of `varest` (smoothness and sampling of the signal).
- Fix the call to the D'Errico method in the summary of the denoising tutorial.

#strong[Internals]

- Add tests for the noise variance estimation and the denoising of signals of small amplitude.

= 2.0.0

#strong[Breaking changes]

The algorithm used by a function is now selected by passing a `struct` (multiple dispatch) instead of a symbol.

- `srs`: the algorithm is now a positional argument of type `SRSalg`, given after the damping ratio `ξ` (which can be omitted). An invalid `type_srs` now throws an `ArgumentError`.

  #figure(
    table(
      columns: (50%, 50%),
      align: (auto,auto,),
      table.header([Before (1.x)], [After (2.0)],),
      table.hline(),
      [`srs(base_acc, f, t; alg = :Basic)`], [`srs(base_acc, f, t, BasicSRS())`],
      [`srs(base_acc, f, t; alg = :RecursiveInt)`], [`srs(base_acc, f, t, RecursiveIntSRS())`],
      [`srs(base_acc, f, t; alg = :RecursiveFilt)`], [`srs(base_acc, f, t, RecursiveFiltSRS())`],
      [`srs(base_acc, f, t, ξ; alg = :Smallwood)`], [`srs(base_acc, f, t, ξ, SmallwoodSRS())`],
    )
    , kind: table
    )

- `tfestimate`: the estimator is now a positional argument of type `FRFEstimator`, given after the windows. The `type` keyword is removed. The windows can be omitted (`hanning` by default), and a single window applies to both the input and the output. Previously, an invalid `type` silently returned an uninitialized transfer function; it now throws a `MethodError`.

  #figure(
    table(
      columns: (50%, 50%),
      align: (auto,auto,),
      table.header([Before (1.x)], [After (2.0)],),
      table.hline(),
      [`tfestimate(x, y, bs; type = :h1)`], [`tfestimate(x, y, bs)` or `tfestimate(x, y, bs, H1Est())`],
      [`tfestimate(x, y, bs, win; type = :h2)`], [`tfestimate(x, y, bs, win, H2Est())`],
      [`tfestimate(x, y, bs, win_in, win_out; type = :h3)`], [`tfestimate(x, y, bs, win_in, win_out, H3Est())`],
      [`tfestimate(x, y, bs; type = :hv)`], [`tfestimate(x, y, bs, HvEst())`],
    )
    , kind: table
    )

- `solve(::SdofForcedTimeProblem)` and `solve(::ForcedModalTimeProblem)`: the method used to compute the Duhamel's integral is now a positional argument of type `DuhamelMethod`, consistently with the direct time solvers (`solve(prob, alg)`). The `method` keyword is removed.

  #figure(
    table(
      columns: (50%, 50%),
      align: (auto,auto,),
      table.header([Before (1.x)], [After (2.0)],),
      table.hline(),
      [`solve(prob; method = :filt)`], [`solve(prob)` or `solve(prob, FiltDuhamel())`],
      [`solve(prob; method = :interp)`], [`solve(prob, InterpDuhamel())`],
      [`solve(prob; method = :conv)`], [`solve(prob, ConvDuhamel())`],
    )
    , kind: table
    )

- `c2d` and `solve(::StateSpaceTimeProblem)`: the discretization method is now a struct of type `Discretization` (`ZOH()`, `FOH()`, `BLH()`). `c2d` also accepts `RK4()`. For `solve`, the fourth order Runge-Kutta scheme is only available through `solve(prob, RK4())`, which integrates the continuous-time state equation; the former `solve(prob, :rk4)` gave the same results up to round-off errors. The `Bdp` matrix of a `DiscreteStateSpace` is now zero, instead of uninitialized, when it is not used (`ZOH()`, `BLH()`).

  #figure(
    table(
      columns: 2,
      align: (auto,auto,),
      table.header([Before (1.x)], [After (2.0)],),
      table.hline(),
      [`c2d(css, h, :zoh)`], [`c2d(css, h)` or `c2d(css, h, ZOH())`],
      [`c2d(css, h, :foh)`], [`c2d(css, h, FOH())`],
      [`c2d(css, h, :blh)`], [`c2d(css, h, BLH())`],
      [`c2d(css, h, :rk4)`], [`c2d(css, h, RK4())`],
      [`solve(prob, :zoh)`], [`solve(prob)` or `solve(prob, ZOH())`],
      [`solve(prob, :foh)`], [`solve(prob, FOH())`],
      [`solve(prob, :blh)`], [`solve(prob, BLH())`],
      [`solve(prob, :rk4)`], [`solve(prob, RK4())`],
    )
    , kind: table
    )

- The argument used to select an algorithm is now named `alg` everywhere, and is always a positional argument. `varest`, `modal_density` and `poles_extraction(::OMAProblem, ...)` used `method`. Since this argument is positional, the calls are unchanged.

- Response quantity: the symbols `:dis`, `:vel` and `:acc`, passed under three different names (`type`, `type_resp`, `type_frf`), are replaced by the structs `Displacement()`, `Velocity()` and `Acceleration()` (subtypes of `ResponseQuantity`), passed through the `quantity` keyword. It is a keyword of `solve` for all the frequency-domain problems: the `type_resp` keyword and field of `SdofFRFProblem` and `SdofFrequencyProblem` are removed. For `EMAProblem`, which describes measured data, the `type_frf` keyword and field are renamed `quantity`. The default is still `Displacement()`. The old keywords now throw a `MethodError`, instead of being silently ignored when the symbol was invalid.

  #figure(
    table(
      columns: (50%, 50%),
      align: (auto,auto,),
      table.header([Before (1.x)], [After (2.0)],),
      table.hline(),
      [`solve(prob; type = :vel)`], [`solve(prob; quantity = Velocity())`],
      [`solve(SdofFRFProblem(sdof, f; type_resp = :acc))`], [`solve(SdofFRFProblem(sdof, f); quantity = Acceleration())`],
      [`solve(SdofFrequencyProblem(sdof, f, F; type_resp = :acc))`], [`solve(SdofFrequencyProblem(sdof, f, F); quantity = Acceleration())`],
      [`EMAProblem(H, f; type_frf = :acc)`], [`EMAProblem(H, f; quantity = Acceleration())`],
      [`prob.type_frf`], [`prob.quantity`],
      [`frf_reconstruction(res, poles, f; type = :acc)`], [`frf_reconstruction(res, poles, f; quantity = Acceleration())`],
      [`cmif(H; type = :vel)`], [`cmif(H; quantity = Velocity())`],
      [`convert_csd(Gyy, f; type = :acc)`], [`convert_csd(Gyy, f; quantity = Acceleration())`],
    )
    , kind: table
    )

- Excitation of a Sdof system: the symbols `:force` and `:base` of `type_exc` are replaced by the structs `ExternalForce()` and `BaseMotion()` (subtypes of `ExcitationType`) in `SdofHarmonicTimeProblem`, `SdofForcedTimeProblem`, `SdofFRFProblem` and `SdofFrequencyProblem`. The default is still `ExternalForce()`. Previously, any symbol other than `:force` was silently treated as a base motion; a symbol now throws an error. Results are unchanged, up to round-off errors (relative differences below 1e-15).

  #figure(
    table(
      columns: (50%, 50%),
      align: (auto,auto,),
      table.header([Before (1.x)], [After (2.0)],),
      table.hline(),
      [`SdofHarmonicTimeProblem(sdof, u0, t, F, f, :base)`], [`SdofHarmonicTimeProblem(sdof, u0, t, F, f, BaseMotion())`],
      [`SdofForcedTimeProblem(sdof, u0, t, F, :base)`], [`SdofForcedTimeProblem(sdof, u0, t, F, BaseMotion())`],
      [`SdofFRFProblem(sdof, f; type_exc = :base)`], [`SdofFRFProblem(sdof, f; type_exc = BaseMotion())`],
      [`SdofFrequencyProblem(sdof, f, F; type_exc = :base)`], [`SdofFrequencyProblem(sdof, f, F; type_exc = BaseMotion())`],
    )
    , kind: table
    )

- Other options selecting a variant of a computation are now structs. Results are unchanged.

  - `modeshape_extraction`: the `modetype` keyword takes `ComplexModes()` (default), `RealModes()` or `OMAModes()` (subtypes of `ModeType`). Previously, any symbol other than `:emac` and `:emar` silently gave the OMA mode shapes.
  - `BayesianEst` and `BayesDenoising`: the prior is `InvGammaPrior()` (default) or `UniformPrior()` (subtypes of `BayesPrior`). Previously, an invalid prior threw an `UndefVarError` during the optimization.
  - `gradient` and `curvature`: the `method` keyword takes the constructor of an interpolation of DataInterpolations.jl, `CubicSpline` (default) or `LinearInterpolation`, and more generally any interpolation of this package (e.g.~`AkimaInterpolation`). Since these constructors are not exported by StructuralVibration.jl, a method other than the default one must be loaded from DataInterpolations.jl (e.g.~`using DataInterpolations: LinearInterpolation`).
  - `ods` and `modes_extraction(::OMAProblem, ::FSDD)`: the `avg_alg` keyword takes `SVWeightedAvg()` (default) or `LinearAvg()` (subtypes of `AveragingMethod`). Previously, any symbol other than `:sv` silently gave the linear average.

  #figure(
    table(
      columns: (50%, 50%),
      align: (auto,auto,),
      table.header([Before (1.x)], [After (2.0)],),
      table.hline(),
      [`modeshape_extraction(res, poles, alg; modetype = :emac)`], [`modeshape_extraction(res, poles, alg)` or `modeshape_extraction(res, poles, alg; modetype = ComplexModes())`],
      [`modeshape_extraction(res, poles, alg; modetype = :emar)`], [`modeshape_extraction(res, poles, alg; modetype = RealModes())`],
      [`modeshape_extraction(res, poles, alg; modetype = :oma)`], [`modeshape_extraction(res, poles, alg; modetype = OMAModes())`],
      [`BayesianEst(:uniform)`, `BayesDenoising(:uniform)`], [`BayesianEst(UniformPrior())`, `BayesDenoising(UniformPrior())`],
      [`BayesianEst(:invgamma)`, `BayesDenoising(:invgamma)`], [`BayesianEst()`, `BayesDenoising()` (or with `InvGammaPrior()`)],
      [`gradient(f, t; method = :linear)`], [`gradient(f, t; method = LinearInterpolation)`],
      [`gradient(f, t; method = :cubic)`], [`gradient(f, t)` or `gradient(f, t; method = CubicSpline)`],
      [`ods(Gyy, f, pks, min_mac; avg_alg = :lin)`], [`ods(Gyy, f, pks, min_mac; avg_alg = LinearAvg())`],
      [`modes_extraction(prob, FSDD(); avg_alg = :lin)`], [`modes_extraction(prob, FSDD(); avg_alg = LinearAvg())`],
    )
    , kind: table
    )

- `ColoredNoise`: the default color is now `:pink`, as for `acn` (it was `:white`). Moreover, the zero-frequency component of pink and brown noises is now kept, as in `acn`, instead of being removed. For the same color, both functions now apply the same spectral weighting. To recover the former default behavior, use `ColoredNoise(F, tstart, duration, σ, color = :white)`.

- `StateSpaceTimeProblem`: the field `css` is renamed `model`, since a problem can now also be built from the system matrices or from modal information (see New features). The constructor `StateSpaceTimeProblem(css, F, u0, t)` is unchanged.

#strong[New features]

- State-space discretization based on the schemes of the Newmark family (Aucejo et al. @aucejo2019), valid for all the schemes of the Newmark family (`GeneralizedAlpha()`, `HHT()`, `WBZ()`, `Newmark()`, `MidPoint()`, `FoxGoodwin()`, `LinearAcceleration()`), including explicit ones. The discrete-time model is directly obtained from the second-order model, without building a continuous-time state-space model first:
  - `ss_model(K, M, C, h, alg)` and `ss_modal_model(ωn, ξn, ϕn, h, alg)` return a `DiscreteStateSpace` whose state vector is z = \[x; ẋ; ẍ\] (z = \[q; q̇; q̈\] in modal coordinates) and whose state equation is z\[k+1\] = Ad#emph[z\[k\] + Bd]u\[k\] + Bdp\*u\[k+1\].
  - `StateSpaceTimeProblem(K, M, C, F, (x0, v0), t)` and `StateSpaceTimeProblem(ωn, ξn, ϕn, F, (q0, q̇0), t)` define a time problem that can be solved with `solve(prob, alg)`, where `alg` is a Newmark-family scheme. The results are those of `solve(DirectTimeProblem(K, M, C, F, (x0, v0), t), alg)`, up to round-off errors. These problems can also be solved with `ZOH()`, `FOH()`, `BLH()` and `RK4()`. For the modal model, the solution is expressed in modal coordinates.

#strong[Improvements]

- Type checks (`isa`) on algorithms, problems and models are replaced by multiple dispatch: `varest`, `denoising`, the Mdof modal extraction functions (`poles_extraction`, `stabilization` and `mode_residues` now get the FRF or the half-spectrum of an `EMAProblem` or an `OMAProblem` through a common accessor) and `OneDMesh`. Results are unchanged.
- Boundary conditions are still given as symbols (`:CC`, `:SS`…), but are now handled by multiple dispatch instead of `if/elseif` chains in `modefreq`, `modeshape`, `OneDMesh` and `MdofMesh`. Results are unchanged. Boundary conditions that are not available for a model now consistently throw an `ArgumentError` naming the boundary conditions and the model (previously an `ErrorException`, an `ArgumentError` or an `UndefVarError` for `MdofMesh`, depending on the function).
- The spectral weighting of the colored noises, previously duplicated in `acn` (twice) and `excitation(::ColoredNoise, t)`, and the window correction of `welch` and `csd` are now computed by common functions. Results are unchanged.

#strong[Bug fixes]

- An invalid noise color now throws an `ArgumentError` in `acn` and `excitation(::ColoredNoise, t)`. Previously, `acn` silently added a white noise and `ColoredNoise` returned `NaN` values.
- An invalid `scaling` now throws an `ArgumentError` in `welch` and `csd`. Previously, the spectral density was silently returned without normalization.
- Fix the docstrings of `SweptSine` (the sweep type is the field `type_swept`) and `ColoredNoise` (constructor signature).
- The Polyreference Least-Squares Complex Frequency method is consistently named `pLSCF` in the docstrings and in the documentation, as the corresponding struct.
- Fix `modeshape(::Beam, kn, x, :FF)` when `x` is a scalar (an `ArgumentError` was thrown when computing the rigid-body rotation mode).
- Fix the docstrings of `modefreq` and `modeshape`, which listed `:SC` instead of `:CS` (Clamped - Simply Supported) for beams.
- `solve(::StateSpaceTimeProblem, RK4())`: the acceleration at the initial time step is now computed. It was previously left uninitialized.

= 1.12.1

#strong[Improvements]

- The frequency `freq` of the frequency-domain problems (`DirectFRFProblem`, `ModalFRFProblem`, `DirectFreqProblem`, `ModalFreqProblem`, `StateSpaceFRFProblem`, `StateSpaceModalFRFProblem`, `StateSpaceFreqProblem`, `StateSpaceModalFreqProblem`, `SdofFRFProblem` and `SdofFrequencyProblem`) can now be a scalar, so that a single frequency `f0` no longer has to be written `f0:f0`. Any vector of frequencies (e.g.~non-uniformly spaced) is also accepted, and not only ranges.
- For a single frequency, the excitation can be given as a vector (`F` for `DirectFreqProblem`, `StateSpaceFreqProblem` and `StateSpaceModalFreqProblem`, `Ln` for `ModalFreqProblem`) or as a scalar (`F` for `SdofFrequencyProblem`), instead of a one-column matrix.
- The size of the solutions is unchanged: for a single frequency, an FRF has size `no × ne × 1` and a response spectrum `no × 1`.
- `solve(::SdofFrequencyProblem)` now allocates its output with a concrete element type instead of `Complex{Real}`.

= 1.12.0

#strong[New features]

- Add `to_dB` function to convert a signal to decibels, distinguishing amplitude (root-power) quantities (`type = :amplitude`, 20 log₁₀) from power/energy quantities (`type = :power`, 10 log₁₀).
- Add `ref_dB` function returning the usual reference values (`:mobility`, `:accelerance`, `:displacement`, `:velocity`, `:acceleration`, `:pressure`) for amplitude or power quantities.
- Add `peak_value`, `peak2peak` and `rms_value` functions to compute the peak, peak-to-peak and RMS values of a signal.
- Add `unwrap_phase` function to compute the unwrapped phase of a signal. The unwrapping is always performed in radians before an optional conversion to degrees (`deg = true`), and independently for each channel of a multichannel signal.

#strong[Bug fixes]

- Fix the phase unwrapping in `bode_plot` when `isdeg = true`. The phase was converted to degrees before being unwrapped with a 2π range, leading to a wrong phase.
- Fix the cross-spectrum convention in `tfestimate`. The cross-spectrum was computed as $X Y^(*)$ instead of $X^(*) Y$, so that the estimated transfer functions (`:h1`, `:h2`, `:h3`, `:hv`) were the complex conjugates of the true ones (wrong sign of the phase). As a consequence, the modal parameters could not be identified from FRFs estimated with `tfestimate`. #strong[Breaking for code that compensated for this behaviour] (e.g.~with `conj`).
- Remove the window energy correction in `tfestimate`. Transfer functions and coherence are ratios of spectral densities, for which the correction cancels out when the same window is used for the input and the output. With different windows (e.g.~`force` and `exponential` windows for impact testing), the correction biased the estimated FRFs by a factor `rms(window_input)/rms(window_output)` (about -8 dB in a typical impact test).
- Fix `agwn` and `mixed_noise` for arrays with more than two dimensions (e.g.~FRF arrays of size `no × ni × nf`). The noise standard deviation was broadcast along the wrong dimension, which changed the size of the output when `ni > 1`.
- Fix `excitation(::Hammer, t)` when `tstart` does not coincide with a time sample. The signal started at the closest sample, which could lie before `tstart` and led to a `DomainError`. The signal now starts at the first sample greater than or equal to `tstart`, and is zero if `tstart` is beyond the time vector.
- Fix `varest` when `batch_size > 0`, which threw a `MethodError`. Incomplete batches are now correctly discarded for multichannel signals.
- Fix wrong analytical results:
  - `impulse_response` (Mdof) kept only the last mode instead of summing all modes.
  - `modefreq` for clamped-free bars, rods and strings returned twice the natural frequencies.
  - `modefreq(::Beam, fmax, :CF)` used a wrong second root and skipped the fifth mode. Tabulated roots are more accurate and are now filtered by `fmax` for all beam boundary conditions.
  - `modeshape` was not mass-normalized for free-free bars (modes ≥ 2), clamped-free beams (first modes) and free-free beams (elastic and rotation modes).
  - `modefreq(::Membrane, fmax)` used the plate dispersion relation.
  - `srs(...; alg = :RecursiveInt)` was 1--4 % off. It now uses the exact Nigam-Jennings recursion.
  - `convert_csd(...; type = :vel)` returned spectra with the wrong sign.
  - `comac` could exceed 1 and `mpd` was non-zero for real modes with components of opposite signs.
  - `ods` weighted the candidates on the left of the peak by `msf²` instead of `msf`.
  - EFDD fallback of `FSDD`: wrong time step (overestimated damping) and bell spectra accumulated across peaks.
  - Poles identified with `LSCE`, `LSCF` and `pLSCF` on a frequency range not starting at 0 Hz are now shifted back exactly.
- Fix errors on valid inputs:
  - Sdof solvers with `ω0 = 0` and `solve(::SdofForcedTimeProblem; method = :interp)`.
  - `DirectFRFProblem` with an excitation selection matrix `Se` of fewer rows than DOFs, or when only `So` is given (same for `StateSpaceFRFProblem` and `StateSpaceModalFRFProblem`).
  - `tfestimate`, `welch`, `csd` and `spectrum` with an odd block size.
  - `detrend` with breakpoints, `planck` with an odd length, `acn` with a complex matrix, and `excitation(::GaussianPulse, t)` with a negative amplitude.
  - `SineWave`, `Hammer`, `Sdof` and `OneDMesh` now accept arguments of different numeric types (e.g.~integers).
- Other fixes:
  - `solve(::SdofForcedTimeProblem)` with `type_exc = :base` no longer overwrites the input vector.
  - `excitation(::ColoredNoise, t)` and `acn` no longer skip the time windowing when `frange` starts at 0 Hz.
  - `varest(x, DerricoEst())` returns a single value for a vector.
  - `msf` threw an `UndefVarError` instead of a `DimensionMismatch`.
  - The ESD scaling of `welch` and `csd` uses the block duration `bs/fs`. `xcorr` uses an unbiased normalization.
  - `KalmanDenoising`: the search range of the process noise variance is now derived from the data, and the RTS covariance update is corrected.
  - Regularization-based denoising uses `idct` instead of a dense `n × n` matrix (memory now `O(n)`).

#strong[Documentation]

- Fix the `mcf` docstring: 0 for real modes, 1 for complex modes.
- Add a #emph[Tutorials] section, organized by user profile:
  - #emph[Getting started]
  - #emph[From model to virtual measurement]: simulation of an impact hammer test, FRF estimation, averaging and impact testing windows
  - #emph[Experimental modal analysis]: stabilization diagram, mode shape extraction, MAC and FRF synthesis
  - #emph[Operational modal analysis]: identification from ambient vibrations with Covariance-driven SSI
  - #emph[Choosing a time integration scheme]: stability, accuracy and numerical dissipation
  - #emph[Noise estimation and denoising]
  - #emph[Visualizing and animating deflection shapes]
  - #emph[Using your own models and data]
- Add a "New to the package?" entry point on the home page.

= 1.11.0

#strong[New features]

- Add five new applications in `SVAppsExt.jl` extension for educational purposes:
  - Free Response of a 1-DOF System
  - Forced Response of a 1-DOF System
  - Free Response of a 2-DOF System
  - Forced Response of a 2-DOF System
  - Newmark Method for a 2-DOF System

= 1.10.3

- Fix the coefficient of the stiffness-velocity term in the Newmark family solvers, which reduced `Newmark`, `HHT`, `WBZ`, `FoxGoodwin`, `LinearAcceleration` and `GeneralizedAlpha` with `ρ < 1` to first-order accuracy. The default `GeneralizedAlpha()` and `MidPoint` are not affected.
- Fix the inverted validation of `αf` and `αm` in `HHT`, `WBZ` and `GeneralizedAlpha`, which rejected valid values and accepted invalid ones.
- Out-of-range values of `ρ` in `HHT`, `WBZ` and `GeneralizedAlpha` now throw an `ArgumentError`, as does providing only one of `αf` and `αm` in `GeneralizedAlpha`.

#strong[Internals]

- Add a second-order convergence test for the Newmark family solvers.

= 1.10.2

#strong[Internals]

- Add Fast colormap from Paraview as the default colormap for mesh visualization and animation in `SVAnimExt.jl` extension. The `colormap` argument of `viz_mesh` and `animate_mesh` functions now defaults to `fast_cmap()` instead of `:jet1`.

= 1.10.1

- Fix minor bugs in `animate_mesh` function in `SVAnimExt.jl` extension.

= 1.10.0

#strong[New features]

- Add mesh manipulation functions in `SVMeshExt.jl` extension:
  - `detrend_mesh` to detrend a mesh by removing the rigid body motion
  - `renumber_element_connectivity` to renumber the elements of a mesh
  - `construct_mesh` to construct a `Mesh` object from the nodes and elements of a mesh
  - `deformed_grid` to compute the deformed grid of a mesh from the nodal displacements
- Add `animate_mesh` function in `SVAnimExt.jl` extension to create an animation of the deformed mesh over time from the nodal displacements and values to be plotted on the mesh (e.g., modal shapes, ODS, etc.).

#strong[Internals]

- Simplify the implementation of `ods` function.

= 1.9.1

- Fix type instability issues in `gradient` function.
- Improve `compute_poles` functions for `SdofEMA`.

= 1.9.0

#strong[New features]

- Add `modal_density` function to compute the modal density of a structure from the knowledge of its resonance frequencies.
- Add `modal_density` function for 1D structures (bars, rods, strings and beams) and 2D structures (plates and membranes) based on the analytical expression of the modal density for these structures.

#strong[Internals]

- Replace `Interpolations.jl` with `DataInterpolations.jl` for interpolation.

= 1.8.0

#strong[New features]

- Add `wave_parameters` function to compute the wave parameters (wavenumber, wavelength and wave speed) for continuous models.

= 1.7.0

#strong[Breaking changes]

- Remove `AutoEMASdofProblem` and `AutoEMAMdofProblem` structures
- Refactor `solve` function for automatic modal extraction to take an `EMAProblem` and a `SdofEMA` or `MdofEMA` method as arguments instead of separate `AutoEMAProblem` structures.

These changes have been made to solve type instability issues in the `solve` function for automatic modal extraction.

#strong[Internals]

- Fix various type instability issues.

= 1.6.1

- Remove `DispatchDoctor` from dependencies

= 1.6.0

#strong[Breaking changes]

- Simplify `poles_extraction` method by removing `scaling` argument used for peak detection. The FRF magnitude is now always converted to dB scale for peak detection.

#strong[Internals]

- Remove `peak_proms!` and `peak_widths!` from `StructuralVibration.jl`.
- Fix type instability issues in `varest` and `poles_extraction` functions.

= 1.5.0

#strong[Breaking changes]

- Refactor `poles_extraction` function to add `scaling::Function` argument for peak picking methods to specify the scaling of the FRF magnitude used for peak detection

= v1.4.1

#strong[Documentation]

- Update documentation for FSDD method in OMA modal extraction.

- Update FSDD method to take into account the fact that the number of outputs is different from the number of references.

= v1.4.0

#strong[Documentation]

- Add examples of time solvers with `DifferentialEquations.jl` integration.w

#strong[New features]

- Add `FSDD` method to `mode_extraction` function for modal parameter extraction using the Frequency-spatial Domain Decomposition (FSDD) method.

#strong[Breaking changes]

- Refactor `FreeModalTimeProblem`, `HarmonicModalTimeProblem` and `ForcedModalTimeProblem` constructors to simplify handling of modal data.

#strong[Bug fixes]

- Fix bugs in `eigenmode` function.
- Fix bugs in `solve` function for `DirectTimeProblem`.

= v1.3.0

#strong[New features]

- Add `pks_indices` argument to `AutoEMASdofProblem` and `poles_extraction` function to specify the indices of peaks to consider during pole extraction using Sdof methods.

- `peaksplot` is renamed to `peaks_plot` to avoid name conflict with the `peaksplot` function from `Peaks.jl`.

- Add `ods` to compute Operational Deflection Shapes (ODS) using either the response spectrum or the cross-spectral density matrix.

#strong[Breaking changes]

- Rename `c2r_modeshape` function to `real_normalization` for clarity.

- Sdof EMA methods now take a `pks_indices` argument to specify the indices of peaks to consider during pole extraction and bypass automatic peak detection.

= v1.2.0

#strong[Minor changes]

- Fix bugs in `eigenmode` function for state-space models.

- Fix bugs in `comac` function.

#strong[Breaking changes]

- Change `PLSCF` algorithm name to `pLSCF` in `poles_extraction` function.

- Remove `ismat` argument from `solve` function of `DirectFRFProblem`, `ModalFRFProblem`, `StateSpaceFRFProblem` and `StateSpaceModalFRFProblem`. The output FRF is now always returned as a 3D array with dimensions (no. outputs, no. inputs, no. frequencies).

- Remove `ismat` argument from `impulse_response` function for modal time solvers. The output is now always returned as a 3D array with dimensions (no. dofs, no. dofs, no. frequencies).

- Add `progress` argument to `stabilization` function to control the display of the progress bar during stabilization analysis.

- Add `width`, `min_prom` and `max_prom` arguments to `poles_extraction` function and `AutoEMASdofProblem` to specify the half-width of the peaks and the minimum and maximum peak prominence for pole extraction methods.

- Add `peaksplot` to visualization functions to inspect peak detection in pole extraction methods.

= v1.1.4

- Add `linkxaxes!` function in `stabilization_plot` to link x-axes of poles and indicator plots when zooming.

= v1.1.3

- Solve some type instability issues in Modal extraction functions.

= v1.1.2

- Add ToeplitzMatrices packages to compute the Hankel matrix in LSCE.

= v1.1.1

- Minor bug fix in `msf` function.

= v1.1.0

#strong[Breaking changes]

- Window functions
  - Add `flattri` function to generate a flat-triangular window
- Modal extraction
  - Structure simplification. `EMASdofProblem` and `EMAMdofProblem` structures are now `EMAProblem`
  - Structure simplification. `EMASdofSolution` and `EMAMdofSolution` structures are now `EMASolution`
  - Add `xcorr` function to compute the cross-correlation matrix of a signal or between two signals
  - Add `psd_from_tf` function to compute the full Power Spectral Density (PSD) matrix of multiple signals from transfer function estimates and input PSDs
  - Add `half_psd` function to compute the half Power Spectral Density (PSD) matrix from the full PSD matrix or from time-domain signals
  - Rename `EMAMdofStabilization` structure to `StabilizationAnalysis` for clarity and generality
  - `dpi` argument of `modeshape_extraction` function is now passed as keyword arguments instead of positional arguments (for both Sdof and Mdof methods)
  - `type` argument argument of `modeshape_extraction` function (Mdof methods) has been renamed to `modetype` for clarity
  - Add `OMAProblem` structure to perform Operational Modal Analysis (OMA)
  - Add `modes_extraction` function for `OMAProblem` to extract modal parameters using Covariance-based SSI (`CovSSI`) and Data-based SSI (`DataSSI`) methods
  - Add `halfspec_reconstruction` function to reconstruct half-spectrum from extracted modal parameters from residues and poles for OMA and EMA-based methods
  - Add `compute_residuals` function for `OMAProblem` to compute the lower and upper residuals of the half-spectrum
  - Add `display_poles` argument to `stabilization_plot` function to choose which poles to display in the stabilization diagram plot

= v1.0.0

#strong[Breaking changes]

- Sdof solvers
  - Refactor `SdofHarmonicTimeProblem`, `SdofForcedTimeProblem` and `SdofFrequencyProblem` to comply with `DifferentialEquations.jl` conventions

#strong[New features]

- Signal processing
  - Add `csd` function to compute the Cross Spectral Density (CSD) between two signals or between multiple input and output signals
  - Add support for matrix inputs in `tfestimate` function to compute the Frequency Response Function (FRF) between multiple input and output signals
  - Refactor `tfestimate`, `welch`, `csd` and `spectrum` functions to accept window functions instead of pre-computed window vectors
  - Add `nfft` parameter to `tfestimate`, `welch`, `csd` and `spectrum` functions to specify the number of FFT points to be used
- Modal extraction
  - Add `LSFit()` method for modal parameter extraction using least squares fitting of the frequency response function around the resonance peak
  - Add `AutoEMASdofProblem` and `AutoEMAMdofProblem` structures and `solve` functions to perform automatic modal extraction based on Sdof or Mdof approximations
  - Solutions of AutoEMA problems are stored in `EMASdofSolution` or `EMAMdofSolution` structures containing the poles and the modal parameters
  - Add `poles_extraction` function to extract system poles using different Mdof methods:
    - Least-Squares Complex Exponential (LSCE) method
    - Least-Squares Complex Frequency-domain (LSCF) method
    - Polyreference Least-Squares Complex Frequency-domain (pLSCF) method
  - Add `modeshape_extraction` function to extract mode shapes from residues and poles using Mdof methods
  - Add `stabilization` function to perform stabilization diagram analysis using Mdof methods
  - Add `stabilization_plot` function to visualize stabilization diagrams
  - Stabilization results are now stored in the `EMAMdofStabilization` structure for plotting and further analysis
  - Add `frf_reconstruction` function to reconstruct FRFs from extracted modal parameters
  - Add `compute_residuals` function to compute the lower and upper residuals of the FRF
  - Add `mode2residues` function to compute residues from real modes information
  - Add modal extraction indicators:
    - Modal Overlap Factor (MOF)
    - Mode Overcomplexity Value (MOV)
    - Mode Phase Collinearity (MPC)
    - Mode Complexity Factor (MCF)
    - Mode Phase Deviation (MPD)
    - Modal Scale Factor (MSF)
    - Modal Assurance Criterion (MAC)
    - Coordinate Modal Assurance Criterion (COMAC)
    - Enhanced Coordinate Modal Assurance Criterion (ECOMAC)
    - Frequency Response Assurance Criterion (FRAC)
    - Complex Mode Indicator Function (CMIF)
    - Power Spectrum Indicator Function (PSIF)
  - Utils
    - Add `modal2poles` and `poles2modal` functions to convert between modal parameters and system poles

= v0.3.0

#strong[Breaking change]

- Modify the implementation of the `force` window following #link("https://github.com/maucejo/StructuralVibration.jl/pull/5")[PR \#5]. Thanks to #link("https://github.com/JakeZw")[#link("https://github.com/JakeZw")[\@JakeZw]] for proposing this PR.

= v0.2.0

#strong[Breaking change]

- Refactor of the visualization extension following #link("https://github.com/maucejo/StructuralVibration.jl/issues/3")[issue \#3]. Theming has been removed from the plotting functions (function `theme_choice` is now exported).

= v0.1.2

- Bug fix in `OneDMesh` (solved #link("https://github.com/maucejo/StructuralVibration.jl/issues/2")[issue \#2])

= v0.1.1

- Bug fixes in State space solvers

= v0.1.0

- Initial release of the package
