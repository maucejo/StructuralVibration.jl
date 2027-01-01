#import "/_lib/ui.typ": *
#show: page.with(
  title: [Apps],
  summary: "Interactive applications to explore the dynamics of 1-DOF and 2-DOF systems, and to perform a modal analysis.",
)
#metadata((title: "Apps", summary: "Interactive applications to explore the dynamics of 1-DOF and 2-DOF systems, and to perform a modal analysis.",)) <website-metadata>

```julia
#| results: hide
#| echo: false
using StructuralVibration, GLMakie
```

`StructuralVibration.jl` provides a set of applications for simulating the dynamic response of 1-DOF and 2-DOF systems, and its measurement. These applications are designed to help users understand the behavior of these systems under various conditions.

These applications are intended to be used as educational tools, allowing users to explore the effects of different parameters on the system's response. The applications are defined as an extension `SVAppsExt.jl`.

Eight applications are provided:

- #strong[Free Response of a 1-DOF System]: This application simulates the free response of a single degree of freedom system, allowing users to observe how the system behaves when it is displaced from its equilibrium position and then released.

- #strong[Forced Response of a 1-DOF System]: This application simulates the forced response of a single degree of freedom system, allowing users to observe how the system responds to an external force applied to it.

- #strong[Free Response of a 2-DOF System]: This application simulates the free response of a two degree of freedom system, allowing users to observe how the system behaves when it is displaced from its equilibrium position and then released.

- #strong[Forced Response of a 2-DOF System]: This application simulates the forced response of a two degree of freedom system, allowing users to observe how the system responds to an external force applied to it.

- #strong[Newmark Method for a 2-DOF System]: This application implements the Newmark method for simulating the response of a two degree of freedom system, allowing users to observe how the system responds to various parameters.

- #strong[Measurement Chain and Signal Processing]: This application simulates the measurement of a transfer function, from the sensors to the estimation, allowing users to observe the effects of the usual measurement errors.

- #strong[Experimental Modal Analysis]: This application identifies the modal parameters of a structure from its FRFs, with a selection of the poles on a stabilization diagram.

- #strong[Operational Modal Analysis]: This application identifies the modal parameters of a structure from its responses only, and compares the results of a Mdof method with those of the FSDD method.

Each application returns its window, except the last two, which return an object giving access to the results. When an application is launched from a script instead of the REPL, use `wait` to keep the window open:

```julia
#| eval: false
using StructuralVibration, GLMakie

screen = free_response_1dof()
wait(screen)
```

= Free Response of a 1-DOF System

#picture("/images/free-response-1dof.png", alt: "")
```julia
#| eval: false
free_response_1dof()
```

#api("free_response_1dof")[
```julia
#| echo: false
#| results: typst
apidoc(@doc free_response_1dof)
```
]

= Forced Response of a 1-DOF System

#picture("/images/forced-response-1dof.png", alt: "")
```julia
#| eval: false
forced_response_1dof()
```

#api("forced_response_1dof")[
```julia
#| echo: false
#| results: typst
apidoc(@doc forced_response_1dof)
```
]

= Free Response of a 2-DOF System

#picture("/images/free-response-2dof.png", alt: "")
```julia
#| eval: false
free_response_2dof()
```

#api("free_response_2dof")[
```julia
#| echo: false
#| results: typst
apidoc(@doc free_response_2dof)
```
]

= Forced Response of a 2-DOF System

#picture("/images/forced-response-2dof.png", alt: "")
```julia
#| eval: false
forced_response_2dof()
```

#api("forced_response_2dof")[
```julia
#| echo: false
#| results: typst
apidoc(@doc forced_response_2dof)
```
]

= Newmark Method for a 2-DOF System

#picture("/images/newmark-2dof.png", alt: "")
```julia
#| eval: false
newmark_2dof()
```

#api("newmark_2dof")[
```julia
#| echo: false
#| results: typst
apidoc(@doc newmark_2dof)
```
]

= Measurement Chain and Signal Processing

This application measures the accelerance of a 1-DOF or 2-DOF system with a force sensor and an accelerometer, connected to an acquisition system. The estimated accelerance and its 95 % interval (see #link("../signal_processing/index.html#sec-frf-interval")[Credible intervals]) are compared with the exact one.

#picture("/images/measurement-app.png", alt: "Measurement app showing the effect of leakage on an estimated accelerance")
```julia
#| eval: false
measurement_app()
```

The parameters are applied when the button #strong[Measure] is clicked. Each measurement uses a new random excitation. The other buttons load typical situations:

#figure(
  table(
    columns: (18%, 41%, 41%),
    align: (left, left, left),
    table.header([Scenario], [What to observe], [What to try]),
    table.hline(),
    [Reference], [Periodic random excitation in steady state: the estimate is accurate], [Uncheck "Remove transient blocks"],
    [Leakage], [Underestimated peaks and low coherence, although there is no noise], [Hann window, larger blocks, then periodic random excitation],
    [Aliasing], [The mode above the measured band appears at a wrong frequency], [Anti-aliasing filter],
    [Overload], [Clipped signals (the dashed red lines are the limits of the converter) and distorted FRF], [Wider range or lower force],
    [Quantization], [Noisy FRF: the signals only use a few steps of the converter], [Narrower range, higher force or more bits],
    [Input noise], [FRF underestimated at all frequencies by $H_1$, whereas the interval remains narrow: it does not include the bias], [$H_2$ estimator],
  ),
)

#note(title: [Anti-aliasing filters])[
The #strong[linear-phase] filter is that of a delta-sigma converter: it suppresses the aliasing in the displayed band. The #strong[Butterworth] filter also attenuates the signals above $f_s\/4$. Since both channels have the same filter, the FRF is not modified.
]

#api("measurement_app")[
```julia
#| echo: false
#| results: typst
apidoc(@doc measurement_app)
```
]

= Experimental Modal Analysis

Unlike the previous ones, this application works on the FRFs given by the user: measured FRFs, imported for instance with `frf_from_uff`, or synthetic FRFs. They are gathered in an `EMAProblem`.

#picture("/images/ema-app.png", alt: "EMA app showing a stabilization diagram, the reconstructed FRF, the modal parameters and the MAC matrix")
```julia
#| eval: false
prob = EMAProblem(H, freq, quantity = Acceleration(), varfrf = varH)
app = ema_app(prob, dpi = [3, 1])
```

For FRFs stored in a UFF file, the problem is obtained directly from the imported data:

```julia
#| eval: false
using UFFFiles

app = ema_app(EMAProblem(frf_from_uff("measurement.uff")))
```

The analysis is carried out in four steps:

+ #strong[Stabilization diagram]. Choose the method, the maximum order and the stability criteria, then click on #strong[Compute diagram].
+ #strong[Selection of the poles]. They are first selected automatically with `poles_selection`. Click on a pole of the diagram to add it, or on a selected pole to remove it. A drag zooms in the diagram, and `Ctrl` + click resets the view.
+ #strong[Identification]. Click on #strong[Identify modes] to compute the residues and the mode shapes. The reconstructed FRF is compared with the measured one, and the MAC matrix of the identified mode shapes is displayed: high values outside the diagonal indicate that a mode has been selected twice, or that there are too few sensors to distinguish two modes.
+ #strong[Refinement]. Click on #strong[Refine (MLMM)] to refine the modal model with `MLMM()`. The table gives the modal parameters before and after the refinement.

If the variance of the FRFs is given (`varfrf` or `covfrf`), the table contains the 95 % confidence intervals of the natural frequencies and damping ratios. Each pole is selected at a given model order, for which its variance is computed.

#warning(title: [Uncertainty and bias])[
The intervals only represent the random errors of the FRFs. They do not include the bias of the identification method: in the figure above, the exact natural frequency of the first mode, 23.45 Hz, is outside the interval obtained before the refinement.
]

The application does not block the REPL. The results are available at any time, even after the window has been closed:

```julia
#| eval: false
app.poles[]      # Selected poles
app.solution[]   # EMASolution, or nothing if the selection has changed
app.refined[]    # MLMMSolution, or nothing if it is not refined
```

To keep the window responsive during the computations, start Julia with several threads, e.g.~`julia -t auto`. In a script, `wait(app)` waits until the window is closed.

#api("ema_app")[
```julia
#| echo: false
#| results: typst
apidoc(@doc ema_app)
```
]

= Operational Modal Analysis

This application has the same structure as the previous one, but works on the responses of a structure to an unknown excitation, gathered in an `OMAProblem`.

#picture("/images/oma-app.png", alt: "OMA app showing a stabilization diagram, the singular values of the cross-spectral density matrix, the half-spectrum, the modal parameters, the MAC matrix and a mode shape")
```julia
#| eval: false
prob = OMAProblem(y, t, fs, bs, frange = [1., 1000.])
app = oma_app(prob)
```

Two identifications are carried out independently, then compared in the table:

- #strong[From the stabilization diagram], computed with `CovSSI`, `DataSSI`, `LSCF` or `pLSCF`. The poles are selected automatically or by clicking on them, then #strong[Identify modes] computes the mode shapes from the residues of the half-spectrum. The reconstructed half-spectrum is compared with the measured one.
- #strong[From the singular values] of the cross-spectral density matrix, with `FSDD`. Click near a peak of the first singular value to select it or to remove it, then click on #strong[Identify with FSDD]. The peaks are initially those of the selected poles.

Two modes are on the same row of the table if their natural frequencies are close. The last column is then the MAC between their mode shapes.

In the figure above, the pole at 985 Hz is stable although the structure has no mode at this frequency. Three signs reveal it: there is no peak in the singular values, its damping ratio is high, and its mode shape is that of the sixth mode according to the MAC matrix.

#warning(title: [Scaling of the mode shapes])[
Since the excitation is unknown, the mode shapes are #strong[not mass-normalized]: their largest component is equal to 1. For the same reason, the refinement with `MLMM()`, which requires measured FRFs, is not available.
]

#tip(title: [Choice of the method])[
- `CovSSI` and `DataSSI` require the time signals. They are not proposed if the problem has been defined from spectral densities.
- The computation time and the memory required by `DataSSI` increase rapidly with the maximum order and with the duration of the signals. Start with a low order. The computation is refused if it requires more than half of the memory of the computer.
]

The results are available at any time, even after the window has been closed:

```julia
#| eval: false
app.poles[]      # Selected poles
app.solution[]   # OMASolution, or nothing if the selection has changed
app.peaks[]      # Frequencies of the selected peaks (Hz)
app.fsdd[]       # OMASolution given by FSDD, or nothing if the peaks have changed
```

#api("oma_app")[
```julia
#| echo: false
#| results: typst
apidoc(@doc oma_app)
```
]

#api("OMASolution")[
```julia
#| echo: false
#| results: typst
apidoc(@doc OMASolution)
```
]
