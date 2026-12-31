#import "/_lib/ui.typ": *
#show: landing.with(title: [StructuralVibration.jl])
#metadata((
  title: "StructuralVibration.jl",
  layout: "layouts/site-landing.html",
  summary: "A Julia package to generate, process and analyse vibration data of mechanical systems.",
)) <website-metadata>

// Version of the package, updated in pyproject.toml at each release
#let version = toml("/pyproject.toml").project.version

#let link-button(href, label) = html.elem("a", attrs: (href: href), label)
#let path(who, body) = panel("sv-path")[#html.elem("strong", who) #html.elem("p", body)]
#let area(title, body, ..list) = panel("sv-area")[
  #html.elem("h3", title)
  #html.elem("p", body)
  #for features in list.pos() { details([All features], features) }
]
#let badge(href, src, alt) = html.elem("a", attrs: (href: href), html.elem("img", attrs: (src: src, alt: alt, loading: "lazy")))

#panel("sv-hero", tag: "section", panel("sv-wrap")[
  #panel("sv-hero-copy")[
    #html.elem("a", attrs: (class: "sv-version", href: "overview/release_notes.html"))[Version #version]
    #html.elem("h1")[Structural#html.elem("br")Vibration#html.elem("span")[.jl]]
    #html.elem("p", attrs: (class: "sv-hero-text"))[Generate, process and analyse vibration data of mechanical systems in Julia, from the model of a structure to its identified modes.]
    #panel("sv-actions")[
      #link-button("tutorials/getting_started.html")[Get started]
      #link-button("https://github.com/maucejo/StructuralVibration.jl")[View on GitHub]
    ]
    #panel("sv-install")[#raw("pkg> add StructuralVibration")]
  ]
  #panel("sv-hero-logo")[#html.elem("img", attrs: (src: "images/logo.svg", alt: "", width: "522", height: "392"))]
])

#section[Where to start][
  The package is used for teaching, to illustrate vibration theory and its implementation, and for research, to test new methods on synthetic data. In ten minutes, #link("tutorials/getting_started.html")[Getting started] takes you from installation to your first modal identification.

  #panel("sv-paths")[
    #path[I am discovering structural dynamics][#link("tutorials/getting_started.html")[Getting started], then the interactive #link("apps/index.html")[Apps]]
    #path[I do modal analysis][#link("tutorials/ema_workflow.html")[Experimental modal analysis], #link("tutorials/uncertainty.html")[Uncertainty of a modal analysis], #link("tutorials/oma_workflow.html")[Operational modal analysis], #link("tutorials/own_data.html")[Using your own models and data]]
    #path[I test numerical or inverse methods][#link("tutorials/virtual_testing.html")[From model to virtual measurement], #link("tutorials/time_integration.html")[Choosing a time integration scheme], #link("tutorials/denoising.html")[Noise estimation and denoising]]
    #path[I am looking for a function][#link("models/index.html")[Models], #link("solvers/index.html")[Solvers], #link("signal_processing/index.html")[Signal processing], #link("modal_extraction/index.html")[Modal extraction]]
  ]
]

#section[Model, problem, solve, plot][
  Every computation follows the same four steps. Here is the frequency response function of a steel beam, computed when this page was built.

  #panel("sv-example")[
```julia
using StructuralVibration, CairoMakie

# Model: 1 m simply supported steel beam
L, b, h = 1., 0.03, 0.01
beam = Beam(L, b*h, b*h^3/12, 2.1e11, 7850.)
ωn, kn = modefreq(beam, 2000.)

# Problem: hit at 0.15 m, measure at 0.4 m
freq = 1.:0.5:1000.
Φe = modeshape(beam, kn, [0.15])
Φm = modeshape(beam, kn, [0.4])
prob = ModalFRFProblem(ωn, 0.01, freq, Φm, Φe)

# Solve and plot
H = solve(prob, progress = false).u
bode_plot(freq, H[1, 1, :], isdeg = true)
```
  ]
]

#section[What it covers][
  #panel("sv-areas")[
    #area[#link("models/index.html")[Mechanical models]][Discrete, continuous, finite element and state-space descriptions of a structure.][
      - #strong[Discrete models]: SDOF and MDOF spring-mass-damper systems; FE models of bars, rods, strings and beams
      - #strong[Continuous models]: longitudinal and torsional bars, strings, beams, rectangular plates and membranes
      - #strong[State-space models]: continuous and discrete representations (ZOH, FOH, BLH, RK4)
    ]
    #area[#link("solvers/index.html")[Vibration data generation]][Excitation signals, time and frequency solvers, and measurement noise.][
      - #strong[Excitations]: rectangular, triangular, smoothed rectangular and sine waves, hammer impact, half-sine, haversine and Gaussian pulses, swept sine, colored noise, burst random, periodic random and pseudorandom
      - #strong[SDOF systems]: free response, harmonic force or base motion, arbitrary excitation (Duhamel's integral)
      - #strong[Time integration]: central difference, RK4, Newmark-beta, linear acceleration, Fox-Goodwin, HHT, WBZ, generalized-alpha, mid-point rule
      - #strong[Frequency domain]: spectra and FRFs, by modal summation or by the direct method
      - #strong[State-space solvers]: time domain (RK4, ZOH, FOH, BLH), spectra and FRFs
      - #strong[Noise]: additive white Gaussian, additive colored, multiplicative and mixed
      - #strong[Measurement chain]: sensors, anti-aliasing filter, synchronization errors, saturation and quantization
    ]
    #area[#link("signal_processing/index.html")[Signal processing]][Spectral and FRF estimation, noise estimation and denoising.][
      - #strong[Signal estimation]: SISO and MIMO transfer functions (H1, H2, H3, Hv, Hs), Welch method (PSD, ESD, autopower), signal spectrum, octave and fractional-octave bands
      - #strong[Noise variance]: regularization-based estimation, D'Errico's method (#link("https://fr.mathworks.com/matlabcentral/fileexchange/16683-estimatenoise")[Matlab version]), SNR estimation
      - #strong[Denoising]: regularization, Kalman filtering
      - #strong[Preprocessing]: polynomial detrending, gradient by interpolation
    ]
    #area[#link("modal_extraction/index.html")[Modal analysis]][Experimental and operational identification, with the indicators to validate it.][
      - #strong[EMA, SDOF methods]: peak picking, circle fit, least-squares fit
      - #strong[EMA, MDOF methods]: LSCE, LSCF, pLSCF, MLMM, stabilization diagram, automatic selection of the poles
      - #strong[OMA]: LSCE, LSCF, pLSCF, FSDD, covariance- and data-driven SSI
      - #strong[Operational deflection shapes]: from response spectra or cross-spectral density matrices
      - #strong[Indicators]: MOF, MOV, MPC, MCF, MPD, MAC, mode matching, COMAC, ECOMAC, FRAC, CMIF, PSIF
      - #strong[Modal synthesis]: residuals, FRF and half-spectrum reconstruction
      - #strong[Modal density]: finite differences, polynomial fitting, LOWESS, cubic splines
    ]
    #area[#link("extensions/index.html")[Visualization]][Plots designed for vibration analysis, activated by any Makie backend.][
      - Bode plot, 2D and 3D Nyquist plots
      - Waterfall plot, general 2D plot
      - Mesh visualization and animation
    ]
    #area[#link("apps/index.html")[Interactive apps]][Small applications to explore the behaviour of simple systems, in class or on your own.]
  ]
]

#section[Software design][
  The package is organised in four modules that can be used together or separately.

  #picture("/images/sv_diagram.png", alt: "Architecture of the package: modelling and simulation feeds signal processing, modal extraction and visualization")

  #panel("sv-principles")[
    #html.elem("p")[#strong[Type stability.] All functions are type stable, for efficient execution.]
    #html.elem("p")[#strong[Type genericity.] Work with `Float64`, `ComplexF32` and other data types.]
    #html.elem("p")[#strong[Composability.] Define a state-space model here and solve it with another package, such as `DifferentialEquations.jl`.]
    #html.elem("p")[#strong[Reliability.] A test suite checks the results; the documentation gives the theory, the API and examples.]
  ]

  #warning(title: [Under active development])[
    The package is developed as part of my research activities on source identification in structural dynamics and acoustics.
  ]
]

#section[Citation and license][
  If you use `StructuralVibration.jl` in your research, please consider citing it:

  #quote(block: true)[M. AUCEJO and contributors, « StructuralVibration.jl ». Zenodo, 2026. #link("https://doi.org/10.5281/zenodo.25277136")[doi:10.5281/zenodo.25277136]]

  The package is distributed under the #link("https://opensource.org/license/mit")[MIT License].

  #details([Versions used to build this site])[
```julia
#| echo: false
dependencies()
```
```julia
#| echo: false
versioninfo()
```
  ]

  // #panel("sv-badges")[
  //   #badge("https://github.com/maucejo/StructuralVibration.jl/releases", "https://img.shields.io/badge/Version-2.7.0-cornflowerblue.svg", "Version 2.1.0")
  //   #badge("https://github.com/maucejo/StructuralVibration.jl/blob/main/LICENSE", "https://img.shields.io/badge/License-MIT-forestgreen", "MIT License")
  //   #badge("https://github.com/JuliaTesting/Aqua.jl", "https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg", "Aqua QA")
  //   #badge("https://github.com/MilesCranmer/DispatchDoctor.jl", "https://img.shields.io/badge/%F0%9F%A9%BA_tested_with-DispatchDoctor.jl-blue?labelColor=white", "Tested with DispatchDoctor.jl")
  //   #badge("https://doi.org/10.5281/zenodo.25277136", "https://zenodo.org/badge/DOI/10.5281/zenodo.25277136.svg", "DOI")
  // ]
]
