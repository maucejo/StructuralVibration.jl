# CLAUDE.md

StructuralVibration.jl is a registered Julia package for structural dynamics: it generates synthetic vibration data (mechanical models, excitations, time and frequency solvers, noise), processes signals and performs modal analysis (EMA, OMA, ODS). It is used for teaching and research, so numerical correctness and agreement with the literature come first.

Code, docstrings, documentation and release notes are written in English.

## Commands

```bash
julia --project=. -e 'using Pkg; Pkg.test()'                    # automated tests (about 1 min)
julia --project=. test/solvers/test_newmark_convergence.jl      # one test file, from the root
cd docs && uv run build.py                                      # build the site in docs/_site
cd docs && uv run build.py --force                              # same, executing all the examples again
cd docs && uv run build.py --serve                              # build, then live preview
just publish-docs                                               # push docs/_site to gh-pages (public!)
```

- Running a test file directly requires its dependencies (`Test`, `Random`...) to be available in the active environment or in the global one.
- The CI (`.github/workflows/CI.yml`) runs the tests on Julia 1.10 and on the latest stable version. Run them locally before considering a change complete.
- Never run two documentation builds at the same time: they share `.calepin-entry.*` temporary files and break each other. Check that no `calepin` process is running first.
- `just publish-docs` commits and pushes. Run it only when explicitly asked.

## Layout

| Path | Content |
|---|---|
| `src/StructuralVibration.jl` | Module: all the exports, grouped by theme, then all the `include`s |
| `src/models/` | Sdof/Mdof, 1D and 2D continuous structures, FE models, state space, excitations, noise |
| `src/solvers/` | Sdof, modal, direct, frequency-domain and state-space solvers |
| `src/signal_processing/` | FFT-based estimators, windows, denoising, noise estimation, detrending, dB, phase |
| `src/modal_extraction/` | EMA, OMA, indicators, ODS, modal density. The types are in `modal_analysis_types.jl` |
| `src/utils/` | `@show_data`, response quantities, stubs of the functions implemented by the extensions |
| `ext/` | Package extensions (see below) |
| `test/` | Tests (see below) |
| `docs/` | Documentation: Typst + Calepin. See `docs/README.md` |

Not part of the package: `src/modal_extraction/deprecated/` and `test/old_test/` are kept for reference only and are not included. `docs_quarto/` is the former Quarto site, ignored by Git: its cached results predate several bug fixes and must not be used as a reference.

The order of the `include`s matters: a type must be defined before it is used in a signature.

## Design

### Problem / algorithm / solution

```julia
prob = DirectTimeProblem(K, M, C, F, u0, t)   # data, validated by the constructor
sol = solve(prob, GeneralizedAlpha())         # algorithm selected by dispatch
sol.u                                         # solution struct: u, du, ddu
```

- A `XxxProblem` holds the data, `solve` has one method per problem (and per algorithm family), and the result is a `XxxSolution`, never a bare array or tuple.
- Variants are selected with **structs and multiple dispatch, not symbols** (since v2.0). Each family has an abstract type: `NewmarkFamily`, `Discretization`, `DuhamelMethod`, `SRSalg`, `FRFEstimator`, `FRFType`, `NoiseEstimation`, `DenoisingMethod`, `SdofEMA`, `MdofEMA`, `SdofOMA`, `MdofOMA`, `ModeType`, `AveragingMethod`, `ResponseQuantity`, `ExcitationType`, `BayesPrior`.
- The algorithm is an optional **positional** argument named `alg`, in last position, with a default value. Avoid `isa` tests and `if/elseif` chains on types.
- The type of response is the keyword `quantity = Displacement()` (or `Velocity()`, `Acceleration()`). Use `quantity_factor` and `psd_factor` rather than writing the factors again.
- Symbols remain for boundary conditions (`:CC`, `:SS`, `:CF`...), handled internally through `Val(bc)`, and for a few simple options (`scaling = :psd`, noise colors, `type = :amplitude`). An unknown symbol must throw an `ArgumentError`, never fall back silently.
- Long computations take a `progress = true` keyword (ProgressMeter).

To add an algorithm: define the struct as a subtype of its family, add the method, export the struct, then add tests, a docstring, the documentation page and a release note.

### Extensions

Plotting, meshes and apps are package extensions, so that the core does not depend on Makie or Meshes:

| Extension | Loaded with | Content |
|---|---|---|
| `SVMakieExt` | `Makie` | Plots: `bode_plot`, `sv_plot`, `waterfall_plot`... |
| `SVMeshExt` | `Meshes` | `build_mesh`, `detrend_mesh`, `deformed_grid`... |
| `SVAnimExt` | `Meshes` and `Makie` | `animate_mesh`, `viz_mesh`, `fast_cmap` |
| `SVAppsExt` | `GLMakie` | Interactive 1-dof and 2-dof apps |

A function of an extension needs an empty stub in `src/utils/` (`function bode_plot end`), its export in the main module, and an `import StructuralVibration: ...` in the extension. Never add Makie or Meshes to `[deps]`.

## Numerical conventions

These are easy to break without raising any error.

- **Array sizes**: time signals are (channels or dofs, time); FRFs are (outputs, inputs, frequencies); response spectra are (outputs, frequencies); Mdof impulse responses are (dofs, dofs, time). The sizes do not change for a single frequency.
- **Frequencies**: `freq`, `fn` are in Hz; `ω`, `ωn` are in rad/s. `eigenmode(K, M)` returns `ωn` in rad/s, not its square.
- **Mode shapes** are mass-normalized (`Φ'MΦ = I`); the modal solvers rely on it.
- **Rigid-body modes**: `K`, and thus the state-space matrix `Ac`, may be singular, or nearly singular because of round-off errors. Never invert them without considering free-free structures (see `c2d`).
- **Modal superposition**: initialize the accumulator to zero and use `.+=`. `impulse_response` once kept only the last mode because of a `.=`.
- **OMA residues**: response spectra scale with the square of the FRFs, so an unweighted fit lets the dominant mode contaminate the others. `mode_residues` is weighted for an `OMAProblem`, but not for an `EMAProblem`, where the weighting degrades the residues.
- **Initial conditions**: `u0 = (x0, v0)`, a tuple. For the problems defined with `(ωn, ϕn)`, they are modal coordinates.
- **Spectra** follow Allemang's convention: the second signal is conjugated, `Gxy = E[X Y*]`, so `H1 = Gyx/Gxx` and `H2 = Gyy/Gxy`. `csd(x, y)` is of size (nx, ny, nf).
- **Units**: SI. Results must not depend on the unit of the signals: no absolute tolerance or prior without scaling it by the data (see `test_noise_scaling.jl`).

## Code style

- 4-space indentation. Types in `PascalCase`, functions in `snake_case`, `!` for mutating functions, `_` prefix for some internal helpers. Internal functions are not exported.
- Unicode notation close to the theory: `ωn`, `ξn`, `ϕn`, `Φn`, `Δt`. Usual abbreviations: `nt`, `nf`, `no`, `ne`, `ndofs`.
- Fields are destructured at the top of a function: `(; K, M, C, F, u0, t) = prob`.
- Structs are parametric with concrete fields (`struct Foo{T <: Real}`), and prefixed with `@show_data` when they hold data, for a readable display.
- Outputs are preallocated with `similar`, whose content is **undefined**: fill every entry, or initialize it. Take the element type from the inputs, and keep the code type-stable.
- `K`, `M`, `C`, the excitation and the selection matrices may be sparse. Never allocate a result with `similar(K, ...)`, which may be sparse: use `Matrix{T}(undef, ...)`, or `to_dense` first. Keep `K`, `M` and `C` sparse in the direct solvers.
- Checks are done in the inner constructors, with `ArgumentError` or `DimensionMismatch` and an explicit message. Some older code still uses `error(...)`; do not copy it.
- A scalar damping ratio is accepted and expanded to all the modes.
- The code must run on Julia 1.10, the minimum version in `[compat]`.

Docstrings follow a fixed layout, and are displayed as is in the documentation:

```julia
"""
    my_function(x, alg = MyAlg(); option = 1)

One-sentence description

**Inputs**
* `x`: Description
* `alg::MyFamily`: Algorithm
    * `MyAlg()`: Description (default)
* `option`: Description (default: 1)

**Output**
* `y`: Description

**Reference**

[1] Author, "Title", Journal, year.
"""
```

Structs use `**Fields**` (and `**Constructor**` when it differs). Cite the reference of any method taken from the literature.

## Tests

- `test/runtests.jl` only includes `test_c2d.jl`, `test_newmark_convergence.jl`, `test_impulse_response.jl`, `test_sparse.jl`, `test_noise_scaling.jl`, `test_frf_estimators.jl`, `test_frf_variance.jl`, `test_oma_modeshapes.jl`, `test_ema_analytical.jl`, `test_oma_analytical.jl` and `test_indicators_analytical.jl`. The other files of `test/` are example scripts without `@test`, to be run by hand: **a passing `Pkg.test()` does not cover most of the package**.
- Any fix or new feature must come with a `@testset` in a file included in `runtests.jl`. A new test dependency goes to `[extras]` and `[targets]`.
- Compare with an independent reference rather than with stored results: analytical solution, matrix exponential, other solver of the package, order of convergence, invariance to scaling.
- Set the random seed and use tolerances justified by the method.

## Documentation

`docs/README.md` explains how to write a page, cite a reference and set up the build. In addition:

- `uv`, `julia`, `typst` and `calepin` must be on the `PATH`.
- `julia` blocks are executed at build time; `jl` blocks are only displayed. Chunk options are on `#|` lines.
- The examples use the local package, but their results are cached: after a change in `src/` or `ext/`, build with `--force`.
- Docstrings are inserted with `apidoc(@doc f(args...))` in an `#api("f")[...]` block. Update these calls when a signature changes.
- A new page must be added to the sidebar in `calepin.toml`.
- Styles are in `theme/css/structuralvibration.css`; check both the light and dark themes.
- `_site/`, `_calepin/` and `.calepin-entry.*` are generated: never edit or commit them.

## Release

1. Follow semantic versioning: any change of signature, default value, output size or convention is breaking.
2. Add a section at the top of `docs/overview/release_notes.typ`, with the headings already in use (Breaking changes, New features, Improvements, Bug fixes, Documentation, Internals). For a breaking change, give the calls before and after.
3. Update the version in `Project.toml`, in the badge of `README.md`, in `docs/pyproject.toml`, `docs/uv.lock` and `docs/Manifest.toml`; update `README.md` if the features changed.
4. Run the tests and build the documentation with `--force`.
5. The maintainer commits (`Bump to x.y.z`), registers the version and publishes the documentation. TagBot then creates the tag and the GitHub release.

Do not commit, push, register or publish unless asked. A new dependency needs a `[compat]` entry and a good reason.
