# Documentation of StructuralVibration.jl

The site is written in [Typst](https://typst.app) and built with
[Calepin](https://vincentarelbundock.github.io/calepin). The Julia examples are executed at
build time, through Jupyter, in a Python environment managed by [uv](https://docs.astral.sh/uv).

## Requirements

`uv`, `julia`, `typst` and `calepin` must be on the `PATH`. Calepin is not a Python package:
follow its [installation guide](https://vincentarelbundock.github.io/calepin/getting-started/install.html).

The formulas of the figures drawn with CeTZ use the font of the site, [STIX Two Math](https://github.com/stipub/stixfonts),
which must be installed on the system (it is included in macOS).

## Build

```bash
uv run build.py             # whole site, in _site/
uv run build.py --serve     # same, then rebuild on change and open a browser
uv run build.py --force     # execute all the examples again
```

The first run installs the Python and Julia dependencies. The examples use the local version
of the package (`[sources]` in `Project.toml`). Their results are cached in `_calepin`:
only the pages that changed are executed again. A change in the theme, in the settings or in
an image executes them all, and so does the build that follows the creation of `_site/`. After a change in the package itself, use `--force`.

## Layout

| Path | Content |
|---|---|
| `calepin.toml` | Site configuration: navigation, sidebar, search, theme |
| `index.typ` | Home page |
| `overview/`, `tutorials/`, `models/`, `solvers/`, `signal_processing/`, `modal_extraction/`, `extensions/`, `apps/`, `references/` | Pages |
| `references/references.bib` | Bibliography, shared by all the pages |
| `theme/` | Colors and layout, on top of the `calepin` theme |
| `theme/syntax/` | Syntax highlighting of the code blocks: Julia grammar, light and dark colors |
| `theme/partials/toc-menu.html` | "On this page" pop-up menu, displayed on narrow screens |
| `theme/js/search.js` | Search dialog, with the behavior of VitePress, on the Pagefind index |
| `_lib/ui.typ` | Page set-up and components: `note`, `tip`, `warning`, `details`, `api`, `picture`, `drawing`, `video` |
| `_lib/figures.typ` | Schematic figures, drawn with [CeTZ](https://typst.app/universe/package/cetz) and inserted with `drawing` |
| `_lib/kernel.jl`, `_lib/SVDocs.jl` | Start-up of the Julia kernel, conversion of the docstrings to Typst, figure theme |
| `assets/`, `images/` | Fonts, icon, images |
| `build.py`, `pyproject.toml`, `uv.lock` | Build script and Python environment, managed by uv |
| `Project.toml`, `Manifest.toml` | Julia environment of the examples |

## Write a page

````typst
#import "/_lib/ui.typ": *
#show: page.with(title: [My page], summary: "One sentence.")
#metadata((title: "My page", summary: "One sentence.")) <website-metadata>

= A section

```julia
using StructuralVibration
Sdof(1., 10., 0.01)
```

#api("Sdof")[
```julia
#| echo: false
#| results: typst
apidoc(@doc Sdof)
```
]
````

Then add the page to the sidebar in `calepin.toml`. Chunk options are written on `#|` lines:
`echo: false` hides the code, `results: hide` hides the output, `eval: false` only displays
the code.

## Cite a reference

Add the entry to `references/references.bib`, then cite it with its key, in any page:

```typst
The Newmark-beta method @newmark1959 is implicit.
```

The "References" section is added at the end of the pages that cite at least one entry. The page
`references/index.typ` lists all the entries by theme, from their `keywords` field: `vibration`,
`experimental`, `time-domain`, `signal-processing` or `modal-extraction` (exactly one per entry).
To add a theme, use a new keyword and call `#references("my-theme")` in that page.
