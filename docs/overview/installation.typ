#import "/_lib/ui.typ": *
#show: page.with(
  title: [Installation],
  summary: "Install Julia, then add StructuralVibration.jl from the General registry.",
)
#metadata((title: "Installation", summary: "Install Julia, then add StructuralVibration.jl from the General registry.",)) <website-metadata>

#note[
If you are already a Julia user, you can skip this section.
]

This section explains how to install Julia and `StructuralVibration.jl`.

= Install Julia

There exists several ways of installing Julia and managing versions. The recommended way consists in installing `juliaup`, which is a Julia version manager.

- #strong[Windows]

  On Windows, `juliaup` can be installed directly from the #link("https://www.microsoft.com/store/apps/9NJNWW8PVKMN")[Windows store] or from a terminal by typing the following command:

  ```bash
  winget install julia -s msstore
  ```

- #strong[MacOS and Linux]

  On MacOS and Linux, `juliaup` can be installed from a terminal by typing:

  ```bash
  curl -fsSL https://install.julialang.org | sh
  ```

  or by using software repositories:

  ```bash
  # MacOS
  brew install juliaup

  # Arch-based distributions
  yay -S juliaup
  ```

Once `juliaup` is installed, the latest version of Julia can be installed from a terminal as follows:

```bash
juliaup add release
```

= Install StructuralVibration.jl

The package is registered in the Julia General Registry. So, to install the package, you can use the following command:

```julia
#| eval: false
(Yourenv) pkg> add StructuralVibration
```
