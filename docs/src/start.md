# Getting Started

## Installation

### Julia

First install [Julia](https://julialang.org/), you can,

- use [`juliaup`](https://github.com/JuliaLang/juliaup)
- or download releases from <https://julialang.org/downloads/>

!!! tip

    Quick notes for installing `juliaup`, on Linux or macOS:

    ```bash
    curl -fsSL https://install.julialang.org | sh
    juliaup add release
    ```

### Wannier.jl

#### From Julia package manager

Install with the Julia package manager [Pkg](https://pkgdocs.julialang.org/),
just like any other registered Julia package:

```julia
pkg> add Wannier  # Press ']' to enter the Pkg mode
```

or

```julia
julia> using Pkg; Pkg.add("Wannier")
```

#### From GitHub

If you want to play with the code, you can clone the repo:

```bash
git clone https://github.com/qiaojunfeng/Wannier.jl.git
cd Wannier.jl
julia --project=. -e 'using Pkg; Pkg.update(); Pkg.resolve(); Pkg.instantiate()'
```

#### From tarball

Download releases from <https://github.com/qiaojunfeng/Wannier.jl/releases>

```bash
tar xvf Wannier.jl.tar.gz
cd Wannier.jl
julia --project=. -e 'using Pkg; Pkg.update(); Pkg.resolve(); Pkg.instantiate()'
```

!!! tip

    If you install with `Pkg`, then start Julia REPL just with `julia`;
    if you install with git or tarball, then start with `julia --project=PATH_OF_Wannier.jl`.

### Command-line interface

Install the `wannier` app from the repository's `cli/` package with Julia 1.13 or later:

```julia
using Pkg
Pkg.Apps.add(url = "https://github.com/qiaojunfeng/Wannier.jl.git", subdir = "cli", rev = "link-split")
```

Add `~/.julia/bin` to your `PATH`, then run `wannier --help` to list the commands.

## Usage

For example, running a maximal localization can be easily achieved by

```julia
using Wannier

model = read_w90("silicon")
U = localize(model)
write_amn("silicon.amn", U)
```

For a much more detailed usage, please refer to the API documentation
and the source code of each function.

## Development

The repo is hosted at <https://github.com/qiaojunfeng/Wannier.jl>

To reduce the startup latency of the `Wannier.jl` package,
and to allow smoother user/development experience, some of the
functionality are implemented inside standalone packages:

- The input/output functions are inside
    [`WannierIO.jl`](https://github.com/qiaojunfeng/WannierIO.jl) repo,
    and its documentation at
    [io.wannierjl.org](https://io.wannierjl.org/)
- The band-structure plotting functions (`Wannier.get_bandplot`,
    `Wannier.get_projbandplot`, and the `bandplot`/`projbandplot` Makie
    recipes) are a package extension, loaded together with any Makie
    backend, e.g., `using CairoMakie`

### Pre-commit

To ensure uniform code style, we use [pre-commit](https://pre-commit.com/),
which auto check and fix code style before each `git commit`. Install the hooks with

```bash
cd Wannier.jl
pre-commit install
```

### Tests

Run tests with

```bash
cd Wannier.jl
julia --project=.  # start REPL
]                  # activate Pkg mode
test               # run tests
```
