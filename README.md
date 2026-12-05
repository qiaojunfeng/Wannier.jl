# Wannier.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://qiaojunfeng.github.io/Wannier.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://qiaojunfeng.github.io/Wannier.jl/dev)
[![DOI](https://zenodo.org/badge/510433962.svg)](https://doi.org/10.5281/zenodo.18229743)
[![CI](https://github.com/qiaojunfeng/Wannier.jl/workflows/CI/badge.svg)](https://github.com/qiaojunfeng/Wannier.jl/actions?query=workflow%3ACI)
[![codecov](https://codecov.io/gh/qiaojunfeng/Wannier.jl/branch/main/graph/badge.svg?token=J2c9HRdk59)](https://codecov.io/gh/qiaojunfeng/Wannier.jl)
[![pre-commit](https://img.shields.io/badge/pre--commit-enabled-brightgreen?logo=pre-commit&logoColor=white)](https://github.com/pre-commit/pre-commit)
[![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl)

**A playground for experimentation with Wannier functions (WFs).**

## Features

- Wannierization

  - maximal localization for isolated bands, e.g. insulators
  - disentanglement for entangled bands, e.g. metal
  - parallel transport gauge
  - split valence and conduction WFs
    - automated initial projection for valence or conduction WFs
  - constrain WF center

- Interpolation of operators, e.g. band structure
- Real space WFs

  - output `xsf` or `cube` file
  - evaluate operators in real space

## Installation

Install with the Julia package manager [Pkg](https://pkgdocs.julialang.org/),
just like any other registered Julia package:

```jl
pkg> add Wannier  # Press ']' to enter the Pkg REPL mode.
```

or

```jl
julia> using Pkg; Pkg.add("Wannier")
```

### Command line

The most common file-to-file operations are also a `wannier` command, installed
as a [Pkg app](https://pkgdocs.julialang.org/v1/apps/) (Julia 1.13 or later):

```jl
using Pkg
Pkg.Apps.add(url = "https://github.com/qiaojunfeng/Wannier.jl.git", subdir = "cli", rev = "link-split")
```

After appending `~/.julia/bin` to your `$PATH`:

```bash
$ wannier --help
usage: wannier <command> [<arguments>] [--<option>=<value> ...]
       wannier <command> --help

commands:
  nnkp             Write the nnkp file for pw2wannier90.x, as wannier90.x -pp.
  ...
```

Without installing, `julia --project -m Wannier.Tools <command> ...` runs the
same entry point. Each command is a function of `Wannier.Tools`, which can be
called from Julia as well.

## Usage

For example, running a maximal localization can be easily achieved by

```jl
using Wannier

model = read_w90("silicon")
U = max_localize(model)
write_amn("silicon.amn", U)
```

For a much more detailed overview, please see
[the User Guide documentation](https://qiaojunfeng.github.io/Wannier.jl/stable/user/).

## Development

- clone repo: `git clone https://github.com/qiaojunfeng/Wannier.jl`
- install pre-commit: `pre-commit install`
- test:

  ```bash
  julia --project=.  # start REPL
  ]                  # activate Pkg mode
  test               # run tests
  ```

### Documentation

The docs are maintained in a dedicated repo [WannierDocs.jl](https://github.com/qiaojunfeng/WannierDocs.jl).
This allows us to add large tutorial files (e.g. `amn`, `mmn`) without bloating the main repo.
Furthermore, it also contains the docs for another two packages:

- [WannierIO.jl](https://github.com/qiaojunfeng/WannierIO.jl) for reading and writing files

## Contributing

The code initially started with Antoine Levitt's repo
[wannier](https://github.com/antoine-levitt/wannier), and went through a series of
refactorization, bug fixes, and feature additions.

This is a research code mainly for development and testing.
Issues and pull requests are welcome!
