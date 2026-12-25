# Wannier.jl

[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://wannierjl.org/dev/)
[![CI](https://github.com/qiaojunfeng/Wannier.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/qiaojunfeng/Wannier.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/qiaojunfeng/Wannier.jl/branch/main/graph/badge.svg?token=J2c9HRdk59)](https://codecov.io/gh/qiaojunfeng/Wannier.jl)
[![DOI](https://zenodo.org/badge/510433962.svg)](https://doi.org/10.5281/zenodo.18229743)
[![pre-commit](https://img.shields.io/badge/pre--commit-enabled-brightgreen?logo=pre-commit&logoColor=white)](https://github.com/pre-commit/pre-commit)
[![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl)

Construct Wannier functions and interpolate electronic bands in Julia.

Wannier.jl reads the files of a [wannier90](https://wannier.org) calculation
(`win`, `amn`, `mmn`, `eig`, ...), finds a localized gauge, and builds the
tight-binding model that interpolates band structures and other operators.
The package is under active development, and its API may change.

## Features

- **Localization**: maximal localization of isolated bands, disentanglement
  of entangled bands, constraints on the Wannier centers, and a choice of
  objectives, gauge layouts and solvers.
- **Parallel transport**: a smooth gauge without initial projections, and
  the remixing of a manifold into separately localized sets, e.g. valence
  and conduction.
- **Symmetry-adapted Wannier functions**: localization in the irreducible
  Brillouin zone, with or without spin-orbit coupling.
- **Band representations**: the decomposition of bands into elementary band
  representations, and the selection of the smallest basis of an energy
  window.
- **Interpolation**: band structures, band velocities, Fermi energies and
  Fermi surfaces from a tight-binding model.
- **Real space**: Wannier functions on a grid, written as `xsf` or `cube`.
- **Command line**: a `wannier` command for the common file-to-file tasks.

## Installation

Wannier.jl needs Julia 1.12 or later. The version documented here is not yet
in the General registry, where `Pkg.add("Wannier")` still installs the 0.3
series with its earlier API. Until 0.4 is registered, install from this
repository:

```julia
using Pkg
Pkg.add(url = "https://github.com/qiaojunfeng/Wannier.jl.git")
```

## Quick start

The input files of the examples are downloaded on first use from
[WannierDatasets](https://huggingface.co/datasets/atomology/WannierDatasets),
so this runs as it is:

```julia
using Wannier
using Wannier.Datasets

# Read the win, amn, mmn and eig files of silicon, valence and conduction bands
model = read_w90(dataset"Si2/Si2")

# Disentangle and minimize the spread; U is the gauge of the Wannier functions
U = localize(model)
spread(model, U)

# Interpolate the bands along the kpoint path of the win file
tb = TightBindingModel(model, U)
win = read_win(dataset"Si2/Si2.win")
kpath = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"])
bands = interpolate(tb, BandEnergy(), kpoints(kpath)).band_energy
```

For your own calculation, pass the prefix of its files:
`read_w90("path/to/silicon")`.

## Command line

The same tasks are available without writing Julia, as a `wannier` command.
It is a [Pkg app](https://pkgdocs.julialang.org/v1/apps/) and needs Julia
1.13 or later:

```julia
using Pkg
Pkg.Apps.add(url = "https://github.com/qiaojunfeng/Wannier.jl.git", subdir = "cli")
```

With `~/.julia/bin` on your `PATH`:

```console
$ wannier --help
usage: wannier <command> [<arguments>] [--<option>=<value> ...]
       wannier <command> --help

commands:
  nnkp             Write the nnkp file for pw2wannier90.x, as wannier90.x -pp.
  localize         Wannierize from the wannier90 files and write the gauge.
  band-structure   Interpolate the bands along the band path of the win file.
  ...
```

Each command is a function of `Wannier.Tools` and can be called from Julia as
well. From a checkout of the repository, `julia --project -m Wannier.Tools
<command> ...` runs the same entry point without installing the app.

## Documentation

The documentation is at <https://wannierjl.org>:

- [Getting started](https://wannierjl.org/dev/start)
- [Examples](https://wannierjl.org/dev/examples/), each with its Julia script
  and notebook
- [Package architecture](https://wannierjl.org/dev/development/architecture)

Reading and writing of the file formats lives in
[WannierIO.jl](https://github.com/qiaojunfeng/WannierIO.jl), documented at
<https://io.wannierjl.org>.

## Development

```bash
git clone https://github.com/qiaojunfeng/Wannier.jl.git
cd Wannier.jl
julia --project -e 'using Pkg; Pkg.instantiate()'
pre-commit install
```

Run the tests, or only some files of them:

```bash
julia --project=test test/runtests.jl
julia --project=test test/runtests.jl test/symmetry/symops.jl
```

Build the documentation:

```bash
julia --project=docs docs/make.jl
```

[AGENTS.md](AGENTS.md) holds the conventions of the code base: naming,
argument order, and where tests and test data go.

## Contributing

Issues and pull requests are welcome.

## Citation

If you use Wannier.jl in your work, please cite it with the metadata of
[CITATION.cff](CITATION.cff).

## Acknowledgements

The code started from Antoine Levitt's
[wannier](https://github.com/antoine-levitt/wannier) repository, and has
since been rewritten and extended.

## License

[MIT](LICENSE)
