# Tools

Convenience workflows built on top of the core API, in the `Wannier.Tools`
submodule. Each reads input files and writes output files, so the common
operations need no knowledge of the core API.

```@meta
CurrentModule = Wannier.Tools
```

```@docs
Wannier.Tools
```

## Contents

```@contents
Pages = ["tools.md"]
Depth = 2
```

## Index

```@index
Pages = ["tools.md"]
```

## Manifold remixing

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/remix_manifolds.jl"]
```

## IBZ reconstruction

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/reconstruct.jl"]
```

## Fermi surface

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/fermi_surface.jl"]
```

## Wannierization

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/localize.jl"]
```

## Fermi energy

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/fermi_energy.jl"]
```

## Band structure

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/band_structure.jl"]
```

## File conversion

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/tb2hr.jl"]
```

## Band subsets

Keep some bands of the `mmn`, `eig` and `UNK` files, so as to skip rerunning
the NSCF calculation and `pw2wannier90.x`.

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/extract_bands.jl"]
```

## Command line

The Tools marked with [`@command`](@ref) are also subcommands of the `wannier`
command line. Install it as a Pkg app with `pkg> app add Wannier`, or run it
without installing as `julia --project -m Wannier.Tools`:

```bash
wannier --help                     # list the commands
wannier fermi-surface --help       # usage, defaults and docstring of one
wannier localize silicon --max-iter=500    # writes the gauge to wjl_u.mat
wannier band-structure silicon
wannier fermi-surface silicon --kgrid=40,40,40 --fermi-energy 6.2
wannier fermi-energy silicon 8 24,24,24 --smearing=fermi-dirac
wannier extract-bands silicon 1:4 --out-dir=valence
wannier remix-manifolds silicon groups.toml --run-max-localization
wannier ibz2fbz silicon
wannier tb2hr silicon silicon_new
```

A subcommand is named after its function, with dashes for underscores, and
calls the method its `@command` marks. Two are named for the command line
instead: `fermi-energy` runs `compute_fermi_energy`, since `fermi_energy` is
a common variable name, and `ibz2fbz` runs `reconstruct_fbz_files`, in the
`a2b` style of file conversions like `tb2hr`, since `ibz2fbz` already names
the IBZ-to-FBZ index map in the code. The names follow one rule: a command
that produces a quantity is named by its noun (`band-structure`,
`fermi-surface`, `fermi-energy`), one that acts on its input files by a verb
(`localize`, `extract-bands`, `remix-manifolds`), and a file conversion by
the formats it maps (`tb2hr`, `ibz2fbz`). Positional arguments are paths or
prefixes, keywords are written `--key=value` or `--key value`, and a `Bool`
keyword alone (`--run-disentanglement`) means `true`. A vector of integers is written as a
comma-separated list of numbers and ranges, e.g. `1:16,20`. The argument types are those of the
method signature, so a new Tools method becomes a command by adding
`@command` before its `function`.

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/command.jl"]
```
