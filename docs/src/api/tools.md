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

## Neighbor file

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/nnkp.jl"]
```

## Band path

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/band_kpath.jl"]
```

## IBZ reconstruction

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/reconstruct.jl"]
```

## Band subsets

Keep some bands of the `mmn`, `eig` and `UNK` files, so as to skip rerunning
the NSCF calculation and `pw2wannier90.x`.

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/extract_bands.jl"]
```

## Wannierization

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/localize.jl", "tools/spread.jl"]
```

## Basis selection

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/select_basis.jl"]
```

## Manifold remixing

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/remix_manifolds.jl"]
```

## Tight-binding model

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/tight_binding_model.jl"]
```

## File conversion

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/tb2hr.jl"]
```

## Band structure

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/band_structure.jl"]
```

## Fermi energy

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/fermi_energy.jl"]
```

## Fermi surface

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/fermi_surface.jl"]
```

## Command line

The Tools marked with [`@command`](@ref) are also subcommands of the `wannier`
command line. Follow the [CLI installation instructions](../start.md#Command-line-interface), or run it
without installing as `julia --project -m Wannier.Tools`:

```bash
wannier --help                     # list the commands
wannier fermi-surface --help       # usage, defaults and docstring of one
wannier nnkp silicon               # silicon.nnkp for pw2wannier90.x
wannier band-kpath silicon         # wjl_band.kpt, after K_POINTS crystal in pw.x
wannier ibz2fbz silicon
wannier extract-bands silicon 1:4 --out-dir=valence
wannier localize silicon           # writes the gauge to wjl_u.mat
wannier localize silicon --symmetric       # from the IBZ files, wjl_u_ibz.mat
wannier remix-manifolds silicon groups.toml --run-max-localization
wannier spread silicon wjl_u.mat
wannier tb silicon wjl_u.mat       # wjl_tb.dat and wjl_wsvec.dat
wannier tb silicon wjl_u_ibz.mat --symmetric
wannier tb2hr silicon silicon_new
wannier band-structure wjl --win-file=silicon.win
wannier fermi-energy silicon 8 24,24,24 --smearing=fermi-dirac
wannier fermi-surface silicon --kgrid=40,40,40 --fermi-energy 6.2
```

A subcommand is named after its function, with dashes for underscores, and
calls the method its `@command` marks. Three are named for the command line
instead, since their name already means something else in the code: `nnkp`
runs `generate_nnkp` and `tb` runs `tight_binding_model`, named after the
wannier90 file they write, and `ibz2fbz` runs `reconstruct_fbz_files`, in
the `a2b` style of file conversions like `tb2hr`. The names follow one rule: a command
that produces a quantity is named by its noun (`band-structure`,
`fermi-surface`, `fermi-energy`), one that acts on its input files by a verb
(`localize`, `extract-bands`, `remix-manifolds`), and a file conversion by
the formats it maps (`tb2hr`, `ibz2fbz`). A command with an IBZ form takes
`--symmetric`, which reads the IBZ files and gauges of the irreducible
kpoints (`_u_ibz.mat`). Positional arguments are paths or
prefixes, keywords are written `--key=value` or `--key value`, and a `Bool`
keyword alone (`--run-disentanglement`) means `true`. A vector of integers is written as a
comma-separated list of numbers and ranges, e.g. `1:16,20`. The argument types are those of the
method signature, so a new Tools method becomes a command by adding
`@command` before its `function`.

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/command.jl"]
```
