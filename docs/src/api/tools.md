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
Pages   = ["tools/mrwf.jl"]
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
Pages   = ["tools/interpolate_bands.jl"]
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
wannier fermisurf --help           # usage, defaults and docstring of one
wannier fermisurf silicon --nk=40 --ef 6.2
wannier reconstruct-fbz-files silicon
wannier interpolate-bands silicon --out-prefix=wjl
wannier tb2hr silicon silicon_new
wannier localize silicon --max-iter=500    # writes wjl_u.mat (and wjl_u_dis.mat)
wannier compute-fermi-energy silicon 8 24,24,24 --smearing=fermi-dirac
wannier extract-bands silicon 1:4 --outdir=valence
```

A subcommand is named after its function, with dashes for underscores, and
calls the method its `@command` marks. Positional arguments are paths or
prefixes, keywords are written `--key=value` or `--key value`, and a `Bool`
keyword alone (`--run-dis`) means `true`. A vector of integers is written as a
comma-separated list of numbers and ranges, e.g. `1:16,20`. The argument types are those of the
method signature, so a new Tools method becomes a command by adding
`@command` before its `function`.

```@autodocs
Modules = [Wannier.Tools]
Pages   = ["tools/command.jl"]
```
