# Utility

These are some simple convenience functions to smoothen developer experience.

```@meta
CurrentModule = Wannier
```

To reconstruct atomic Löwdin projections, read raw `A = read_amn("seed.iamn").A`
and `S = read_sao("seed.isao").S` from the same run. For a subset `cols`,
call `orthonormalize_projectors(A[:, cols, :], S[cols, cols, :])`.
The optional `frozen` indices refer to positions within `cols`.

## Contents

```@contents
Pages = ["util.md"]
Depth = 2
```

## Index

```@index
Pages = ["util.md"]
```

## Datasets

```@autodocs
Modules = [Wannier.Datasets]
```

## Array sizes

```@autodocs
Modules = [Wannier]
Pages   = ["models/sizes.jl"]
```

## Default parameters

```@autodocs
Modules = [Wannier]
Pages   = ["io/w90/defaults.jl"]
```

## Structure

The crystal structure [`Crystal`](@extref CrystalBase.Crystal) is defined in
[`CrystalBase.jl`](https://atomology.github.io/CrystalBase.jl/stable/).

## Matrices

```@autodocs
Modules = [Wannier]
Pages   = ["utils/linalg.jl"]
```

## Kpoint

```@autodocs
Modules = [Wannier]
Pages   = ["kpoints/kpoint.jl"]
```

## Kpath

`KPath` is defined in
[`CrystalBase.jl`](https://atomology.github.io/CrystalBase.jl/stable/) and
stores the high-symmetry k-point route; `KPath(model)` generates the standard
path of the crystal structure of a `Model`, `SymmetricModel` or
`TightBindingModel` (requires `using Spglib` and `import Brillouin`; not
`using Brillouin`, which exports its own `KPath`), see
[`KPath(::Model)`](@ref), [`KPath(::SymmetricModel)`](@ref) and
[`KPath(::TightBindingModel)`](@ref).

## Centers

```@autodocs
Modules = [Wannier]
Pages   = ["utils/neighbors.jl"]
```

## Printing

```@autodocs
Modules = [Wannier]
Pages   = ["utils/printing.jl"]
```

## Plotting

The plotting functions are defined when a Makie backend is loaded, e.g.,
`using CairoMakie`.

```@autodocs
Modules = [Wannier]
Pages   = ["src/extensions.jl"]
```
