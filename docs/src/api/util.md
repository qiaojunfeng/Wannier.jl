# Utility

These are some simple convenience functions to smoothen developer experience.

```@meta
CurrentModule = Wannier
```

## Contents

```@contents
Pages = ["util.md"]
Depth = 2
```

## Index

```@index
Pages = ["util.md"]
```

## Structure

```@autodocs
Modules = [Wannier]
Pages   = ["util/structure.jl"]
```

## Matrices

```@autodocs
Modules = [Wannier]
Pages   = ["util/linalg.jl"]
```

## Kpoint

```@autodocs
Modules = [Wannier]
Pages   = ["util/kpoint.jl"]
```

## Kpath

`KPath` is defined in
[`CrystalBase.jl`](https://atomology.github.io/CrystalBase.jl/stable/) and
stores the high-symmetry k-point route; `KPath(model)` generates the standard
path of the crystal structure of a `Model` (requires `Spglib` and `Brillouin`).

```@autodocs
Modules = [Wannier]
Pages   = ["util/kpath.jl"]
```

## Centers

```@autodocs
Modules = [Wannier]
Pages   = ["util/center.jl"]
```
