# Models

The `Model` is a Julia `struct` that abstracts a single Wannierization,
it contains all the necessary information for maximally localization of
the crystal structure.

```@meta
CurrentModule = Wannier
```

## Contents

```@contents
Pages = ["model.md"]
Depth = 2
```

## Index

```@index
Pages = ["model.md"]
```

## Data structure

```@autodocs
Modules = [Wannier]
Pages   = ["src/model.jl"]  # keep the source path explicit to avoid similarly named files
```

## Spread

```@autodocs
Modules = [Wannier]
Pages   = ["spread.jl"]
```

## Tight-binding input

A [`TightBindingModel`](@ref) (real-space operators in a localized orthonormal
basis, analytic or read from `tb.dat`/`hr.dat`) can be turned into a `Model`
on a Γ-centered mesh, and into a `SymmetricModel` for symmetry-constrained
localization.

```@docs
TightBindingModel(::AbstractMatrix, ::AbstractVector, ::AbstractDict)
bloch_hamiltonians
Model(::TightBindingModel, ::AbstractVector{<:Integer})
OrbitalAction
orbital_actions
TargetRepresentation
tight_binding_symmetry_data
SymmetricModel(::TightBindingModel, ::AbstractVector{SymOp}, ::AbstractVector{OrbitalAction}, ::AbstractVector{<:Integer})
KaneMeleModel
kane_mele_symmetric_model
```

### Tight-binding helpers

```@autodocs
Modules = [Wannier]
Pages   = ["tightbinding/model.jl", "tightbinding/symmetry.jl", "tightbinding/kane_mele.jl"]
Filter  = t -> !(t in (
    Wannier.TightBindingModel, Wannier.bloch_hamiltonians, Wannier.Model,
    Wannier.OrbitalAction, Wannier.orbital_actions, Wannier.TargetRepresentation,
    Wannier.tight_binding_symmetry_data, Wannier.SymmetricModel,
    Wannier.KaneMeleModel, Wannier.kane_mele_symmetric_model,
))
```
