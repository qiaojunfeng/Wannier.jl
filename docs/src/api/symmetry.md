# Symmetry-adapted localization

Symmetry-constrained localization on the irreducible Brillouin zone composes
with the framework through [`SymmetricModel`](@ref Wannier.SymmetricModel)
and the [`SymmetricXYLayout`](@ref Wannier.SymmetricXYLayout) /
[`SchurLayout`](@ref Wannier.SchurLayout) layouts. The independent
[`FBZEvaluation`](@ref Wannier.FBZEvaluation) and
[`IBZEvaluation`](@ref Wannier.IBZEvaluation) strategies
select how the objective is evaluated; see
[Architecture](@ref) for the design. A [`SpinModel`](@ref Wannier.SpinModel)
of two `SymmetricModel`s runs the spin co-optimization objectives on the
IBZ gauges of both channels.

```@index
Pages = ["symmetry.md"]
```

```@autodocs
Modules = [Wannier]
Pages   = ["symmetry/constraint.jl", "symmetry/subgroup.jl", "symmetry/schur_basis.jl", "symmetry/feasibility.jl", "models/symmetric_model.jl", "localization/symmetric/evaluations.jl", "localization/symmetric/layouts.jl", "localization/symmetric/objectives.jl", "localization/symmetric/symmetry_cost.jl", "localization/symmetric/transfer.jl"]
```

The symmetry operations, the reconstruction from the IBZ, and the orbital
representations they act through are documented in
[Symmetry operations](symmetry_operations.md).
